"""Internal subprocess for one approved scientific action, with private working files."""
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import sqlite3
import subprocess
import sys
import tempfile

if __name__=='__main__':
    # -I intentionally excludes the invoking directory and user project modules.
    sys.path.insert(0,str(Path(__file__).resolve().parent))
import science as sc
from science import _check


def copy_tree(source,dest):
    src=Path(source)
    _check(src.is_dir() and dest.resolve()!=src and src not in dest.resolve().parents,
           '需要上次完整的结果目录，不可复制到自身')
    shutil.copytree(str(src),str(dest))


def _node(tool,p,out):
    from jobs import node
    _,module,action,_=sc.NODE[tool]
    args=[node(),str(sc.SCRIPTS/'assays'/(module+'.mjs'))]
    if module=='plots':
        args.append(str(out/'figures'))
        for key in ('assay','ec50'):
            args.extend(key+'='+v for v in p.pop(key,[]))
        for key in ('md','esp'):
            args.extend(key+'='+k+'='+v for k,v in p.pop(key,{}).items())
        _check(len(args)>3 or p.get('demo') or p.get('profile-demo'),'缺少数据或示例选项')
    else:
        name='screen.xlsx' if module=='assay' else 'ec50.xlsx'
        if module=='diameter':
            name={'review':'diameter-review.xlsx','template':'diameter-template.xlsx','demo':'diameter-demo.xlsx','fit':'ec50.xlsx'}[action]
        args.extend([action,str(out/name)])
        if module!='diameter' and action in ('template','detailed'):
            default=(16,60) if action=='detailed' else (6,8 if module=='ec50' else 10)
            args.extend([p.pop('groups',str(default[0])),p.pop('rows',str(default[1]))])
        if 'input' in p:
            inp=p.pop('input')
            _check(Path(inp).suffix.lower()=='.xlsx','请选择 .xlsx 数据')
            args.append(inp)
    args.extend('--'+key+('' if value is True else '='+value) for key,value in p.items())
    subprocess.run(args,check=True,stdin=subprocess.DEVNULL,shell=False)


def _vina(tool,p,wd,out):
    # Never trust paths in a historical Vina YAML. Rebind all source directories.
    if tool in ('p14.plan','p14.run'):
        import yaml
        cfg={}
        if 'config' in p:
            file=Path(p.pop('config'))
            _check(file.stat().st_size<=262144,'Vina 配置过大')
            cfg=yaml.safe_load(file.read_text(encoding='utf-8-sig'))
            _check(type(cfg) is dict,'需要 Vina 参数字典')
        old=cfg.pop('inputs',{})
        _check(type(old) is dict and not set(old)-{'p11_root','p12_batch','receptor','receptor_id','ligands'},
               '未知 Vina 输入选项')
        cfg['inputs']=dict(p11_root=p.pop('p11'),p12_batch=p.pop('p12'),receptor=p.pop('receptor'),
                           receptor_id=p.pop('receptor_id','receptor'),ligands=p.pop('ligands',[]))
        box=json.loads((Path(cfg['inputs']['receptor'])/'box.json').read_text(encoding='utf8'))
        for field in ('center_A','vina_size_A'):
            _check(len(box[field])==3 and all(type(x) in (int,float) and sc.math.isfinite(x) for x in box[field]),
                   '对接盒必须包含三维数值')
        config=wd/'vina.yaml'
        config.write_text(yaml.safe_dump(cfg,allow_unicode=True),encoding='utf8')
        p['config']=str(config)
    elif tool=='p14.live':
        # Legacy Pyd validation expects exactly these names, relative to the CWD.
        for k,dir_name in [('p11','P11-Windows'),('p12','P12-Vina'),('receptor','P13-Vina/3ABV')]:
            copy_tree(p.pop(k),wd/dir_name)
        for k,name in [('r_mol2','R-Pyd.mol2'),('s_mol2','S-Pyd.mol2')]:
            shutil.copyfile(p.pop(k),wd/name)
        if p.get('resume'):
            import yaml
            cfg=out/'config.yaml'
            data=yaml.safe_load(cfg.read_text(encoding='utf-8-sig'))
            data['inputs']['receptor']=str(out/'receptor')
            cfg.write_text(yaml.safe_dump(data,sort_keys=False),encoding='utf8')


def _queue(action,p,out):
    """Bind MD jobs to immutable local TPR copies, never to imported DB paths."""
    db=out/'queue.sqlite3'
    tprs=out/'tprs'
    tprs.mkdir(parents=True,exist_ok=True)
    count=0
    if db.exists():
        # Imported SQLite is read-only. Discard its SQL schema, triggers and paths.
        src=sqlite3.connect(db.as_uri()+'?mode=ro&immutable=1',uri=True)
        try:
            src.execute('PRAGMA trusted_schema=OFF')
            src.execute('PRAGMA query_only=ON')
            _check(src.execute("SELECT type FROM sqlite_master WHERE name='jobs'").fetchone()==('table',),
                   '无效队列')
            rows=src.execute('SELECT id,sha256,state,submitted,started,ended,reason FROM jobs ORDER BY id').fetchall()
        finally:
            src.close()
        db.unlink()
        for ext in ('-wal','-shm','-journal'):
            _check(not Path(str(db)+ext).exists(),'队列数据库未正常关闭，请复核')
        con=sqlite3.connect(str(db))
        try:
            with con:
                con.execute("""CREATE TABLE jobs(id INTEGER PRIMARY KEY AUTOINCREMENT,tpr TEXT,sha256 TEXT,
                            state TEXT DEFAULT 'queued',submitted TEXT,started TEXT,ended TEXT,output TEXT,reason TEXT)""")
                for i,digest,state,submitted,started,ended,reason in rows:
                    count+=1
                    _check(i==count and state in ('queued','running','stopped','finished','failed') and
                           re.fullmatch('[a-f0-9]{64}',digest),'队列记录异常')
                    path=tprs/('%06d.tpr'%i)
                    _check(path.is_file(),'队列缺少同批次 TPR 副本')
                    target=str(out/('job-%06d'%i)) if started else None
                    con.execute('INSERT INTO jobs VALUES(?,?,?,?,?,?,?,?,?)',
                                (i,str(path),digest,state,submitted,started,ended,target,reason))
        finally:
            con.close()
    elif action!='add':
        raise ValueError('缺少上次导出的 queue.sqlite3 和 tprs')
    if action=='add':
        paths=[]
        for i,src in enumerate(p['tpr'],count+1):
            file=Path(src)
            _check(file.suffix.lower()=='.tpr' and file.is_file() and file.stat().st_size,
                   '队列只接收非空正式 TPR')
            for parent in file.parents:
                if parent.name in ('inputs','results'):
                    break
                for name in ('.agro-medchem-run.json','manifest.json','evidence.json'):
                    item=parent/name
                    if item.is_file():
                        info=json.loads(item.read_text(encoding='utf-8-sig'))
                        schema=str(info.get('schema','')).lower()
                        _check(not any(info.get(k) for k in ('synthetic','synthetic_only','preview','preview_only'))
                               and str(info.get('mode','')).lower() not in ('synthetic','preview','dry-run')
                               and not ('preview' in schema or '3abv' in schema),
                               '预演或 3ABV 分阶段 TPR 不得交给通用队列')
            dest=tprs/('%06d.tpr'%i)
            _check(not dest.exists(),'已有 TPR 编号')
            shutil.copyfile(file,dest)
            paths.append(str(dest))
        p['tpr']=paths
    return ['--queue',str(out)]


def _gaussian(job):
    # Do not let a user-supplied link-0 directive read, write or run external files.
    for phase in ('opt','gas','water'):
        src=Path(job)/(phase+'.gjf')
        raw=src.read_text(encoding='utf-8-sig')
        _check(not re.search(r'(?i)@|--link|\b(?:external|substitute|include)\b',raw),'GJF 含不支持的外部调用')
        for line in raw.splitlines():
            if line.strip().startswith('%'):
                _check(re.fullmatch(r'%(?:(?:old)?chk\s*=\s*(?:opt|gas|water)\.chk|mem\s*=\s*\d+[GMK]B|nprocshared\s*=\s*\d+)',line.strip(),re.I),
                       '工作台禁止外部路径及额外 Link 0 选项')


def _em_marker(p,results):
    """Keep the machine mutex and old-queue check but scope interrupted EM to this batch."""
    sys.path.insert(0,str(sc.SCRIPTS))
    import p0
    shared=p0.STATE
    marker=results/'data'/'p253-active.json'
    _check(not (shared/marker.name).exists(),'有独立运行的 EM 任务尚未确认停机')
    if marker.is_file():
        _check(p.get('resume') and p.get('confirmed-stopped'),'请先核实旧进程已停止')
        saved=json.loads(marker.read_text(encoding='utf8'))
        stage=Path(saved['stage']).relative_to(Path(saved['root']))
        _check('..' not in stage.parts and (marker.parent/stage).is_dir(),'中断阶段和来源不匹配')
        saved.update(root=str(marker.parent),stage=str(marker.parent/stage))
        marker.write_text(json.dumps(saved),encoding='utf8')
    class BatchState:
        def __truediv__(self,name):
            return marker if name==marker.name else shared/name
    p0.STATE=BatchState()


def prepare(tool,p,wd,results):
    mod,action=sc.TOOLS[tool]
    script=sc.SCRIPTS/(mod+'.py')
    out=results/'data'
    if tool in ('p2.report291','p2.charge_view_live'):
        out=results/'index.html'
    if tool=='p2.live_md.inspect':
        out=results/'inspection.json'
    if tool in sc.NEED_PREVIOUS or tool in sc.OPTIONAL_PREVIOUS or mod=='md_queue':
        if 'previous' in p:
            copy_tree(p.pop('previous'),out)
    if tool in sc.IN_PLACE:
        name=sc.IN_PLACE[tool]
        src=Path(p[name])
        if tool in ('p14.select','p14.export'):
            _check((src.parent/'plan.json').is_file(),'需要完整的 P1.4 批次及其结果子目录')
            copy_tree(src.parent,out)
            p[name]=str(out/src.name)
        else:
            copy_tree(src,out)
            p[name]=str(out)
    if mod in ('p14/dock','p14/live'):
        _vina(tool,p,wd,out)
    if tool=='p0.run' and p.get('resume') and p.get('input'):
        # P0 hashes every record independently. Only rebind the location in this private copy.
        path=out/'.agro-medchem-run.json'
        doc=json.loads(path.read_text(encoding='utf8'))
        _check(doc.get('root') and doc.get('records'),'预处理来源不匹配')
        doc['root']=p['input']
        path.write_text(json.dumps(doc,indent=2,ensure_ascii=False),encoding='utf8')
    if mod=='p152/live' and p.pop('render',False):
        exe=os.getenv('VMD_EXE') or shutil.which('vmd')
        _check(exe,'请在本机配置 VMD_EXE')
        p['vmd']=exe
    if tool in ('p2.report282','p2.report284') and p.pop('render',False):
        exe=os.getenv('AGRO_PYMOL_PYTHON')
        _check(exe,'请在本机配置 AGRO_PYMOL_PYTHON')
        p['pymol-python']=exe
    if tool=='p2.quality_live_report' and p.pop('read_edr',False):
        exe=shutil.which('gmx') or shutil.which('gmx_mpi')
        _check(exe,'请在本机配置 GROMACS')
        p['gmx']=exe
    if tool in ('p11.run','p152.run'):
        _gaussian(p['job'])
    if tool=='p2.minimize.run':
        _em_marker(p,results)
    argv=_queue(action,p,out) if mod=='md_queue' else []
    if action:
        argv.append(action)
    if 'out:path' in sc.SCHEMA[mod+':'+action]:
        argv+=['--out',str(out)]
    for key,value in p.items():
        if key in ('tpr','id') and mod=='md_queue':
            argv.extend(value if isinstance(value,list) else [value])
            continue
        flag='--'+key
        if value is True:
            argv.append(flag)
        elif isinstance(value,list):
            if 'append' in sc._fields(tool)[key.replace('-','_')][3]:
                for item in value:
                    argv+=[flag,item]
            else:
                argv+=[flag]+value
        else:
            argv+=[flag,value]
    return script,argv


def execute(tool,params,inputs,results):
    p=sc.normalize(tool,params,inputs,results)
    for key in ('PYTHONPATH','PYTHONSTARTUP','NODE_OPTIONS','ASSAY_PREVIEW','EC50_PREVIEW'):
        os.environ.pop(key,None)
    from science_guard import guard,check_tree
    check_tree(inputs)
    check_tree(results)
    original=Path.cwd()
    with tempfile.TemporaryDirectory(dir=str(results),prefix='.task-') as work:
        wd=Path(work)
        os.chdir(wd)
        try:
            # Local paths for caches and all temp files even when processing legacy jobs.
            for var in ('TMPDIR','TMP','TEMP','MPLCONFIGDIR','XDG_CACHE_HOME','GAUSS_SCRDIR','PYTHONPYCACHEPREFIX'):
                os.environ[var]=str(wd)
            tempfile.tempdir=str(wd)
            guard(inputs,results,wd)
            if tool in sc.NODE:
                return _node(tool,p,results)
            script,args=prepare(tool,p,wd,results)
            if tool=='p14.draw_live' and os.getenv('AGRO_PYMOL_PYTHON'):
                return subprocess.run([os.environ['AGRO_PYMOL_PYTHON'],'-I','-B','-X','utf8',
                                       str(script),*args],check=True,shell=False)
            sys.path.insert(0,str(script.parent))
            sys.argv=[str(script)]+args
            runpy.run_path(str(script),run_name='__main__')
        finally:
            os.chdir(original)


if __name__=='__main__':
    try:
        request,inputs,results=map(Path,sys.argv[2:])
        _check(request.parent==results.parent and request.name.startswith('.params-') and
               request.suffix=='.json' and not sc._link(request),'参数文件不可用')
        try:
            args=json.loads(request.read_text(encoding='utf8'))
        finally:
            request.unlink()
        execute(sys.argv[1],args,inputs,results)
    except Exception as exc:
        sys.exit('工作台科研任务未完成 · '+str(exc))

