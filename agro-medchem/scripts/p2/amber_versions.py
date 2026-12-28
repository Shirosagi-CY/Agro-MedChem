"""Optional GAFF 2.2.30 sensitivity study for a completed 2.2.20 audit. No parameter substitution."""
import argparse
from collections import defaultdict
from pathlib import Path
import os,sys,shutil,subprocess
import ambercheck as primary
import comparison,frcmod,parmchk,ligands
from poses import csvrows,load_poses
from mw import require,read,save,table,sha,scratch,Review

ALTERNATE='2244b58627a85693776d12a0155a292f72b65b4398a03b87958136ad7460c67f'


def improper_library(path):
    require(sha(path)==ALTERNATE,'Expected the GAFF 2.2.30 snapshot from AmberTools 26')
    data=path.read_text('ascii',errors='replace').splitlines()
    lib=defaultdict(list)
    for i in range(12969,13011):
        s=data[i]
        lib['IMPROPER',s[:11].replace(' ','')].append((i+1,tuple(map(float,s[11:].split()[:3]))))
    return lib


def changes(first,second):
    result=[]
    for sec in first:
        for key in sorted(set(first[sec])|set(second[sec])):
            before=[(t.native,t.note) for t in first[sec].get(key,[])]
            after=[(t.native,t.note) for t in second[sec].get(key,[])]
            if before!=after:
                result.append(dict(section=sec,key=key,primary=before,alternate=after))
    return result


def run(job,root,audit,out,home=None,alternate=None):
    primary.verify(job,root,audit)
    poses,_=load_poses(job)
    exe,env,_,_,engine=parmchk.installation(home)
    original=read(audit/'engine.json')['files']
    for key in ['executable','gaff2','correspondences','empirical']:
        require(engine['files'][key]['sha256']==original[key]['sha256'],
                'Different engine or support file, repeat the primary audit on this machine')
    prefix=Path(engine['home'])
    alt=alternate or prefix/'versions/gaff-2.2.30.dat'
    library=improper_library(alt)
    require(all(p.resolve() not in (out.resolve(),*out.resolve().parents) for p in (root,job.parent,audit,prefix)),
            'Keep inputs and engine read-only')
    out.mkdir(parents=True)
    summary=dict(schema='agro-p221-version-1',primary='GAFF 2.2.20',alternate='GAFF 2.2.30',
                 audit_manifest_sha256=sha(audit/'manifest.json'),alternate_sha256=sha(alt),
                 executable_sha256=sha(exe),simulation_ready=False,modified_topologies=False,
                 status='VERSION_CONTROL_ONLY',members={})
    focus=[]
    trials=[]
    with scratch('p221_version_') as isolated:
        for name in ('PARMCHK.DAT','PARM_BLBA_GAFF2.DAT'):
            directory=isolated/'dat/antechamber'
            directory.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(prefix/'dat/antechamber'/name,directory/name)
        target=isolated/'dat/leap/parm/gaff2.dat'
        target.parent.mkdir(parents=True)
        shutil.copyfile(alt,target)
        control_env=dict(env,AMBERHOME=str(isolated),AMBERCLASSICHOME=str(isolated))
        for name,p in poses.items():
            src=audit/name
            dest=out/name
            dest.mkdir()
            ac=dest/'typed.ac'
            shutil.copyfile(src/'typed.ac',ac)
            base=frcmod.read_pair(src)
            other=parmchk.run(exe,control_env,ac,dest)
            diff=changes(base[0],other[0])
            keys={(r['section'],r['key']) for r in diff}
            types=[r['gaff2_type'] for r in csvrows(root/name/'atom-map.csv')]
            centers={int(r['center_row']):r for r in csvrows(audit/'improper-centers.csv')
                     if r['molecule']==name} if (audit/'improper-centers.csv').exists() else {}
            checked=[]
            for row in csvrows(audit/'comparison.csv'):
                if row['molecule']!=name:
                    continue
                sec=row['section']
                key=frcmod.pattern(sec,tuple(row['types'].split('-')))
                if (sec,key) not in keys and row['status'] in primary.OK:
                    continue
                terms=other[0][sec].get(key,[])
                kind,rule,score=frcmod.origin(terms,key in other[1][sec])
                line=''
                center=None
                if sec=='IMPROPER':
                    center=centers[int(row['member_rows'].split('-')[2])]
                    center['center_row']=int(center['center_row'])
                    center['status']='CHECK_ALT'
                    center['parmchk2_key']=terms[0].key if terms else ''
                    rule,line=comparison.classify_improper(terms,kind,rule,library,key)
                    checked.append(center)
                gmx=[t.gmx(sec) for t in terms]
                sob=[list(map(float,v.split())) for v in row['sobtop_gmx'].split('|') if v.strip()]
                focus.append(dict(molecule=name,section=sec,center=center['center'] if center else '',
                   member_rows=row['member_rows'],row_role=row['row_role'],types=row['types'],
                   sobtop_gmx=row['sobtop_gmx'],parmchk2_2220=row['amber_gmx'],
                   parmchk2_2230=comparison.values_string(gmx),origin_2230=kind,source_2230=rule,
                   line_2230=line,penalty_2230=score,
                   values_match_sobtop_2230=frcmod.same_values(sob,gmx) if sob and gmx else '',
                   changed=(sec,key) in keys))
            trials.extend(primary.probe_orders(p,types,library,exe,control_env,dest,checked))
            summary['members'][name]=dict(all_differences=diff,supplement_differences=changes(base[1],other[1]),
                source_sensitive=[c['center'] for c in checked if c['source_sensitive']],
                values_sensitive=[c['center'] for c in checked if c['values_sensitive']])
            print(name,len(diff),'changed type keys. Diagnostic only')
        require(sha(target)==ALTERNATE,'Alternate parameters changed')
    if trials:
        table(out/'order-sensitivity.csv',trials)
    if focus:
        table(out/'comparison.csv',focus)
    summary['files']=ligands.hashes(out)
    save(out/'manifest.json',summary)
    save(out/'manifest.sha256',sha(out/'manifest.json')+'\n')
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('job','from','check','out','amber-home','alternate'):
        parser.add_argument('--'+name,type=Path,required=name not in ('amber-home','alternate'))
    a=parser.parse_args()
    try:
        run(a.job,getattr(a,'from'),a.check,a.out,a.amber_home,a.alternate)
    except (OSError,Review,ValueError,KeyError,IndexError,subprocess.SubprocessError) as error:
        sys.exit('Version check stopped: '+str(error))
