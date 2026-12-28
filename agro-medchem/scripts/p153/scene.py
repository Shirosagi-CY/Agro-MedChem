"""One physical-to-screen scale and camera for every view of a molecule."""
from pathlib import Path
import os
import re
import shutil
import subprocess
import numpy as np
import yaml
from mw import save,read,sha,require,scratch,table
from stereo_map import proper_rotation
from gaussian_read import BOHR


PALETTE={'blue':'#3055DA','red':'#DC3935','green':'#109B68','orange':'#EC7822',
         'cyan':'#0DABC4','purple':'#863EA5','yellow':'#F4C139','pink':'#E66699',
         'teal':'#058482','gray':'#7A879B','white':'#FFFFFF','black':'#101828'}
KINDS={'mo':'orbital','dd':'dual_descriptor','f':'fukui'}
STYLE_KEYS={'isovalue_au','positive','negative'}


def style(args):
    default=dict(pixels=2000,rotate_deg=[0,0,0],zoom=1.,opacity=.78,auto_adjust_isovalue=False,
            orbital=dict(isovalue_au=.05,positive='blue',negative='red'),
            fukui=dict(isovalue_au=.001,positive='green',negative='blue'),
            dual_descriptor=dict(isovalue_au=.001,positive='green',negative='blue'),overrides={})
    paths=[]
    if args.action=='render' and (args.previous/'style.yaml').is_file():
        paths.append(args.previous/'style.yaml')
    if args.style:
        paths.append(args.style)
    for path in paths:
        edits=yaml.safe_load(path.read_text(encoding='utf-8-sig'))
        require(isinstance(edits,dict) and not set(edits)-set(default),'Unknown style keys')
        for k,value in edits.items():
            if k in KINDS.values():
                require(isinstance(value,dict) and not set(value)-STYLE_KEYS,'Unknown field settings')
                default[k].update(value)
            else:
                default[k]=value
    if args.size is not None:
        default['pixels']=args.size
    if args.rotate is not None:
        default['rotate_deg']=args.rotate
    if args.zoom is not None:
        default['zoom']=args.zoom
    if args.auto_iso:
        default['auto_adjust_isovalue']=True
    for flag,k in KINDS.items():
        iso=getattr(args,flag+'_iso')
        colors=getattr(args,flag+'_colors')
        if iso is not None:
            default[k]['isovalue_au']=iso
        if colors:
            default[k].update(positive=colors[0],negative=colors[1])
    size=default['pixels']
    require(isinstance(size,int) and 256<=size<=8192,'Image size must be 256..8192 px')
    require(0<float(default['zoom'])<np.inf and 0<float(default['opacity'])<=1,'Invalid zoom or opacity')
    require(isinstance(default['auto_adjust_isovalue'],bool),'auto_adjust_isovalue must be boolean')
    require(isinstance(default['overrides'],dict),'overrides must be a mapping of view IDs to styles')
    return default


def color(value):
    c=PALETTE.get(str(value).lower(),str(value))
    require(re.fullmatch(r'#[0-9A-Fa-f]{6}',c),'Use palette name or #RRGGBB, received '+str(value))
    return c.upper()


def euler(degrees):
    a=np.array(degrees,float)
    require(a.shape==(3,) and np.isfinite(a).all(),'Expected three finite rotation angles')
    matrix=np.eye(3)
    for i,t in enumerate(np.radians(a)):
        c,s=float(np.cos(t)),float(np.sin(t))
        plane=np.roll(np.roll(np.array([[1,0,0],[0,c,-s],[0,s,c]]),i,axis=0),i,axis=1)
        matrix=plane@matrix
    return matrix


def view_records(data,cfg,warnings):
    result=[]
    for p,meta in data['phases'].items():
        for field in meta['fields']:
            if not field['visible']:
                continue
            key=p+'/'+field['key']
            custom=cfg['overrides'].get(key,{})
            require(isinstance(custom,dict) and set(custom)<=STYLE_KEYS,'Check override '+key)
            settings=dict(cfg[field['kind']],**custom)
            signed=field['kind']!='fukui' or field.get('signed',False)
            level=float(settings['isovalue_au'])
            vmin,vmax=field['minimum'],field['maximum']
            require(np.isfinite(level) and level>0,'Expected a positive isovalue')
            peak=max(-vmin if signed else 0,vmax)
            if cfg['auto_adjust_isovalue'] and level>=peak>0:
                level=peak*.35
                warnings.append(f'{key}: adjusted threshold to {level:.7g}')
            require(level<peak,f'{key}: no isosurface at {level}, peak {peak:.7g}. Lower threshold or use --auto-iso')
            if signed and (vmin>=-level or vmax<=level):
                warnings.append(key+': only one sign reaches the threshold')
            if field['edge_abs_max']>=level:
                warnings.append(key+': surface reaches grid boundary, increase --extent before publication')
            result.append(dict(key=key,phase=p,cube=p+'/'+field['file'],signed=signed,level=level,
                    positive=color(settings['positive']),negative=color(settings['negative']),
                    low=vmin,high=vmax,image='images/'+key.replace('/','_')+'.png'))
    require(set(cfg['overrides'])<={r['key'] for r in result},'Unknown override ID. See views.csv')
    return result


def boundary(path,level,rotation,mean):
    """Cartesian extent of the above-threshold grid cells, in camera axes."""
    with path.open() as f:
        f.readline()
        f.readline()
        h=f.readline().split()
        axes=np.array([f.readline().split() for _ in range(3)],float)
        for _ in range(int(h[0])):
            f.readline()
        vals=np.fromstring(f.read(),sep=' ').reshape(tuple(axes[:,0].astype(int)))
    cells=np.argwhere(abs(vals)>=level)
    require(len(cells)>0,'No occupied grid cells')
    pts=(np.array(h[1:4],float)+cells@axes[:,1:4])*BOHR
    pts=(pts-mean)@rotation.T
    pad=np.sum(abs(axes[:,1:4]@rotation.T),axis=0)*BOHR
    return np.stack([pts.min(axis=0)-pad,pts.max(axis=0)+pad])


def fit_camera(out,data,views,cfg,previous,warnings):
    anchor=next(iter(data['phases'].values()))
    ref=np.array(anchor['xyz_A'])
    heavy=np.array(anchor['atomic_numbers'])!=1
    if not heavy.any() or np.linalg.matrix_rank(ref[heavy]-ref[heavy].mean(axis=0))<2:
        heavy=np.ones(len(ref),bool)
    target=ref-ref[heavy].mean(axis=0)
    orient=euler(cfg['rotate_deg'])
    frames={}
    limits=[]
    for p,meta in data['phases'].items():
        xyz=np.asarray(meta['xyz_A'])
        mean=xyz[heavy].mean(axis=0)
        align=proper_rotation((xyz-mean)[heavy],target[heavy]) if meta is not anchor else np.eye(3)
        err=float(np.max(np.linalg.norm((xyz-mean)@align-target,axis=1)))
        require(err<.004 and np.linalg.det(align)>.99999,'No proper cross-phase rotation')
        r=orient@align.T
        frames[p]=(mean,r)
        atoms=(xyz-mean)@r.T
        limits.extend([atoms.min(axis=0)-.65,atoms.max(axis=0)+.65])
    for v in views:
        mean,r=frames[v['phase']]
        limits.extend(boundary(out/v['cube'],v['level'],r,mean))
    lo,hi=np.min(limits,axis=0),np.max(limits,axis=0)
    center=(lo+hi)/2
    span=float(max((hi-lo)[:2]))/.88
    if previous and previous['rotate_deg']==cfg['rotate_deg']:
        center=np.array(previous['center_A'],float)
        span=float(previous['span_A'])
    scale=3.*float(cfg['zoom'])/span
    if np.max(np.abs(np.array(limits)[:,:2]-center[:2]))*scale>1.5:
        warnings.append('Surface may reach frame edge. Reduce the common --zoom value.')
    cam=dict(projection='Orthographic',display_height=6.,rotate_deg=cfg['rotate_deg'],
             center_A=center.tolist(),span_A=span,scale=scale,zoom=cfg['zoom'],phases={})
    for p,(mean,r) in frames.items():
        cam['phases'][p]=dict(center_native_A=(mean+r.T@center).tolist(),rotation=r.tolist())
    return cam


def scripts(out,cfg,cam,views):
    wd=out/'vmd'
    wd.mkdir()
    shutil.copyfile(Path(__file__).with_name('show.tcl'),wd/'show.tcl')
    def vec(numbers):
        return '{'+' '.join(f'{v:.13g}' for v in numbers)+'}'
    lines=[f"set opacity {float(cfg['opacity']):.6g}"]
    for p,rec in cam['phases'].items():
        m=np.eye(4)
        m[:3,:3]=rec['rotation']
        matrix='{'+' '.join(vec(row) for row in m)+'}'
        lines.append(f"set camera({p}) [list {vec(rec['center_native_A'])} {matrix} {cam['scale']:.13g}]")
    for v in views:
        require(re.fullmatch(r'[A-Za-z0-9_+./-]+',v['cube']) and
                re.fullmatch(r'[A-Za-z0-9_+/-]+',v['key']),'Invalid field name')
        lines.append('set fields({key}) [list {{../{cube}}} {phase} {level:.13g} {positive} {negative} '
                     '{flag} {low:.13g} {high:.13g}]'.format(flag=int(v['signed']),**v))
    save(wd/'settings.tcl','\n'.join(lines)+'\n')
    loader='source [file join [file dirname [file normalize [info script]]] show.tcl]\n'
    initial=next((v['key'] for v in views if v['key'].endswith('/HOMO')),views[0]['key'])
    save(wd/'view.vmd',loader+'agro_show '+initial+'\nputs "agro_show: [lsort [array names agro153::fields]]"\n')
    loop=['if {[catch {',loader,'set flog [open [file join $agro153::root transforms.txt] w]',
          'file mkdir [file join $agro153::root .. images]']
    for v in views:
        loop.extend(['set m [agro_show '+v['key']+']','agro153::record $m '+v['key']+' $flog',
              'render TachyonInternal [file join $agro153::root .. '+v['image'][:-4]+'.tga]',
              'puts "AGRO_VIEW_OK '+v['key']+'"'])
    loop+=['close $flog','puts "AGRO_ALL_OK"','} msg]} {puts $errorInfo}','quit']
    save(wd/'render.tcl','\n'.join(loop)+'\n')


def check_camera(root,data,cam,views):
    lines=iter((root/'vmd/transforms.txt').read_text().splitlines())
    baseline=None
    audits=[]
    for v in views:
        tag,key,scale,height,reps=next(lines).split()
        require(tag=='view' and key==v['key'] and abs(float(scale)-cam['scale'])<1e-6
                and float(height)==6. and int(reps)>=2,'Wrong VMD view '+key)
        p=v['phase']
        rows=data['phases'][p]['reference_to_native']
        matrices=[np.asarray(next(lines).split()[1:],float).reshape(4,4) for _ in range(4)]
        phase=cam['phases'][p]
        center,rot,s,g=matrices
        require(np.allclose(rot[:3,:3],phase['rotation'],atol=1e-6,rtol=0)
              and np.allclose(-center[:3,3],phase['center_native_A'],atol=1e-5,rtol=0)
              and np.allclose(s,np.diag([cam['scale']]*3+[1]),atol=1e-6) and np.allclose(g,np.eye(4)),
                'VMD transformed the requested camera')
        pos=np.array([next(lines).split()[1:] for _ in rows],float)[np.array(rows)-1]
        require(pos.shape==(len(rows),3) and np.isfinite(pos).all(),'Invalid VMD atom projection')
        if baseline is None:
            baseline=pos
        err=float(np.max(np.linalg.norm((pos-baseline)/float(scale),axis=1)))
        require(err<=.004,'Camera drift in '+key)
        audits.append(dict(view=key,scale=float(scale),display_height=float(height),representations=int(reps),
                           max_aligned_atom_error_A=err))
    table(root/'vmd/camera-check.csv',audits)
    return max(r['max_aligned_atom_error_A'] for r in audits)


def find_vmd(value):
    value=value or os.getenv('VMD_EXE')
    if value:
        exe=shutil.which(value)
        require(exe,'VMD executable unavailable: '+value)
        return Path(exe).resolve()
    found=shutil.which('vmd')
    if found:
        return Path(found).resolve()
    if os.name=='nt':
        for k in ('VMDDIR','ProgramFiles','ProgramFiles(x86)'):
            if os.getenv(k):
                folder=Path(os.environ[k])
                if k!='VMDDIR':
                    folder=folder/'University of Illinois'/'VMD'
                if (folder/'vmd.exe').is_file():
                    return folder/'vmd.exe'
        # Non-default installation drive, e.g. the Windows 32-bit VMD package.
        import winreg
        uninstall=r'SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall'
        for arch in (winreg.KEY_WOW64_32KEY,winreg.KEY_WOW64_64KEY):
            try:
                with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,uninstall,0,winreg.KEY_READ|arch) as key:
                    for i in range(winreg.QueryInfoKey(key)[0]):
                        try:
                            with winreg.OpenKey(key,winreg.EnumKey(key,i)) as entry:
                                name=winreg.QueryValueEx(entry,'DisplayName')[0]
                                if not re.match(r'^VMD(?:\s+\d|$)',name,re.I):
                                    continue
                                folder=Path(winreg.QueryValueEx(entry,'InstallLocation')[0])
                                if folder.is_absolute() and (folder/'vmd.exe').is_file():
                                    return folder/'vmd.exe'
                        except OSError:
                            continue
            except OSError:
                continue
    return None


def render(out,exe,cfg,views,data,cam):
    from PIL import Image
    env=os.environ.copy()
    if os.name=='nt':
        env['VMDDIR']=str(exe.parent)
    n=str(cfg['pixels'])
    with scratch('vmd153_') as temp:
        shutil.copytree(out/'vmd',temp/'vmd')
        for v in views:
            dest=temp/v['cube']
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(out/v['cube'],dest)
        log=out/'vmd/vmd.log'
        with log.open('xb') as stream:
            r=subprocess.run([str(exe),'-dispdev','text','-size',n,n,'-eofexit','-e','render.tcl'],
                    cwd=temp/'vmd',stdin=subprocess.DEVNULL,stdout=stream,stderr=subprocess.STDOUT,env=env,
                    creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),timeout=max(300,len(views)*180))
        txt=log.read_text(errors='replace')
        require(not r.returncode and 'AGRO_ALL_OK' in txt and txt.count('AGRO_VIEW_OK')==len(views),
                'VMD failed, see '+str(log)+' '+txt[-440:])
        shutil.copyfile(temp/'vmd/transforms.txt',out/'vmd/transforms.txt')
        err=check_camera(out,data,cam,views)
        (out/'images').mkdir()
        for v in views:
            with Image.open((temp/v['image']).with_suffix('.tga')) as im:
                require(im.size==(int(n),int(n)) and im.convert('L').getextrema()[0]<180,
                        'Empty or incorrectly sized VMD render')
                im.save(out/v['image'])
    return err


def prepare_views(args,data):
    cfg=style(args)
    view=dict(warnings=[],status='no fields',config=cfg)
    views=view_records(data,cfg,view['warnings'])
    view['views']=views
    out=args.out
    save(out/'style.yaml',yaml.safe_dump(cfg,sort_keys=False))
    if views:
        previous=read(args.previous/'camera.json') if args.action=='render' and (args.previous/'camera.json').is_file() else None
        camera=fit_camera(out,data,views,cfg,previous,view['warnings'])
        save(out/'camera.json',camera)
        table(out/'views.csv',views)
        scripts(out,cfg,camera,views)
        exe=None if args.no_render else find_vmd(args.vmd)
        view['status']='scripts only' if args.no_render else 'VMD unavailable'
        if exe:
            view['vmd']=str(exe)
            view['max_aligned_atom_error_A']=render(out,exe,cfg,views,data,camera)
            view['status']='rendered'
    save(out/'visualization.json',view)
    return view
