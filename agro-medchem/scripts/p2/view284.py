"""Shared-camera PyMOL scenes. Only display copies are passed to a fresh PyMOL process."""
from pathlib import Path
import os,shutil,subprocess,json
from poses import csvrows
from mw import save,read,require

PML="""reinitialize
python
from pymol import cmd
import json,os
spec=json.load(open('views.json',encoding='utf8'))
cmd.set('max_threads',4)
cmd.set('retain_order',1)
cmd.set('auto_zoom',0)
cmd.set('orthoscopic',1)
cmd.set('ray_shadows',0)
cmd.set('specular',0.24)
cmd.set('ambient',.45)
cmd.set('depth_cue',0)
cmd.set('antialias',2)
cmd.set('ray_opaque_background',1)
cmd.set('stick_quality',20)
cmd.set('stick_radius',.16)
cmd.set('cartoon_fancy_helices',1)
cmd.set('cartoon_transparency',.81)
cmd.set('label_size',14)
cmd.set('label_font_id',7)
cmd.set('label_color','0x17324B')
cmd.set('label_outline_color','white')
cmd.set('dash_radius',.043)
cmd.set('dash_gap',.19)
cmd.set('dash_length',.18)
cmd.bg_color('white')
cmd.set_color('carbonR',[.025,.42,.67])
cmd.set_color('carbonS',[.98,.51,.09])
cmd.set_color('sidechain',[.68,.75,.79])
cmd.set_color('ghost',[.66,.79,.85])
cmd.set_color('chlorine',[.22,.70,.26])
cmd.set_color('fluorine',[.21,.82,.72])
check={}
keys='((chain B and resi 173) or (chain C and resi 46) or (chain D and resi 91))'
for row in spec:
    obj=row['object']
    cmd.load(row['pdb'],obj)
    cmd.hide('everything',obj)
    atoms=cmd.get_model(obj).atom
    assert len(atoms)==7590 and all(a.id==i for i,a in enumerate(atoms,1))
    assert [a.name for a in atoms[7575:7577]]==['H28','H29']
    cmd.color('ghost',obj)
    cmd.show('cartoon',obj+' and chain B+C+D')
    side=obj+' and '+keys+' and not hydro'
    cmd.show('sticks',side)
    cmd.color('sidechain',side)
    lig=obj+' and chain L'
    cmd.show('sticks',lig+' and not hydro')
    cmd.color('carbon'+row['member'][0],lig)
    cmd.set('stick_radius',.24,lig)
    for el,col in [('O','red'),('N','marine'),('Cl','chlorine'),('F','fluorine')]:
        cmd.color(col,'('+side+' or '+lig+') and elem '+el)
    for ch,res,text in [('B',173,'B Trp173'),('D',91,'D Tyr91'),('C',46,'C Arg46')]:
        sel=obj+' and chain '+ch+' and resi '+str(res)+' and name CA'
        cmd.label(sel,repr(text))
        cmd.set('label_position',{'B':(3.2,.25,0.),'C':(3.35,.1,0.),'D':(-.6,2.1,0.)}[ch],sel)
    for suffix,code in [('B','chain B and resi 173 and name NE1'),('D','chain D and resi 91 and name OH')]:
        dst='d'+suffix+obj
        cmd.distance(dst,obj+' and '+code,lig+' and name O16',label=0)
        cmd.set('dash_color','0x71508D',dst)
    check[obj]={'atoms':len(atoms),'row':row['row'],'C13':atoms[7560].name}
cmd.orient('(model R_pc_01 or model S_pc_01) and chain L and not hydro')
cmd.turn('y',3)
cmd.turn('x',38)
cmd.zoom('(model R_pc_01 or model S_pc_01) and chain L and not hydro',buffer=3.7,complete=1)
view=cmd.get_view()
for row in spec:
    obj=row['object']
    cmd.disable('all')
    for name in [obj,'dB'+obj,'dD'+obj]:
        cmd.enable(name)
    cmd.set_view(view)
    if row['render']:
        cmd.png(obj+'.png',width=1600,height=1300,dpi=300,ray=1,quiet=1)
cmd.disable('all')
for name in ['R_pc_01','S_pc_01']:
    cmd.enable(name)
    cmd.hide('labels',name)
cmd.hide('cartoon','S_pc_01')
cmd.hide('sticks','S_pc_01 and chain B+C+D')
cmd.set_view(view)
cmd.png('overlay.png',width=1600,height=1300,dpi=300,ray=1,quiet=1)
with open('camera.json','w') as f:
    json.dump(dict(view=list(view),models=check),f,indent=2)
python end
"""


def build(src,out,python,render_all=False):
    out.mkdir()
    spec=[]
    for r in csvrows(src/'representatives.csv'):
        n=r['member']
        obj=n[0]+'_'+r['id'].replace('-','_')
        name=obj+'.pdb'
        shutil.copyfile(src/n/'representatives'/(r['id']+'.pdb'),out/name)
        spec.append(dict(object=obj,pdb=name,member=n,row=int(r['row']),step=int(r['step']),
            relative_ps=float(r['relative_ps']),render=render_all or not r['id'].startswith('cluster')))
    save(out/'views.json',spec)
    save(out/'render.pml',PML)
    if python:
        require(python.is_file(),'Missing PyMOL Python interpreter')
        job=subprocess.run([str(python.absolute()),'-I','-m','pymol','-cq','render.pml'],cwd=str(out),
            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),
            timeout=180+90*len(spec))
        text=job.stdout.decode('utf8','replace')
        require(job.returncode==0 and (out/'camera.json').is_file() and not any(
            e in text for e in ('Traceback','Error:','AssertionError')),'PyMOL review '+text[-1200:])
        camera=read(out/'camera.json')
        require(len(camera['view'])==18 and len(camera['models'])==len(spec)
            and all(camera['models'][r['object']]==dict(atoms=7590,row=r['row'],C13='C13') for r in spec)
            and all((out/(r['object']+'.png')).is_file() for r in spec if r['render']) and
            (out/'overlay.png').is_file(),'Missing render or changed PyMOL identities')
        save(out/'render.log',text)
    return spec
