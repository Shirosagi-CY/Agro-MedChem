"""Generate a reproducible shared PyMOL view using C-alpha RMSF on display copies."""
import math,shutil,subprocess,os
import numpy as np
from pathlib import Path
import prep281 as p
from mw import save,require
from poses import csvrows


def views(source,folder,names,python):
    folder.mkdir()
    scale=0
    ref=None
    commands=['reinitialize','set max_threads, 4','set retain_order, 1','set auto_zoom, 0',
        'set orthoscopic, on','bg_color white','set ray_shadows, off','set specular, 0.15',
        'set depth_cue, off','set cartoon_fancy_helices, on','set antialias, 2','set stick_radius, 0.19']
    for n in names:
        d=source/n
        obj='pyd'+n[0]
        lines=(d/'production.pdb').read_text('ascii').splitlines()[1:-1]
        rows=csvrows(d/'solute.csv')
        ca=csvrows(d/'residues.csv')
        lookup={(r['chain'],r['resid']):float(r['RMSF_A']) for r in ca}
        scale=max(scale,max(lookup.values()))
        pos=np.array([[float(s[i:i+8]) for i in (30,38,46)] for s in lines])
        ids=np.array([i for i,v in enumerate(rows) if v['atom'] in ('N','CA','C') and v['chain']!='L'])
        require(len(ids)==1437 and len(lines)==len(rows)==7590,'Invalid production PDB')
        if ref is None:
            ref=pos.copy()
        else:
            pos=p.b.transform(pos,p.b.fit(pos,ref,ids,None))
        display=['REMARK   SYNTHETIC DISPLAY COPY. B FIELD = GLOBAL CA RMSF IN ANGSTROM. LIGAND UNCOLORED.']
        for i,(v,s,x) in enumerate(zip(rows,lines,pos),1):
            require(i==int(s[6:11])==int(v['system_row']) and s[12:16].strip()==v['atom'],'Display order changed')
            b=0. if v['chain']=='L' else lookup[v['chain'],v['resid']]
            display.append(s[:30]+'%8.3f%8.3f%8.3f'%tuple(x)+s[54:60]+'%6.2f'%b+s[66:])
        save(folder/(n+'-CA-RMSF-A.pdb'),'\n'.join(display+['END','']))
        commands.extend(['load '+n+'-CA-RMSF-A.pdb, '+obj,'hide everything, '+obj,
            'show cartoon, '+obj+' and chain B+C+D','show sticks, '+obj+' and chain L and not hydro',
            'color gray25, '+obj+' and chain L','color red, '+obj+' and chain L and elem O',
            'color marine, '+obj+' and chain L and elem N','color forest, '+obj+' and chain L and elem Cl+F'])
        # PDB rounds to 2 decimal places. Override display b values at full analysis precision.
        commands+=['alter (%s and chain %s and resi %s), b=%.15g'%(obj,ch,ri,v) for (ch,ri),v in lookup.items()]
    scale=max(.01,math.ceil(100*scale)/100.)
    commands+=['spectrum b, blue_white_red, (chain B+C+D), minimum=0, maximum=%.8g, byres=1'%scale,
               'rebuild','orient chain B+C+D','zoom all, 3.0','scene shared, store']
    for n in names:
        commands+=['disable all','enable pyd'+n[0],'png '+n+'-rmsf.png, width=1800, height=1500, dpi=300, ray=1']
    commands+=['enable all','disable all','enable pyd'+names[0][0]]
    save(folder/'render.pml','\n'.join(commands)+'\n')
    save(folder/'legend.json',dict(unit='CA RMSF (angstrom)',minimum=0,maximum=scale,
        palette='blue_white_red',reference=names[0],source='production start geometry, global backbone fit, synthetic'))
    if python:
        require(python.is_file(),'Specify a PyMOL Python executable')
        task=subprocess.run([str(python.resolve()),'-I','-m','pymol','-cq','render.pml'],cwd=str(folder),
            stdout=subprocess.PIPE,stderr=subprocess.STDOUT,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),timeout=300)
        log=task.stdout.decode('utf8','replace')
        require(task.returncode==0 and 'Error:' not in log and 'Traceback' not in log and
            all((folder/(n+'-rmsf.png')).is_file() for n in names),'PyMOL failed '+log[-800:])
        save(folder/'render.log',log)
    return scale
