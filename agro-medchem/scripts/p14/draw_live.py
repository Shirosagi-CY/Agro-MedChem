"""Render registered Trp173 / Tyr91 pocket views from the approved 3ABV Vina poses."""
import argparse, csv, json, math
from pathlib import Path
import pymol
from pymol import cmd


def render(pose,selected,out):
    path=pose/'md'/selected['ligand']
    cmd.reinitialize()
    cmd.set('max_threads',2)
    cmd.set('retain_order',1)
    cmd.set('orthoscopic',1)
    cmd.set('ray_shadows',0)
    cmd.set('ray_opaque_background',0)
    cmd.set('antialias',2)
    cmd.set('specular',.17)
    cmd.set('ambient',.46)
    cmd.set('depth_cue',0)
    cmd.set('ray_trace_fog',0)
    cmd.set('valence',0)
    cmd.viewport(1440,1160)
    cmd.load(str(path/'complex.pdb'),'protein')
    cmd.remove('protein and hetatm')
    cmd.load(str(path/'pose.sdf'),'pyd')
    cmd.hide('everything')
    assert cmd.count_atoms('pyd')==42
    cmd.select('keyB','protein and chain B and resi 173')
    cmd.select('keyD','protein and chain D and resi 91')
    cmd.select('site','keyB or keyD')
    cmd.show('cartoon','protein and ((chain B and resi 168-179) or (chain D and resi 87-96))')
    cmd.set('cartoon_transparency',.82)
    cmd.set_color('cloud',[.73,.79,.85])
    cmd.set('cartoon_color','cloud')
    cmd.set_color('slate',[.20,.30,.45])
    cmd.set_color('rose',[.83,.33,.20])
    cmd.set_color('pine',[.02,.49,.44])
    cmd.set_color('carbon',[.10,.17,.21])
    cmd.color('slate','site and elem C')
    cmd.color('pine' if selected['ligand']=='R-Pyd' else 'rose','pyd and elem C')
    for k,h in [('N','0x2362B9'),('O','0xD53448'),('Cl','0x599635'),('F','0x59B9C6')]:
        cmd.color(h,'(pyd or site) and elem '+k)
    cmd.show('sticks','((site and not name N+C+O) or pyd) and not hydro')
    cmd.set('stick_radius',.135,'site')
    cmd.set('stick_radius',.17,'pyd')
    cmd.show('spheres','pyd and not hydro')
    cmd.set('sphere_scale',.136,'pyd')
    # Rank is the zero-based atom position in the loaded ligand object.
    cmd.select('acceptor','pyd and rank 15 and elem O')
    assert cmd.count_atoms('acceptor')==1
    for key,donor in [('B:173','keyB and name NE1'),('D:91','keyD and name OH')]:
        measured=cmd.get_distance(donor,'acceptor')
        assert abs(measured-selected['min_'+key+'_A'])<.002
        if selected['bonds_'+key]==1:
            cmd.distance('contact',donor,'acceptor')
            cmd.hide('labels','contact')
            cmd.set('dash_radius',.051)
            cmd.set('dash_length',.14)
            cmd.set('dash_gap',.11)
            cmd.color('0xBE850B','contact')
    cmd.set_view([.5906543,-.0841506,.8025248,.6083521,.6998291,-.374362,
                  -.5301275,.7093363,.4645503,0.,0.,-42.,-21.088,-26.72,59.617,30.,54.,20.])
    return cmd.get_view()


def main(a):
    data=json.loads((a.dock/'selection.json').read_text('utf8'))
    assert [s['ligand'] for s in data['selected']]==['R-Pyd','S-Pyd']
    a.out.mkdir(parents=True)
    view=None
    for selected in data['selected']:
        candidate=render(a.pose,selected,a.out)
        if view is None:
            view=candidate
        cmd.set_view(view)
        name=selected['ligand']
        cmd.save(str(a.out/(name+'.pse')))
        cmd.png(str(a.out/(name+'.png')),width=1440,height=1160,dpi=300,ray=1,quiet=1)
        print('Rendered',name,flush=True)
    (a.out/'view.json').write_text(json.dumps(list(view)))


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--dock',type=Path,default=Path('live-dock'))
    cli.add_argument('--pose',type=Path,default=Path('live-pose'))
    cli.add_argument('--out',type=Path,required=True)
    main(cli.parse_args())
