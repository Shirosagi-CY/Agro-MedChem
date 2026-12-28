"""Separate small template test. No production branch and no Pyd data."""
from argparse import Namespace
from decimal import Decimal as D
import numpy as np
import em,export252 as xp,review252,charges,charge_io,charge_templates,protocol251 as pt
import static251 as check,static243 as ev,static24 as st
from mw import require,sha
from poses import preflight,csvrows,validate_xyz
from stereo_map import stereo,placed,labels


def run(a,root,tools,verify):
    job,mols,atoms,_=preflight(a.job)
    poses=charge_templates.templates(job,mols,atoms)
    proof=charges.run(Namespace(action='verify',job=a.job,analysis=a.analysis,check=a.benchmark,
                  previous=None,draft=None,amber_home=a.amber_home))
    require(proof['mode']=='benchmark' and proof['source']['charge_coordinates']=='P0 templates'
            and proof['real_charges'] and proof['source']['delta']==.5,'Expected genuine template delivery')
    rows=csvrows(a.benchmark/'rows.csv')
    ref=[r for r in rows if r['molecule']==proof['reference']]
    result=dict(test_only=True,charge_status='TEMPLATE_ONLY',blockers=['TEMPLATE_ONLY'],
        source_sha256=sha(a.benchmark/'manifest.json'),source=proof['source'],members={})
    mapping=[]
    for name,p in poses.items():
        folder=root/name
        src=a.benchmark/name
        if not verify:
            folder.mkdir()
        emit=lambda f,d:em.preview.emit(folder,f,d,verify)
        member=[r for r in rows if r['molecule']==name]
        q=review252.mixture(member,ref,p['charge'])
        mode='benchmark'
        pos={i:1000 for i,r in enumerate(member,1) if r['element']!='H'}
        params=dict(pt.BASE,emtol=1000,emstep=.005,nsteps=0,
                    define='-DAGRO_P252_TEMPLATE -DPOSRES_LIG_EM1')
        emit('em1.mdp',xp.mdp(params,mode))
        emit('ligand_types.itp',xp.header(mode)+xp.tail(src/'ligand_types.itp'))
        emit('ligand.itp',xp.ligand(src/'ligand.itp',p,member,q,mode))
        emit('posre_ligand.itp',xp.header(mode)+pt.posre(pos))
        top=xp.tail(src/'ligand.top').replace('#include "ligand.itp"','#include "ligand.itp"\n'
            '#ifdef POSRES_LIG_EM1\n#include "posre_ligand.itp"\n#endif')
        emit('topol.top',xp.wrap(top,mode))
        gro=(src/'ligand.gro').read_text('ascii').splitlines()
        edge=max(12.,float(np.ptp(p['xyz'],axis=0).max()/10+4))
        emit('system.gro','\n'.join([name+' | TEMPLATE ONLY',*gro[1:-1],(' %12.6f'%edge)*3])+'\n')
        dump,expanded=xp.compile_em1(folder,mode,params,tools,verify)
        baseline=(src/'static/expanded.txt').read_text('utf8')
        require(charge_io.sections(expanded)==charge_io.sections(baseline),'Changed template topology')
        types=[r['gaff2_type'] for r in member]
        charge_io.inspect(expanded,p,types,q)
        got,error=charge_io.read_dump(dump,p,types,q)
        parts=ev.blocks(dump)
        require(len(parts)==2 and [t for k,t in st.interactions(parts[1],'POSRES')]==[(j,) for j in pos],
                'Template restraint mismatch')
        xyz=check.vectors(parts[-1],'x',len(member))*10
        validate_xyz(p['mol'],xyz)
        mapping+=xp.trace(p,member,q,parts[1],expanded,mode)
        status=dict(molecule=name,atoms=len(member),hydrogens=sum(r['element']=='H' for r in member),
            sum_resp2_e=str(sum(q)),max_print_error_e=str(max(v[2] for v in got)),
            cip=labels(stereo(placed(p['mol'],xyz))),max_dump_error_A=error,charge_status='TEMPLATE_ONLY',
            compiled_steps=0,steps_executed=0,mdrun=False)
        result['members'][name]=status
        emit('checks.json',status)
    return result,mapping
