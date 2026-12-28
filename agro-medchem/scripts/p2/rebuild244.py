"""Verified P2.3 member-specific charges -> fresh, protected P2.4 assembly."""
import argparse
from decimal import Decimal as D
import ligands,charges,charge_io,resp_source,static243 as evidence,wet
from mw import read,sha,require
from poses import csvrows,load_poses,preflight

IDENTITY=('molecule','pose_id','member_row','source_row','atom','element','parent_row','reference',
          'reference_row','reference_parent','sobtop_row','amber_row','itp_row','gro_row','gaff2_type')


def match_charge_rows(base,accepted):
    require(len(base)==len(accepted)>0,'Incomplete member charge table')
    for i,(a,b) in enumerate(zip(base,accepted),1):
        require(all(str(a[k])==str(b[k]) for k in IDENTITY)
            and int(a['member_row'])==int(a['itp_row'])==i and not a['resp2_e']
            and a['reference_row']==a['decoded_reference_row'],'Charge identity or parent mismatch')
    require(sorted(int(a['reference_row']) for a in base)==list(range(1,len(base)+1)),
            'Non-bijective charge map')


def insert(p,base,merged,member_itp,values):
    native=[r['gaff2_type'] for r in base]
    types=['PYD_'+k for k in native]
    require(types==[r['system_type'] for r in base],'Ligand type mapping changed')
    resp_source.net(values,p['charge'],'member integration')
    orig,src_terms=charge_io.inspect(member_itp,p,native,values)
    new=evidence.assign(merged,values)
    atoms,terms=charge_io.inspect(new,p,types,values)
    require(terms==src_terms and all(a[0]==b[0] and a[2:]==b[2:] for a,b in zip(orig,atoms)),
            'P2.3 ITP and merged ligand differ')
    return values,new


def check_source(doc,baseline):
    link=baseline['inputs']
    require(doc['mode']=='apply' and doc['real_charges'] is True and doc['simulation_ready'] is False
        and doc['job_sha256']==link['job_sha256'] and doc['reference']==link['reference']
        and set(doc['members'])==set(baseline['members']),'Only same-task P2.3 apply is valid')
    s=doc['source']
    require(s['job_sha256']==link['job_sha256'] and s['charge_coordinates']=='individual selected poses'
            and s['delta']==.5,'Require confirmed dual-phase RESP2(0.5)')
    param=doc['parameters']
    require(param['policy']==link['nitrogen'] and param['profile']=='GAFF 2.2.30'
        and all(param[k]==link[k] for k in ('draft_sha256','p22_sha256')),'GAFF draft or policy changed')
    for name,member in doc['members'].items():
        info=baseline['members'][name]['summary']
        require(member['charge_status']=='VERIFIED_RESP2' and member['pose_id']==info['pose_id']
            and member['formal_charge']==0 and member['atoms']==info['last']-info['first']+1,
            'Wrong pose, count or formal charge')


class Rebuild:
    status='VERIFIED_RESP2'
    title='P2.4.4 | MODE B | VERIFIED_RESP2 | REVIEW_PARAMETERS | PREVIEW ONLY | NO MD'

    def __init__(self,a,root,baseline):
        source=a.charged or root/'charges'
        job,_,_,report=preflight(a.job)
        resp_source.precheck(a.analysis,job,report)
        args=argparse.Namespace(job=a.job,previous=a.previous,draft=a.draft,analysis=a.analysis,
             amber_home=a.amber_home,check=source,out=source,action='verify',gmx=getattr(a,'gmx',None))
        if a.action=='preview' and not a.charged:
            charges.run(argparse.Namespace(**{**vars(args),'action':'apply'}))
        doc=charges.run(args)
        check_source(doc,baseline)
        self.proof=dict(archive_sha256=sha(source/'manifest.json'),source=doc['source'],
                        supplied_apply=bool(a.charged),job_sha256=doc['job_sha256'])
        self.folder=source
        self.members={}
        for r in csvrows(source/'rows.csv'):
            self.members.setdefault(r['molecule'],[]).append(r)
        self.reference={int(r['member_row']):r for r in self.members[doc['reference']]}

    def merge(self,p,rows,content):
        name=p['molecule']
        accepted=self.members[name]
        match_charge_rows(rows,accepted)
        values=[]
        for r in accepted:
            ref=self.reference[int(r['reference_row'])]
            q=D(r['resp2_e'])
            require(int(ref['reference_row'])==int(ref['member_row']) and
                    all(ref[k]==r[k] for k in ('gas_file_row','water_file_row','gas_e','water_e','resp2_e'))
                    and q==(D(r['gas_e'])+D(r['water_e']))/2==D(r['itp_e'])==D(r['expanded_e']),
                    'Dual-phase value or row differs from the reference')
            values.append(q)
        return insert(p,rows,content,(self.folder/name/'ligand.itp').read_text('utf8'),values)

    def finish(self,name,rows,before,after):
        for i,(r,c) in enumerate(zip(rows,self.members[name])):
            for key in ('gas_file_row','water_file_row','gas_e','water_e','resp2_e','itp_e'):
                r[key]=c[key]
            r['charge_status']=self.status
            for label,proof in [('water',before),('final',after)]:
                for key,val in proof['charge_readback'][i].items():
                    r[label+'_dump_'+key]=val


def reconstruct(a,root,baseline,adapter,verify):
    # Use only the validated dry topology and final configuration, never the old solvent as input.
    cfg=baseline['config']
    destination=root/'rebuilt'
    opt=dict(vars(a),action='verify' if verify else 'preview',check=destination,out=destination,
             seed=cfg['seed'],salt=cfg['salt_mol_L'],rmin=cfg['rmin_nm'])
    result=wet.run(argparse.Namespace(**opt),adapter)
    require(all(result[k]==baseline[k] for k in ('inputs','box','dry_manifest_sha256','config','assets','salt')),
            'Rebuild used a different structure, solvent source, force field or settings')
    for name,checks in result['members'].items():
        require((destination/name/'boxed.gro').read_bytes().split(b'\n',1)[1]==
                (a.wet/name/'boxed.gro').read_bytes().split(b'\n',1)[1],
                'Reconstruction moved the dry solute')
        require(checks['reconstructed']['formal_charge_e']==0 and checks['summary']['net_e']==0
                and not checks['summary']['simulation_ready'],'Neutrality or preview guard lost')
    return result
