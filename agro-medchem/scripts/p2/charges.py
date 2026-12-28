"""P2.3. Write verified RESP2(0.5) or perform a separate row probe. Static checks only."""
from decimal import Decimal as D
from pathlib import Path
import sys, argparse, shutil
import ligands, evaluate230, resp_source, charge_io, charge_templates
from gaussian_io import binary
from poses import load_poses, preflight, local_sites, csvrows
from mw import require, sha, read, save, table, scratch
from stereo_map import labels

SCHEMA='agro-p23-1'


def project(p,src,values,ref):
    rows=csvrows(src/'atom-map.csv')
    n=len(p['rows'])
    require(len(rows)==n and set(values)==set(range(1,n+1)),'Incomplete member data')
    m={}
    for j,(r,parent) in enumerate(zip(rows,p['rows']),1):
        i=parent['reference_row']
        require(all(r[k]==str(parent[k]) for k in ('member_row','reference_row','parent_row',
                    'reference_parent','molecule','element','atom','pose_id','reference','source_row'))
                and r['itp_row']==r['gro_row']==r['amber_row']==r['member_row']==str(j)
                and not r['resp2_e'],'Draft map, origin, charge or index differs')
        if parent['element']=='H':
            require([parent['parent_row']]==p['near'][j] and
                    p['rows'][parent['parent_row']-1]['reference_row']==parent['reference_parent'],
                    'Mismatched hydrogen parent')
        record=values[j]
        require(all(str(record[k])==r[k] for k in ('member_row','reference_row','molecule','element','parent_row')),
                'Charge row identity or H mapping differs from pose')
        require(i in ref,'Missing reference charge')
        m[j]=record['value']
        for field in ('itp_row','member_row','reference_row'):
            r[field]=int(r[field])
    charges=ligands.member_values(rows,ref,m)
    require({r['reference_row']:charges[r['itp_row']-1] for r in rows}==ref,'Failed inverse charge projection')
    return rows,charges


def probe_vectors(poses,n):
    # Zero-sum unique tags, outside the real RESP2 input/output schema.
    ref={i:D(2*i-n-1)/1000 for i in range(1,n+1)}
    return {name:{r['member_row']:dict(r,value=ref[r['reference_row']]) for r in p['rows']}
            for name,p in poses.items()},ref


def member(folder,src,p,pose_ref,values,ref,mode,gmx,verify):
    probe=mode=='probe'
    template=mode=='benchmark'
    local=local_sites(pose_ref,p)
    rows,q=project(p,src,values,ref)
    resp_source.net(q,0 if probe else p['charge'],'member projection')
    types=[r['gaff2_type'] for r in rows]
    texts=charge_io.make_text(src,p,types,q,probe,template)
    if not verify:
        folder.mkdir()
        if not probe:
            for file,data in texts.items():
                save(folder/file,data)
            shutil.copyfile(src/'ligand.gro',folder/'ligand.gro')
        charge_io.compile_static(src,p,texts,folder/'static',gmx)
    results,checks=charge_io.readback(src,folder,p,types,q,texts,probe)
    records=[]
    for row,(itp,pp,a,b,err,tol) in zip(rows,results):
        j=row['member_row']
        r=values[j]
        item={k:row[k] for k in ('molecule','pose_id','member_row','source_row','atom','element','parent_row',
             'reference','reference_row','reference_parent','sobtop_row','amber_row','itp_row','gro_row','gaff2_type')}
        i=row['reference_row']
        if probe:
            decoded=int((a*1000+len(rows)+1)/2)
            require(a==b==D(itp)==D(pp)==ref[i] and decoded==i,'Incorrect row test readback')
            item.update(decoded_reference_row=decoded,resp2_e='',status='NONPHYSICAL_TEST_ONLY')
        else:
            item.update(gas_file_row=r['gas_file_row'],water_file_row=r['water_file_row'],
                gas_e=r['gas_e'],water_e=r['water_e'],resp2_e=r['resp2_e'],itp_e=itp,expanded_e=pp,
                dump_q_e=str(a),dump_qB_e=str(b),abs_dump_error_e=str(err),dump_tolerance_e=str(tol),
                status='TEMPLATE_ONLY' if template else 'REVIEW_PARAMETERS')
        records.append(item)
    status='WAITING_RESP2' if probe else 'VERIFIED_RESP2'
    meta=dict(molecule=p['molecule'],reference=pose_ref['molecule'],cip=labels(p['mol']),pose_id=p['pose_id'],
              atoms=len(q),hydrogens=sum(x['element']=='H' for x in rows),charge_status=status,
              formal_charge=p['charge'],sum_resp2_e='' if probe else format(sum(q),'.11f'),
              max_dump_error_e=checks['max_dump_error_e'],simulation_ready=False)
    return records,meta,local,checks


def run(args):
    verify=args.action=='verify'
    root=args.check if verify else args.out
    if verify:
        require(sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip(),'Manifest changed')
        stored=read(root/'manifest.json')
        require(stored['schema']==SCHEMA and stored['files']==ligands.hashes(root),'Missing or changed P2.3 files')
        mode=stored['mode']
    else:
        mode=args.action
        require(not root.exists(),'Use a new output directory')
    require(mode in ('probe','apply','benchmark'),'Unsupported charge mode')
    template=mode=='benchmark'
    probe=mode=='probe'
    job,mols,rows,report=preflight(args.job)
    require(0<len(mols)<=50 and len({m['name'].casefold() for m in job['members']})==len(mols),
            'Invalid group size or ambiguous member names')
    if not probe:
        resp_source.precheck(args.analysis,job,report)
    require((not template)==(job.get('origin')=='confirmed_pose'),
            'Use apply/probe for confirmed poses and benchmark for a P1.1 reference pair')
    if template:
        require(not args.draft and not args.previous,'Do not mix confirmed poses with P0 templates')
        poses=charge_templates.templates(job,mols,rows)
        base=root/'template-baseline'
        param=dict(policy='library',profile='GAFF 2.2.30',status='TEMPLATE_ONLY')
    else:
        require(args.draft and args.previous,'Provide --draft P2.2.2 and --from P2.2')
        poses,_=load_poses(args.job)
        base=args.draft
        check=evaluate230.verify(args.job,args.previous,base,args.amber_home)
        param=dict(policy=check['policy'],profile=check['profile'],status=check['status'],
                   draft_sha256=sha(base/'manifest.json'),p22_sha256=sha(args.previous/'manifest.json'))
    if probe:
        require(not args.analysis,'Do not supply a charge file to a row test')
        payload,ref=probe_vectors(poses,report['atom_count'])
        proof=dict(nonphysical=True,description='Zero-sum ID markers only. No RESP2 available or assigned.')
    else:
        payload,ref,proof=resp_source.delivery(args.analysis,job,mols,rows,report)
        for values in payload.values():
            for row in values.values():
                row['value']=D(row['resp2_e'])
    doc=dict(schema=SCHEMA,mode=mode,source=proof,job_sha256=report['job_sha256'],reference=job['reference'],
             parameters=param,simulation_ready=False,mdrun=False,real_charges=not probe,members={})
    if not verify:
        for path in (args.job,args.previous,args.analysis,args.draft):
            if path:
                require(path.resolve() not in root.resolve().parents,'Place outputs outside inputs')
        if not template:
            require(args.job.parent.resolve() not in root.resolve().parents,'Place outputs outside pose task')
        gmx=binary(args.gmx,['gmx','gmx_mpi'])
        root.mkdir(parents=True)
    if template:
        charge_templates.prepare(args,poses,job,base,verify)
        param['parameter_sha256']=sha(base/'forcefield.json')
    all_rows=[]
    summaries=[]
    stereo=[]
    with scratch('verify23_') as tmp:
        for name,p in poses.items():
            records,meta,sites,checks=member(root/name,base/name,p,poses[job['reference']],
                    payload[name],ref,mode,None if verify else gmx,verify)
            doc['members'][name]=dict(meta,readback=checks)
            summaries.append(meta)
            all_rows.extend(records)
            stereo.extend(dict(molecule=name,**s) for s in sites)
            print(name,meta['cip'],meta['atoms'],meta['charge_status'],'static readback OK')
        outputs={'summary':summaries,'stereo':stereo,'rows':all_rows,
                 'hydrogens':[r for r in all_rows if r['element']=='H']}
        for key,data in outputs.items():
            if data:
                file=key+'.csv'
                table((tmp if verify else root)/file,data)
                if verify:
                    require(sha(tmp/file)==sha(root/file),'Derived charge report differs: '+file)
    doc['files']=ligands.hashes(root)
    if verify:
        require(stored==doc,'Reconstructed charge proof differs')
    else:
        save(root/'manifest.json',doc)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print(mode,len(all_rows),'rows.',param['status'],'No simulation.')
    return doc


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('apply','probe','benchmark','verify'):
        p=sub.add_parser(action)
        p.add_argument('--job',type=Path,required=True)
        p.add_argument('--analysis',type=Path,required=action in ('apply','benchmark'),
                       help='Verified P1.5.2 analyze root, including imported, inputs, analysis and delivery')
        p.add_argument('--draft',type=Path,required=action in ('apply','probe'),help='P2.2.2 result folder')
        p.add_argument('--from',dest='previous',type=Path,required=action in ('apply','probe'),help='P2.2 result folder')
        p.add_argument('--amber-home',type=Path)
        if action=='verify':
            p.add_argument('--check',type=Path,required=True)
        else:
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--gmx')
        if action=='benchmark':
            p.add_argument('--obabel')
            p.add_argument('--sobtop-dir',type=Path)
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.3 REVIEW: '+str(exc))
