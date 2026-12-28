"""P2.8.2. Synthetic-only, full-precision solute RMSD, RMSF, Rg and direct H bonds."""
from pathlib import Path
import argparse,sys,tempfile,csv,math,shutil
import numpy as np
import prep281 as p,motion282 as mo
from mw import require,read,save,table,sha
from poses import csvrows

SCHEMA='agro-282-motion-1'
META=('step','time_ps','relative_ps','part','row')
EPS=1.e-9


def stats(y):
    v=np.array(y,float)
    require(len(v) and np.isfinite(v).all(),'Nonfinite measurement')
    lo,med,hi=np.percentile(v,[25,50,75])
    return dict(count=len(v),mean=float(np.mean(v)),sd=float(np.std(v)),median=float(med),
                q25=float(lo),q75=float(hi),minimum=float(v.min()),maximum=float(v.max()),last=float(v[-1]))


def compare(n,rows):
    out=[]
    for left,right in mo.MATCHES:
        x,y=[np.array([v[k+'_A'] for v in rows]) for k in (left,right)]
        out.append(dict(member=n,protein_measure=left,ligand_measure=right,
            protein_mean_A=float(x.mean()),ligand_mean_A=float(y.mean()),
            protein_last_A=float(x[-1]),ligand_last_A=float(y[-1]),valid_frames=len(x),
            protein_greater=int(((x-y)>EPS).sum()),equal_within_tol=int((abs(x-y)<=EPS).sum()),
            ligand_greater=int(((y-x)>EPS).sum()),tol_A=EPS))
    return out


def table_allow_empty(path,rows,header):
    if rows:
        table(path,rows)
    else:
        with path.open('x',encoding='utf-8-sig',newline='') as f:
            csv.writer(f).writerow(header.split())


def quick_views(d,fluct):
    protein=[v for v in fluct if v['fit']=='protein' and v['group']=='C_alpha']
    local={v['system_row']:v['RMSF_A'] for v in fluct if v['fit'].startswith('chain-') and v['group'].startswith('CA_')}
    pocket={v['system_row']:v['RMSF_A'] for v in fluct if v['fit']=='pocket' and v['group']=='Pocket_CA'}
    require(len(protein)==len(local)==479 and pocket,'C-alpha outputs incomplete')
    ca=[dict(v,chain_local_A=local[v['system_row']],pocket_fit_A=pocket.get(v['system_row'],'')) for v in protein]
    table(d/'residues.csv',ca)
    table(d/'pocket.csv',[v for v in ca if v['in_pocket']])
    ligand={}
    for v in fluct:
        if v['group']=='LIG' and v['fit'] in ('protein','pocket','ligand'):
            label=v['member_row']
            ligand.setdefault(label,{k:x for k,x in v.items() if k not in ('fit','group','RMSF_A')})
            ligand[label][v['fit']+'_fit_A']=v['RMSF_A']
    require(list(ligand)==list(map(str,range(1,43))),'Missing ordered ligand data')
    table(d/'ligand.csv',list(ligand.values()))
    return ca


def export_xvg(out,rows,fields):
    lines=['# P2.8.2 SYNTHETIC ONLY, relative production time, derived in Python',
           '@ xaxis label "Time (ns)"','@ yaxis label "RMSD (angstrom)"']
    for i,name in enumerate(fields):
        lines.append('@ s%d legend "%s"'%(i,name))
    for row in rows:
        lines.append(' '.join('%.12g'%v for v in [row['relative_ps']/1000,*[row[k+'_A'] for k in fields]]))
    save(out/'rmsd.xvg','\n'.join(lines)+'\n')


def events(rows,threshold,hold):
    runs=[]
    active=[]
    for row in [*rows,None]:
        if row and row['ligand_pose_A']>threshold:
            active.append(row)
        elif active:
            start,end=active[0]['relative_ps'],active[-1]['relative_ps']
            if end-start>=hold:
                runs.append(dict(start_ps=start,end_ps=end,span_ps=end-start,count=len(active),
                    maximum_A=max(r['ligand_pose_A'] for r in active),
                    largest_gap_A=max(r['pocket_nearest_A'] for r in active),
                    max_COM_A=max(r['ligand_COM_A'] for r in active)))
            active=[]
    return runs


def process(a,doc,n,d):
    c=mo.setup(a.source/n,doc,n)
    m=mo.Metrics(c,a.pair,a.mass_rmsd,a.da_A,a.dha_deg)
    d.mkdir()
    for f in ('atoms.csv','solute.csv','original-atoms.csv','original-pose.sdf','groups.json'):
        shutil.copyfile(a.source/n/f,d/f)
    import export281
    save(d/'production.pdb',export281.pdb(c.rows,c.ref))
    plan={}
    for label,(fit,group) in m.pairs.items():
        plan[label]=dict(fit=fit,fit_group=mo.FIT[fit],fit_count=len(c.groups[mo.FIT[fit]]),
            measure_group=group,measure_count=len(c.groups[group]),fit_weight='mass' if doc['mass_weighted'] else 'equal',
            rmsd_weight='mass' if a.mass_rmsd else 'equal',
            reference='original_docking' if fit=='docking' else doc['reference'])
    save(d/'selections.json',plan)
    table(d/'selections.csv',[dict(metric=k,**v) for k,v in plan.items()])
    samples=[]
    for ix,x,cell,mat in p.decoded(a.source,doc,n):
        if not (a.start_ps<ix['relative_ps']<=a.end_ps):
            continue
        try:
            samples.append(m.add(ix,x,mat))
        except Exception as exc:
            raise ValueError('%s step %d: %s'%(n,ix['step'],exc)) from exc
        if len(samples)%2500==0:
            print(n,len(samples),'validated frames',flush=True)
    require(len(samples)>=2,'RMSF needs at least two available frames')
    table(d/'timeseries.csv',samples)
    runs=events(samples,a.pose_A,a.hold_ps)
    table_allow_empty(d/'motion-events.csv',runs,'start_ps end_ps span_ps count maximum_A largest_gap_A max_COM_A')
    export_xvg(d,samples,m.pairs)
    fluctuations=m.details()
    table(d/'rmsf.csv',fluctuations)
    ca=quick_views(d,fluctuations)
    sites,pairs=m.hb.occupancy(len(samples))
    table(d/'residue-occupancy.csv',sites)
    table_allow_empty(d/'hbonds.csv',pairs,'site residue donor donor_row acceptor acceptor_row frames valid occupancy_pct')
    table_allow_empty(d/'hbond-events.csv',m.hb.events,'step relative_ps site residue donor hydrogen acceptor donor_row H_row acceptor_row member_row R_reference DA_A DHA_deg')
    comp=compare(n,samples)
    table(d/'methods.csv',comp)
    stats_by_key={key:stats([r[key] for r in samples]) for key in samples[0] if key not in META}
    table(d/'summary.csv',[dict(metric=k,**v) for k,v in stats_by_key.items()])
    totals={}
    for k in ('B','C','D','all','pocket'):
        selection=[v for v in ca if v['in_pocket'] and k=='pocket' or k=='all' or v['chain']==k]
        totals[k]=dict(residues=len(selection),global_mean_A=float(np.mean([v['RMSF_A'] for v in selection])),
            local_mean_A=float(np.mean([v['pocket_fit_A' if k=='pocket' else 'chain_local_A'] for v in selection]))
            if k!='all' else None)
    result=dict(member=n,task=c.status['task'],identity=c.identity,pose_id=c.status['pose_id'],
        synthetic_only=True,physical_analysis=False,reference=doc['reference'],count=len(samples),
        first_ps=samples[0]['relative_ps'],last_ps=samples[-1]['relative_ps'],first_step=samples[0]['step'],
        last_step=samples[-1]['step'],parts=sorted(set(s['part'] for s in samples)),
        pocket=c.status['pocket'],selections=plan,summary=stats_by_key,comparisons=comp,ca_rmsf=totals,
        R_reference_H28_H29=[int(r['reference_row']) for r in c.lig[27:29]],C13=n[0],
        charge_source='ZERO_PLACEHOLDER',n_donor_H=len(m.hb.h),acceptors=[c.rows[i]['atom'] for i in m.hb.a],
        unique_hbond_pairs=len(pairs),hbond_frames=sum(1 for x in samples if x['nHbond']>0),
        pose_events=runs,H_triplets=len(m.hb.events),hbonds=pairs,ligand_rigid_test=stats_by_key['ligand_internal_A']['maximum']<EPS)
    save(d/'result.json',result)
    return result,ca


def same_numbers(x,y):
    return x.keys()==y.keys() and all(math.isclose(v,y[k],rel_tol=1e-12,abs_tol=1.e-13) for k,v in x.items())


def verify_atoms(d,ca,lig,q):
    solute=csvrows(d/'solute.csv')
    require(len(solute)==mo.N and len(ca)==479 and len(lig)==42,'Incomplete identity table')
    groups=read(d/'groups.json')
    require([int(r['system_row']) for r in ca]==groups['C_alpha'] and
            [int(r['system_row']) for r in lig]==groups['LIG'],'Order differs from source groups')
    for r in ca+lig:
        i=int(r['system_row'])
        require(all(solute[i-1][key]==r[key] for key in ('atom','element','resid','residue','chain','dump_index',
            'reference_row','parent_system','system_row')) and int(r['dump_index'])==i-1 and int(r['frames'])==q['count']
            and all(math.isfinite(float(v)) and float(v)>=0 for k,v in r.items() if k.endswith('_A') and v),
            'Changed RMSF identity or values')
    for key in ('protein','ligand_internal','ligand_pose','ligand_global'):
        fit,grp=mo.PAIRS[key]
        plan=q['selections'][key]
        require(plan['fit']==fit and plan['fit_group']==mo.FIT[fit] and plan['measure_group']==grp and
                plan['measure_count']==len(groups[grp]) and plan['fit_count']==len(groups[mo.FIT[fit]]),
                'Changed primary fit/measurement')
    pairs=set()
    contacts=set()
    for r in csvrows(d/'hbond-events.csv'):
        donor,h,acceptor=[solute[int(r[k])-1] for k in ('donor_row','H_row','acceptor_row')]
        require(h['element']=='H' and h['parent_system']==donor['system_row'] and donor['element'] in ('N','O')
            and r['hydrogen']==h['atom'] and r['site']==mo.site(donor) and r['donor']==donor['atom']
            and r['acceptor']==acceptor['atom'] in q['acceptors'] and r['R_reference']==acceptor['reference_row']
            and r['member_row']==acceptor['local_row'] and acceptor['chain']=='L','Wrong hydrogen bond mapping')
        pairs.add((int(r['step']),r['donor_row'],r['acceptor_row']))
        contacts.add(int(r['step']))
    require(len(contacts)==q['hbond_frames'],'Hydrogen bond frame mismatch')
    return pairs


def verify(root):
    s=p.seal(root)
    require(s['schema']==SCHEMA and all(s[k]==v for k,v in p.FLAGS.items()) and
        s['members'] and set(s['members'])<=set(p.audit.NAMES) and not any(f.suffix.lower() in
        ('.cpt','.xtc','.trr','.tpr','.edr','.chk') for f in root.rglob('*')),'Invalid motion evidence')
    clock=s['clock']
    stride=clock['intervals_steps']['nstxout-compressed']
    for n,q in s['members'].items():
        d=root/n
        require(q==read(d/'result.json') and q['member']==n and q['identity']['cip']=={'13':n[0]}
            and q['selections']==read(d/'selections.json') and q['synthetic_only'] and not q['physical_analysis'],
            'Changed member or analysis configuration')
        atoms=csvrows(d/'atoms.csv')
        p.audit.validate_map(atoms,n,dict(q,reference_H28_H29=q['R_reference_H28_H29']))
        lig=csvrows(d/'ligand.csv')
        require(len(lig)==42 and all(all(r[k]==v[k] for k in ('atom','system_row','parent_system',
                'member_row','reference_row','element')) for r,v in zip(atoms,lig)),'Wrong ligand RMSF order')
        ca=csvrows(d/'residues.csv')
        require(len(ca)==len({(v['chain'],v['resid']) for v in ca})==479 and
            [x for x in ca if x['in_pocket']=='1']==csvrows(d/'pocket.csv'),'Incomplete C-alpha data')
        pairs=verify_atoms(d,ca,lig,q)
        series=[{k:float(v) for k,v in r.items()} for r in csvrows(d/'timeseries.csv')]
        require(len(series)==q['count']>=2 and all(
            v['row']==series[0]['row']+i and v['step']==clock['initial_step']+stride*v['row'] and
            abs(v['relative_ps']-v['row']*stride*clock['dt_ps'])<1e-6 and s['start_ps']<v['relative_ps']<=s['end_ps']
            and all(math.isfinite(z) and z>=0 for z in v.values()) for i,v in enumerate(series)) and
            q['pose_events']==events(series,s['pose_A'],s['hold_ps']) and q['comparisons']==compare(n,series),'Invalid temporal grid or method comparison')
        from collections import Counter
        hcounts=Counter(t for t,_,_ in pairs)
        require(all(v['nHbond']==hcounts[int(v['step'])] for v in series)
            and all(same_numbers(stats([v[k] for v in series]),m) for k,m in q['summary'].items()) and
            sum(v['nHbond'] for v in series)==sum(r['frames'] for r in q['hbonds']) and
            len(csvrows(d/'hbond-events.csv'))==q['H_triplets'],'Changed statistics or hydrogen counts')
    return s


def run(a):
    if a.action=='verify':
        return verify(a.check)
    p.fresh(a.out,a.source)
    source=sha(a.source/'manifest.json')
    doc=p.verify(a.source)
    clock=doc['clock']
    limit=clock['duration_ns']*1000
    if a.end_ps is None:
        a.end_ps=limit
    require(0<=a.start_ps<a.end_ps<=limit and 2.0<=a.da_A<=5 and 90<=a.dha_deg<=180,'Check window and H-bond cutoffs')
    require(math.isfinite(a.pose_A) and a.pose_A>0 and math.isfinite(a.hold_ps) and a.hold_ps>=0,'Invalid pose event settings')
    names=[a.member] if a.member else list(doc['members'])
    require(all(n in doc['members'] for n in names),'Member not available')
    with tempfile.TemporaryDirectory(dir=str(a.out.parent),prefix='motion282_') as wd:
        root=Path(wd)/'out'
        root.mkdir()
        results={}
        ca={}
        for n in names:
            results[n],ca[n]=process(a,doc,n,root/n)
        table(root/'methods.csv',[v for r in results.values() for v in r['comparisons']])
        if len(names)==2:
            delta=[]
            for r,v in zip(ca['R-Pyd'],ca['S-Pyd']):
                require(all(r[k]==v[k] for k in ('chain','resid','residue','atom','in_pocket')),
                        'Cannot compare unmatched residues or pockets')
                delta.append(dict(chain=r['chain'],resid=r['resid'],residue=r['residue'],pocket=r['in_pocket'],
                    R_A=r['RMSF_A'],S_A=v['RMSF_A'],S_minus_R_A=v['RMSF_A']-r['RMSF_A']))
            table(root/'delta-CA.csv',delta)
        require(p.seal(a.source)==doc and sha(a.source/'manifest.json')==source,'Source changed')
        info=p.w.r.minimize.publish(root,dict(schema=SCHEMA,source=source,**p.FLAGS,members=results,
            clock=clock,route=doc['route'],start_ps=a.start_ps,end_ps=a.end_ps,DA_A=a.da_A,DHA_deg=a.dha_deg,pose_A=a.pose_A,hold_ps=a.hold_ps,
            fit_mass=doc['mass_weighted'],rmsd_mass=a.mass_rmsd,reference=doc['reference'],
            primary=['protein','ligand_internal'],required_companion='ligand_pose',
            protocol='Independent least-squares fits for internal deformation. Always retain pocket-frame pose RMSD.'))
        require(verify(root)==info,'Publication mismatch')
        p.commit(root,a.out)
    return info


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    sub=cli.add_subparsers(dest='action',required=True)
    sub.add_parser('verify').add_argument('--check',type=Path,required=True)
    arg=sub.add_parser('preview',allow_abbrev=False)
    arg.add_argument('--source',type=Path,required=True)
    arg.add_argument('--out',type=Path,required=True)
    arg.add_argument('--member',choices=p.audit.NAMES)
    arg.add_argument('--start-ps',type=float,default=0)
    arg.add_argument('--end-ps',type=float)
    arg.add_argument('--da-A',type=float,default=3.5)
    arg.add_argument('--dha-deg',type=float,default=150.)
    arg.add_argument('--pose-A',type=float,default=2.)
    arg.add_argument('--hold-ps',type=float,default=200.)
    arg.add_argument('--mass-rmsd',action='store_true')
    arg.add_argument('--pair',action='append',default=[],help='Additional fit/measurement, e.g. protein/Pocket_Heavy')
    try:
        doc=run(cli.parse_args())
        print('P2.8.2 SYNTHETIC | zero integration steps',[(k,v['count']) for k,v in doc['members'].items()])
    except Exception as ex:
        sys.exit('Motion REVIEW '+str(ex))
