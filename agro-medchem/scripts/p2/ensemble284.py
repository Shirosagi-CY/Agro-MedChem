"""P2.8.4 paired B/C/D preview only. XTC display images and physical trajectories are not accepted."""
import argparse,os,sys,tempfile,math
from pathlib import Path
if __name__=='__main__':
    for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ.setdefault(v,'3')
import numpy as np
import frames284 as f,stats284 as st,models284 as m,prep281 as p,motion282 as mo
from mw import save,require,read,sha,table
from poses import csvrows

SCHEMA='agro-284-ensemble-1'
OPTIONS=('fit','pca_group','start_ps','end_ps','stride','bins','temperature_K','low_kcal','min_hits',
         'max_regions','clusters','seed','cluster_pcs')


def check_member(root,doc,c,n,ref,basis,member):
    d=root/n
    q=doc['members'][n]
    opts=doc['options']
    rows=csvrows(d/'projections.csv')
    r=csvrows(d/'representatives.csv')
    require(read(d/'result.json')==q and q['count']==len(rows)>=10 and len(r)==q['rep_count']
        and q['identity']['cip']=={'13':n[0]} and q['min_det']>.999999,'Invalid member, CIP or count')
    p.audit.validate_map(csvrows(d/'atoms.csv'),n,q)
    with np.load(d/'transforms.npz',allow_pickle=False) as file:
        tr=file['matrices']
        clock=doc['clock']
        stride=clock['intervals_steps']['nstxout-compressed']
        dt=stride*clock['dt_ps']
        expected=np.array([i for i in range(1,clock['xtc_intervals']+1)
            if opts['start_ps']<dt*i<=opts['end_ps']][::opts['stride']])
        require(tr.shape==(len(rows),4,3) and np.isfinite(tr).all() and
            np.max(abs(np.linalg.det(tr[:,:3])-1))<1.e-8 and
            np.max(abs(tr[:,:3]@tr[:,:3].transpose(0,2,1)-np.eye(3)))<1.e-8 and
            np.array_equal(file['row'],expected) and np.array_equal(file['step'],clock['initial_step']+stride*expected)
            and np.max(abs(file['relative_ps']-expected*dt))<1.e-6 and all(
                np.array_equal(file[k],[float(v[k]) for v in rows]) for k in f.TIME),'Bad transforms or clock')
    pcs=basis['scores_A'][member]
    require(np.array_equal(pcs,np.array([[float(v['PC%d_A'%(j+1)]) for j in range(pcs.shape[1])] for v in rows])),
            'PC projection mismatch')
    with np.load(d/'dccm.npz',allow_pickle=False) as data:
        matrix=data['correlations']
        valid=data['rmsf_A']>1e-9
        require(matrix.shape==(506,506) and np.allclose(matrix,matrix.T,equal_nan=True) and
            np.array_equal(np.isfinite(matrix),valid[:,None]&valid) and np.allclose(matrix.diagonal()[valid],1) and
            np.nanmax(abs(matrix))<=1.00000001 and list(data['labels'][:479])==[mo.site(c.rows[i]) for i in c.groups['C_alpha']],
            'Wrong DCCM symmetry, order, bounds or masks')
    targets={}
    for tag in ('pc','site'):
        z=pcs[:,:2] if tag=='pc' else np.array([[float(v[k]) for k in ('B173_O16_A','D91_O16_A')] for v in rows])
        with np.load(d/(tag+'-fel.npz'),allow_pickle=False) as field:
            expected,picks=st.landscape(z,(field['x_edges'],field['y_edges']),opts['temperature_K'],
                opts['low_kcal'],opts['min_hits'],opts['max_regions'])
            require(all(np.allclose(field[k],u,equal_nan=True,atol=1e-10,rtol=0) for k,u in expected.items())
                and all(int(v[tag+'_region'])==w for v,w in zip(rows,field['frame_region'])),'Wrong FEL assignment')
            targets.update({tag+'-%02d'%x['region']:x['index'] for x in picks})
    lab=np.array([int(v['cluster']) for v in rows])
    x=pcs[:,:opts['cluster_pcs']]
    centers=np.array([[float(v['PC%d_A'%(j+1)]) for j in range(x.shape[1])] for v in csvrows(root/'centers.csv')])
    require(np.array_equal(lab,st.cdist(x,centers).argmin(1)+1),'Wrong joint cluster assignment')
    for k in range(1,opts['clusters']+1):
        idx=np.flatnonzero(lab==k)
        if len(idx):
            targets['cluster-%02d'%k]=st.medoid(x,idx)[0]
    require(len(targets)==len(r) and set(targets)=={v['id'] for v in r},'Missing representative')
    for v in r:
        i=targets[v['id']]
        stamp={k:float(rows[i][k]) for k in f.TIME}
        require(all(v[k]==w for k,w in rows[i].items()) and v['member']==n,'Wrong representative frame')
        y=f.verify_rep(d/'representatives'/v['id'],c,tr[i],stamp,v['source_digest'])
        with np.load(d/'representatives'/(v['id']+'.npz'),allow_pickle=False) as file:
            fit=p.b.fit(file['whole_A'],ref,c.groups[f.FIT[opts['fit']]],None)
        a,b=f.key_ids(c.rows)
        require(np.max(abs(fit-tr[i]))<1.e-8 and
            np.max(abs((y[basis['ca_rows']-1].ravel()-basis['mean_A'])@basis['axes']-pcs[i]))<1.e-8 and
            np.max(abs(np.linalg.norm(y[a]-y[b],axis=1)-[float(v[k]) for k in ('B173_O16_A','D91_O16_A')]))<1.e-8,
            'Wrong shared reference, projection or ligand distance')
    return rows


def verify(root):
    doc=p.seal(root)
    require(doc['schema']==SCHEMA and tuple(doc['members'])==f.NAMES and all(doc[k]==v for k,v in p.FLAGS.items())
        and not any(v.suffix.lower() in ('.xtc','.tpr','.trr','.cpt','.edr','.chk') for v in root.rglob('*')),
        'Not a paired synthetic ensemble')
    contexts={n:mo.setup(root/n,doc,n) for n in f.NAMES}
    f.check_pair(*contexts.values())
    ref=contexts[f.NAMES[0]].ref
    with np.load(root/'basis.npz',allow_pickle=False) as basis:
        expected=contexts[f.NAMES[0]].groups['C_alpha' if doc['options']['pca_group']=='ca' else 'Pocket_CA']+1
        require(np.array_equal(basis['ca_rows'],expected),'PCA reference rows have changed')
        axes=basis['axes']
        scores=basis['scores_A']
        require(np.allclose(axes.T@axes,np.eye(axes.shape[1]),atol=1.e-9) and abs(scores.mean((0,1))).max()<1.e-8 and
            np.allclose(scores.var((0,1)),basis['values_A2'][:axes.shape[1]],atol=1.e-12,rtol=1.e-7)
            and abs(basis['ratios'].sum()-1)<1.e-9,'Invalid shared eigensystem')
        batches=[check_member(root,doc,c,n,ref,basis,j) for j,(n,c) in enumerate(contexts.items())]
        require(len(batches[0])==len(batches[1]) and all(all(u[k]==v[k] for k in f.TIME if k!='part')
            for u,v in zip(*batches)),'Unmatched time axis')
    require(csvrows(root/'representatives.csv')==[row for n in f.NAMES
            for row in csvrows(root/n/'representatives.csv')],'Changed representative index')
    for tag in ('pc','site'):
        with np.load(root/f.NAMES[0]/(tag+'-fel.npz')) as u,np.load(root/f.NAMES[1]/(tag+'-fel.npz')) as v:
            require(all(np.array_equal(u[k],v[k]) for k in ('x_edges','y_edges')),'Unmatched grid')
    return doc


def run(args):
    if args.action=='verify':
        return verify(args.check)
    sources=[d for d in (args.source,args.contacts) if d]
    p.fresh(args.out,*sources)
    hashes=[sha(d/'manifest.json') for d in sources]
    doc,contexts,interaction=f.prepare(args)
    stop=doc['clock']['duration_ns']*1000
    if args.end_ps is None:
        args.end_ps=stop
    require(0<=args.start_ps<args.end_ps<=stop and args.stride>=1 and 4<=args.bins<=160 and
        0<args.temperature_K<1000 and 0<=args.low_kcal<100 and args.min_hits>0 and 1<=args.max_regions<=20 and
        2<=args.clusters<=12 and 1<=args.cluster_pcs<=20 and args.seed>=0,'Invalid sampling or analysis settings')
    ref=contexts[f.NAMES[0]].ref
    with tempfile.TemporaryDirectory(dir=str(args.out.parent),prefix='ensemble284_') as wd:
        root=Path(wd)/'out'
        root.mkdir()
        data={n:f.collect(args,c,ref,doc,interaction,root/n) for n,c in contexts.items()}
        f.check_times(data)
        scores,groups,fields,labels,overview=m.common(root,args,contexts,data)
        details=m.correlations(root,contexts,data,labels)
        results={}
        allreps=[]
        for j,(n,v) in enumerate(data.items()):
            chosen,rows,regions=m.member(root,args,v,scores[j],groups[j],fields[n])
            reps=f.extract(args,contexts[n],doc,v,root/n,chosen,rows)
            results[n]=dict(member=n,**v.qc,rep_count=len(reps),dccm=details[n],
                region_count={k:int(field[0]['regions'].max()) for k,field in fields[n].items()})
            save(root/n/'result.json',results[n])
            allreps.extend(reps)
        table(root/'representatives.csv',allreps)
        require(all(p.seal(d) and sha(d/'manifest.json')==h for d,h in zip(sources,hashes)),'Changed source')
        meta=p.w.r.minimize.publish(root,dict(schema=SCHEMA,**p.FLAGS,inputs=hashes,clock=doc['clock'],
            members=results,options={k:getattr(args,k) for k in OPTIONS},overview=overview,
            route=doc['route'],common_reference='R-Pyd production start',mass_weighted=False,
            fits=[args.fit],charge_source='ZERO_PLACEHOLDER',thermodynamic_inference=False))
        require(verify(root)==meta,'Output changed during verification')
        p.commit(root,args.out)
    return meta


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    subs=cli.add_subparsers(dest='action',required=True)
    subs.add_parser('verify').add_argument('--check',type=Path,required=True)
    arg=subs.add_parser('preview',allow_abbrev=False)
    arg.add_argument('--source',type=Path,required=True)
    arg.add_argument('--contacts',type=Path)
    arg.add_argument('--out',type=Path,required=True)
    arg.add_argument('--fit',choices=list(f.FIT),default='backbone')
    arg.add_argument('--pca-group',choices=['ca','pocket-ca'],default='ca')
    for key,val in [('start-ps',0.),('end-ps',None),('stride',1),('bins',32),('temperature-K',300.),
                    ('low-kcal',1.),('min-hits',5),('max-regions',3),('clusters',4),('seed',42),('cluster-pcs',2)]:
        arg.add_argument('--'+key,type=int if isinstance(val,int) else float,default=val)
    try:
        result=run(cli.parse_args())
        print('P2.8.4 SYNTHETIC',result['overview'])
    except Exception as exc:
        sys.exit('Ensemble REVIEW '+str(exc))
