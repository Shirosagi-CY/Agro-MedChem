"""P2.8.3 synthetic-only 3ABV-B dynamic protein-ligand contacts from verified P2.8.1/2 batches."""
from pathlib import Path
import argparse,csv,gzip,sys,tempfile,shutil,math
from collections import defaultdict
import numpy as np
import analyze282 as a,prep281 as p,motion282 as mo
import contacts283 as g,lifetime283 as life
from poses import csvrows
from mw import read,save,require,sha,table
SCHEMA='agro-283-interactions-1'
ID='site level donor hydrogen acceptor donor_row H_row acceptor_row reference_row mode allow_missing_samples '
HEADERS=[
    ID+'valid hits occupancy_pct episodes complete left_censored right_censored max_span_ps mean_observed_span_ps mean_complete_span_ps mean_complete_bins_ps single_sample bridged',
    ID+'episode start_row last_row start_step end_step start_ps last_ps hits bridged span_ps occupied_bins_ps left_censored right_censored',
    ID+'lag_ps lag_frames eligible continuous_hits survival raw_endpoint_hits endpoint_probability']
TIME='row step relative_ps part'.split()


def signals(mask):
    return {k:(mask&bit)!=0 for k,bit in g.MASKS.items()}


def residue_table(catalog,mask,pocket):
    rates=signals(mask)
    counts={k:v.sum(axis=0) for k,v in rates.items()}
    out=[]
    for i,k in enumerate(catalog['keys']):
        row=dict(site=k,residue=catalog['names'][k],in_pocket=int(k in pocket),
            selected=int(k in catalog['selected']),valid=len(mask))
        for name,v in counts.items():
            row[name+'_frames']=int(v[i])
            row[name+'_pct']=100*int(v[i])/len(mask)
        out.append(row)
    return out


def blocks(catalog,mask,clock,size):
    # Blocks are anchored at the first available frame of this window.
    for first in range(0,len(mask),size):
        stop=min(first+size,len(mask))
        counts={k:v.sum(axis=0) for k,v in signals(mask[first:stop]).items()}
        for i,site in enumerate(catalog['keys']):
            yield dict(block=first//size+1,site=site,start_ps=clock[first]['relative_ps'],
                last_ps=clock[stop-1]['relative_ps'],valid=stop-first,
                **{k:100*int(v[i])/(stop-first) for k,v in counts.items()})


def save_gz(path,fields,rows):
    with gzip.open(path,'xt',encoding='utf8',compresslevel=4,newline='') as fp:
        writer=csv.DictWriter(fp,fields)
        writer.writeheader()
        writer.writerows(rows)


def gzrows(path):
    with gzip.open(path,'rt',encoding='utf8',newline='') as fp:
        yield from csv.DictReader(fp)


def describe(rows,token,field):
    ids=[int(u) for u in token.split('+') if u]
    return '+'.join(str(rows[i-1][field]) for i in ids)


class Pairs:
    def __init__(self):
        self.byid={}
        self.candidates=defaultdict(int)
        self.n=0

    def update(self,event):
        row,step,t,kind,k,i,j,h,d,angle,axis,offset,nearest,hit=event
        self.n+=1
        self.candidates[kind]+=1
        if not hit:
            return
        pair=kind,k,i,j,h
        if pair not in self.byid:
            self.byid[pair]=[0,d,0.,d,0.,0.]
        v=self.byid[pair]
        v[0]+=1
        v[1]=min(d,v[1])
        v[2]+=d
        v[3]=max(d,v[3])
        v[4]+=angle or 0
        v[5]+=axis or 0

    def summary(self,rows,n):
        for (kind,k,i,j,h),(cnt,lo,total,hi,ang,axis) in sorted(self.byid.items()):
            require(cnt<=n,'Duplicate contact in one frame')
            yield dict(kind=kind,site=k,residue=rows[int(i.split('+')[0])-1]['residue'],
                protein=describe(rows,i,'atom'),ligand=describe(rows,j,'atom'),
                hydrogen=describe(rows,h,'atom'),protein_rows=i,ligand_rows=j,H_row=h,
                member_rows=describe(rows,j,'local_row'),R_reference_rows=describe(rows,j,'reference_row'),
                hits=cnt,valid=n,occupancy_pct=100*cnt/n,min_A=lo,mean_A=total/cnt,max_A=hi,
                mean_angle_deg=ang/cnt if kind!='HP' else '',
                mean_axis_deg=axis/cnt if kind in ('PF','PT','XB') else '')


def verify_input(source,motion,mo_doc,source_doc,n):
    q=mo_doc['members'][n]
    for f in ('original-atoms.csv','original-pose.sdf','atoms.csv','solute.csv','groups.json'):
        require(sha(source/n/f)==sha(motion/n/f),'Changed source identity '+f)
    require(q['task']==source_doc['members'][n]['task'] and q['identity']==source_doc['members'][n]['identity']
            and q['pocket']==source_doc['members'][n]['pocket'],'Mismatch in member, task, identity or pocket')
    return q


def audit_hb(actual,previous):
    require(len(actual)==len(previous),'D-H-A count mismatch')
    for event,old in zip(actual,previous):
        require(all(str(v)==old[k] if k not in ('DA_A','DHA_deg') else abs(float(old[k])-v)<1.e-7
                    for k,v in event.items()),'D-H-A identity or geometry mismatch')


def measure(args,source_doc,motion,n,out,settings):
    q=verify_input(args.source,args.motion,motion,source_doc,n)
    c=mo.setup(args.source/n,source_doc,n)
    d=out/n
    d.mkdir()
    for f in ('atoms.csv','solute.csv','original-atoms.csv','original-pose.sdf','bonds.csv'):
        shutil.copyfile(args.source/n/f,d/f)
    geo=g.Geometry(c,settings['geometry'],args.site,args.pair)
    cat=geo.catalog
    save(d/'features.json',cat)
    hb=mo.Hydrogen(c,motion['DA_A'],motion['DHA_deg'])
    prev=csvrows(args.motion/n/'timeseries.csv')
    prior=defaultdict(list)
    for r in csvrows(args.motion/n/'hbond-events.csv'):
        prior[int(r['step'])].append(r)
    clock=[]
    masks=[]
    distances=[]
    timeline=[]
    events=[]
    pairs=Pairs()
    dt=settings['interval_ps']
    with gzip.open(d/'contacts.csv.gz','xt',encoding='ascii',compresslevel=3,newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(g.FIELDS)
        for ix,x,box,m in p.decoded(args.source,source_doc,n):
            if not args.start_ps<ix['relative_ps']<=args.end_ps:
                continue
            index=len(clock)
            pos=ix['row']-int(prev[0]['row'])
            require(0<=pos<len(prev) and all(float(prev[pos][k])==v for k,v in ix.items())
                and (not index or (ix['row']==clock[-1]['row']+1 and abs(ix['relative_ps']-clock[-1]['relative_ps']-dt)<1.e-7)),
                'No bridging missing, repeated or unrelated frames')
            old=prev[pos]
            try:
                c.tracker.validate(x)
                hstat=hb.observe(x,ix)
                audit_hb(hb.events,prior[ix['step']])
                require(all(abs(float(old[k])-v)<1.e-7 for k,v in hstat.items()),'P2.8.2 contacts changed')
                mask,found,detail=geo.observe(x,ix,hb.events)
                distances.append([r[0] for r in detail])
                time={k:ix[k] for k in TIME}
                record=dict(time)
                for tag,(dist,i,j) in zip(geo.selections,detail):
                    record[tag+'_A']=dist
                    record[tag+'_protein_row']=i
                    record[tag+'_ligand_row']=j
                    if tag in [site+'|nearest' for site in mo.KEYS]:
                        require(abs(dist-float(old[tag.split('|')[0].replace(':','')+'_nearest_A']))<1.e-7,'Distance mismatch')
                timeline.append(record)
                for r in hb.events:
                    events.append((index,r['donor_row'],r['H_row'],r['acceptor_row']))
                hb.events.clear()
                for f in found:
                    pairs.update(f)
                writer.writerows(found)
                masks.append(mask)
                clock.append(time)
            except Exception as e:
                raise ValueError('%s step %s %s'%(n,ix['step'],str(e))) from e
            if (index+1)%5000==0:
                print(n,index+1,'verified frames',flush=True)
    count=len(clock)
    require(count>=2,'Need at least two frames')
    matrix=np.asarray(masks,dtype=np.uint8)
    np.savez_compressed(d/'fingerprints.npz',masks=matrix,**{k:np.array([r[k] for r in clock]) for k in TIME})
    save_gz(d/'distances.csv.gz',list(timeline[0]),timeline)
    table(d/'distance-summary.csv',[dict(measure=k,**a.stats(col)) for k,col in zip(geo.selections,np.array(distances).T)])
    perres=residue_table(cat,matrix,q['pocket'])
    table(d/'occupancy.csv',perres)
    block=blocks(cat,matrix,clock,settings['block_frames'])
    save_gz(d/'blocks.csv.gz',['block','site','start_ps','last_ps','valid',*g.MASKS],block)
    a.table_allow_empty(d/'pairs.csv',list(pairs.summary(c.rows,count)),
        'kind site residue protein ligand hydrogen protein_rows ligand_rows H_row member_rows R_reference_rows hits valid occupancy_pct min_A mean_A max_A mean_angle_deg mean_axis_deg')
    summary,episodes,curves=life.analyze(events,clock,c.rows,dt,settings['gap_frames'],settings['lag_frames'])
    for name,values,header in zip(['lifetimes','episodes','survival'],[summary,episodes,curves],HEADERS):
        a.table_allow_empty(d/(name+'.csv'),values,header)
    stats={}
    for kind,mask in signals(matrix).items():
        frames=int(mask.any(axis=1).sum())
        stats[kind]=dict(residues=int(mask.any(axis=0).sum()),frames=frames,any_pct=100*frames/count,
            mean_residues=float(mask.sum()/count))
    result=dict(member=n,task=q['task'],identity=q['identity'],pose_id=q['pose_id'],reference_H28_H29=q['R_reference_H28_H29'],
        count=count,first=clock[0],last=clock[-1],parts=sorted(set(v['part'] for v in clock)),pocket=q['pocket'],
        candidates=dict(pairs.candidates),records=pairs.n,triplets=len(events),distinct_pairs=len(pairs.byid),
        types=stats,source_checks=count,clock_contiguous=True,identity_checks=count,physical_analysis=False)
    save(d/'result.json',result)
    return result,perres


def comparison(members):
    order=list(members)
    first=members[order[0]]
    out=[]
    for i,site in enumerate(first):
        row={k:site[k] for k in ('site','residue','in_pocket','selected','valid')}
        for n in order:
            r=members[n][i]
            require(all(site[k]==r[k] for k in ('site','residue','in_pocket','selected','valid')),'Not matched residue windows')
            row.update({n[0]+'_'+k:float(r[k+'_pct']) for k in g.MASKS})
        if len(order)==2:
            row.update({'delta_pp_'+k:row['S_'+k]-row['R_'+k] for k in g.MASKS})
        out.append(row)
    return out

def verify(root):
    doc=p.seal(root)
    require(doc['schema']==SCHEMA and all(doc[k]==v for k,v in p.FLAGS.items()) and doc['members']
            and set(doc['members'])<=set(p.audit.NAMES) and doc['bits']==g.BITS and not any(
            f.suffix.lower() in ('.cpt','.xtc','.tpr','.trr','.edr','.chk') for f in root.rglob('*')),'Invalid preview')
    st=doc['settings']
    g.settings(st['geometry'])
    collected={}
    for n,q in doc['members'].items():
        d=root/n
        require(q==read(d/'result.json') and q['member']==n and q['identity']['cip']=={'13':n[0]} and
            q['count']==q['source_checks']==q['identity_checks'] and not q['physical_analysis'],'Bad result')
        p.audit.validate_map(csvrows(d/'atoms.csv'),n,q)
        cat=read(d/'features.json')
        rows=csvrows(d/'solute.csv')
        require(len(cat['keys'])==len(set(cat['keys']))==479 and len(rows)==mo.N,'Missing residues or atoms')
        lig=csvrows(d/'atoms.csv')
        require(all(int(r['system_row'])==i and int(r['dump_index'])==i-1 for i,r in enumerate(rows,1))
            and all(all(rows[mo.P+i][k]==r[k] for k in ('chain','atom','element','parent_system','reference_row')
                    if k in r) and rows[mo.P+i]['local_row']==r['member_row'] for i,r in enumerate(lig)),
            'Changed solute identity, hydrogen parent or reference row')
        require([mo.site(r) for r in rows if r['atom']=='CA']==cat['keys'] and
            [rows[j-1]['atom'] for i,j in cat['halogen_C_X']]==['Cl18','Cl19','Cl23'],
            'Changed protein or halogen identities')
        with np.load(d/'fingerprints.npz',allow_pickle=False) as file:
            mask=file['masks']
            require(mask.shape==(q['count'],479) and mask.dtype==np.uint8 and mask.max()<=31 and
                np.all(np.diff(file['row'])==1) and np.all(np.diff(file['step'])==st['stride']) and
                np.max(abs(file['relative_ps']-file['row']*st['interval_ps']))<1e-7 and
                all(file[k][0]==q['first'][k] and file[k][-1]==q['last'][k] for k in TIME),'Invalid frame grid')
            clock=[dict(zip(TIME,r)) for r in zip(*(file[k].tolist() for k in TIME))]
        require(st['start_ps']<clock[0]['relative_ps']<=st['start_ps']+st['interval_ps']+1e-7 and
            clock[-1]['relative_ps']<=st['end_ps']<clock[-1]['relative_ps']+st['interval_ps']+1e-7 and
            q['parts']==sorted(set(v['part'] for v in clock)),'Window or segment mismatch')
        verify_distances(d,cat,clock)
        recomputed=residue_table(cat,mask,q['pocket'])
        old=csvrows(d/'occupancy.csv')
        require(len(old)==479 and all(all(str(v)==r[k] for k,v in u.items()) for u,r in zip(recomputed,old)),
                'Occupancy mismatch')
        collected[n]=recomputed
        for k,v in signals(mask).items():
            require(q['types'][k]['frames']==int(v.any(axis=1).sum()),'Changed any-site rate')
        assert_event_consistency(d,cat,mask,clock,rows,st,q)
    matched=comparison(collected)
    old=csvrows(root/'comparison.csv')
    require(len(old)==len(matched) and all(all(str(v)==r[k] for k,v in u.items()) for u,r in zip(matched,old)),
            'Comparison mismatch')
    return doc


def verify_distances(d,cat,clock):
    src=iter(gzrows(d/'distances.csv.gz'))
    selected={k:(set(i),set(j)) for k,(i,j) in cat['distances'].items()}
    values={k:[] for k in selected}
    for ix in clock:
        r=next(src,None)
        require(r and all(float(r[k])==ix[k] for k in TIME),'Wrong distance frame or time')
        for tag,(i,j) in selected.items():
            val=float(r[tag+'_A'])
            require(int(r[tag+'_protein_row']) in i and int(r[tag+'_ligand_row']) in j
                and math.isfinite(val) and val>=0,'Wrong distance identity')
            values[tag].append(val)
    stats=csvrows(d/'distance-summary.csv')
    require(next(src,None) is None and [v['measure'] for v in stats]==list(values)
        and all(all(math.isclose(float(v[k]),w,rel_tol=1.e-12,abs_tol=1.e-12) for k,w in
            a.stats(values[v['measure']]).items()) for v in stats),'Distance statistic mismatch')


def assert_event_consistency(d,cat,mask,clock,rows,st,q):
    regen=np.zeros_like(mask)
    sites={k:i for i,k in enumerate(cat['keys'])}
    events=[]
    count=0
    hp={str(i) for i in cat['protein_hydrophobic']}
    hl={str(i) for i in cat['ligand_hydrophobic']}
    rings={'+'.join(map(str,v['atoms'])):v['site'] for v in cat['rings']}
    donors={str(i)+'+'+str(j) for i,j in cat['halogen_C_X']}
    acceptors={str(v[0])+'+'+str(j) for v in cat['acceptor_A_Y'] for j in v[1:]}
    cfg=st['geometry']
    for r in gzrows(d/'contacts.csv.gz'):
        count+=1
        idx=int(r['row'])-clock[0]['row']
        require(0<=idx<len(clock) and int(r['step'])==clock[idx]['step'] and
                float(r['relative_ps'])==clock[idx]['relative_ps'],'Changed event clock')
        kind=r['kind']
        pt,lg=r['protein'],r['ligand']
        distance=float(r['distance_A'])
        require(r['site']==mo.site(rows[int(pt.split('+',1)[0])-1]) and math.isfinite(distance) and distance>0,
                'Contact on wrong site or invalid distance')
        if kind=='HP':
            require(pt in hp and lg in hl and distance<=cfg['hp_A'] and r['hit']=='1','Hydrophobic typing mismatch')
        elif kind=='XB':
            hit=distance<=cfg['xb_A'] and float(r['angle_deg'])>=cfg['cxa_deg'] and (
                cfg['xay_low']<=float(r['axis_deg'])<=cfg['xay_high'])
            require(pt in acceptors and lg in donors and str(int(hit))==r['hit'],'Wrong X-bond decision')
        elif kind in ('PF','PT','PI'):
            want=g.pi_class(distance,float(r['angle_deg']),float(r['axis_deg']),float(r['offset_A']),
                    float(r['closest_A']),cfg)
            require(rings[pt]==r['site'] and rings[lg]=='L:1' and kind==want and
                r['hit']==str(int(want!='PI')),'Wrong ring classification')
        else:
            require(kind=='HB' and r['hit']=='1','Unknown event type')
        if r['hit']=='0':
            continue
        regen[idx,sites[r['site']]]|=g.BITS[kind]
        if kind=='HB':
            i,h,j=[int(r[k]) for k in ('protein','hydrogen','ligand')]
            require(rows[h-1]['element']=='H' and rows[h-1]['parent_system']==str(i)
                and mo.site(rows[i-1])==r['site'] and rows[j-1]['atom'] in ('O16','O20','N4') and j>mo.P
                and float(r['distance_A'])<=st['DA_A'] and float(r['angle_deg'])>=st['DHA_deg'],'Bad HB mapping')
            events.append((idx,i,h,j))
    require(q['records']==count and np.array_equal(mask,regen) and len(events)==q['triplets'],'Contact history mismatch')
    for name,items in zip(('lifetimes','episodes','survival'),
                life.analyze(events,clock,rows,st['interval_ps'],st['gap_frames'],st['lag_frames'])):
        old=csvrows(d/(name+'.csv'))
        require(len(old)==len(items) and all(all(str(v)==r[k] for k,v in u.items()) for u,r in zip(items,old)),
            'Changed '+name)


def run(args):
    if args.action=='verify':
        return verify(args.check)
    p.fresh(args.out,args.source,args.motion)
    sources=[args.source,args.motion]
    hashes=[sha(d/'manifest.json') for d in sources]
    motion=a.verify(args.motion)
    require(motion['source']==hashes[0],'P2.8.1 and P2.8.2 must be the same archive')
    doc=p.verify(args.source)
    require(doc['clock']==motion['clock'],'Wrong source clock')
    names=[args.member] if args.member else list(motion['members'])
    require(all(n in motion['members'] for n in names),'Member not available')
    if args.start_ps is None:
        args.start_ps=motion['start_ps']
    if args.end_ps is None:
        args.end_ps=motion['end_ps']
    require(motion['start_ps']<=args.start_ps<args.end_ps<=motion['end_ps'],'Outside source window')
    stride=doc['clock']['intervals_steps']['nstxout-compressed']
    dt=doc['clock']['dt_ps']*stride
    block=round(args.block_ps/dt)
    require(block>=1 and abs(block*dt-args.block_ps)<1e-7 and 0<=args.gap_frames<=100
            and 0<=args.max_lag_ps<=doc['clock']['duration_ns']*1000,'Invalid lag, block size or gap')
    settings=dict(geometry={k:getattr(args,k) for k in g.DEFAULTS},stride=stride,interval_ps=dt,
        block_frames=block,gap_frames=args.gap_frames,lag_frames=int(args.max_lag_ps/dt),
        start_ps=args.start_ps,end_ps=args.end_ps,DA_A=motion['DA_A'],DHA_deg=motion['DHA_deg'])
    with tempfile.TemporaryDirectory(dir=str(args.out.parent),prefix='preview283_') as wd:
        out=Path(wd)/'out'
        out.mkdir()
        result={}
        sites={}
        for n in names:
            result[n],sites[n]=measure(args,doc,motion,n,out,settings)
        table(out/'comparison.csv',comparison(sites))
        require(all(p.seal(d) and sha(d/'manifest.json')==h for d,h in zip(sources,hashes)),'Source changed')
        meta=p.w.r.minimize.publish(out,dict(schema=SCHEMA,**p.FLAGS,source=hashes[0],motion=hashes[1],
            route=doc['route'],members=result,settings=settings,bits=g.BITS,charge_source='ZERO_PLACEHOLDER'))
        require(verify(out)==meta,'Verification error')
        p.commit(out,args.out)
    return meta


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    subs=cli.add_subparsers(dest='action',required=True)
    subs.add_parser('verify').add_argument('--check',type=Path,required=True)
    sub=subs.add_parser('preview',allow_abbrev=False)
    for key in ('source','motion','out'):
        sub.add_argument('--'+key,type=Path,required=True)
    sub.add_argument('--member',choices=p.audit.NAMES)
    sub.add_argument('--site',action='append',default=[],help='Additional residue, e.g. C:35')
    sub.add_argument('--pair',action='append',default=[],help='Original atom names, e.g. B:173:HE1/O16')
    sub.add_argument('--gap-frames',default=1,type=int)
    sub.add_argument('--max-lag-ps',default=1000.,type=float)
    sub.add_argument('--block-ps',default=1000.,type=float)
    sub.add_argument('--start-ps',type=float)
    sub.add_argument('--end-ps',type=float)
    for key,v in g.DEFAULTS.items():
        sub.add_argument('--'+key.replace('_','-'),dest=key,type=float,default=v)
    try:
        meta=run(cli.parse_args())
        print('P2.8.3 SYNTHETIC ONLY | zero simulation steps',[(k,q['count']) for k,q in meta['members'].items()])
    except Exception as e:
        sys.exit('Interaction REVIEW '+str(e))
