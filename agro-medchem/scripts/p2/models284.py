"""Export paired structure statistics with one shared residue and frame convention."""
import csv
import numpy as np
from mw import save,table,require
import motion282 as mo,stats284 as st
from frames284 import NAMES


def finite(v):
    return float(v) if np.isfinite(v) else ''


def write_corr(path,labels,x):
    with path.open('x',encoding='utf-8-sig',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['site']+labels)
        for k,r in zip(labels,x):
            writer.writerow([k]+['%.10f'%v if np.isfinite(v) else '' for v in r])


def common(root,args,contexts,data):
    r=contexts[NAMES[0]]
    ca=r.groups['C_alpha']
    ids=ca if args.pca_group=='ca' else r.groups['Pocket_CA']
    selected=np.flatnonzero(np.isin(ca,ids))
    labels=[mo.site(r.rows[i]) for i in ca]
    table(root/'residues.csv',[dict(dccm_row=j+1,site=labels[j],residue=r.rows[i]['residue'],
         pdb_serial=r.rows[i]['pdb_serial'],system_row=int(i)+1,pocket=int(labels[j] in r.status['pocket']),
         PCA=int(i in ids)) for j,i in enumerate(ca)])
    matrix=st.paired_pca([v.ca if args.pca_group=='ca' else v.ca[:,selected] for v in data.values()])
    np.savez_compressed(root/'basis.npz',**matrix,ca_rows=ids+1)
    eigen=matrix['values_A2']
    ratio=matrix['ratios']
    scores=matrix['scores_A']
    between=matrix['between_A2']
    table(root/'spectrum.csv',[dict(PC=i+1,eigenvalue_A2=float(v),fraction=float(ratio[i]),
        cumulative=float(ratio[:i+1].sum()),between_A2=float(between[i]) if i<len(between) else '',
        within_A2=float(matrix['within_A2'][i]) if i<len(between) else '') for i,v in enumerate(eigen)])
    vectors=matrix['axes'].reshape(-1,3,len(between))
    table(root/'loadings.csv',[dict(site=labels[j],system_row=int(ca[j])+1,PC=k+1,x=v[0],y=v[1],z=v[2],
        weight_pct=100*float(v@v)) for k in range(min(5,len(between))) for j,v in zip(selected,vectors[:,:,k])])
    require(args.cluster_pcs<=scores.shape[-1],'Requested cluster dimensions exceed resolved PCA rank')
    pc=scores[:,:,:args.cluster_pcs]
    x=pc.reshape(-1,args.cluster_pcs)
    trials=[]
    for k in sorted(set([args.clusters]+[i for i in range(2,7) if i<len(x)//2])):
        center,lab,value=st.partition(x,k,args.seed)
        quality,sample=st.silhouette(x,lab)
        trials.append(dict(k=k,chosen=int(k==args.clusters),inertia_A2=value,mean_silhouette=quality,origins=sample))
        if k==args.clusters:
            clusters=lab.reshape(2,-1)
            centroids=center
    table(root/'cluster-sensitivity.csv',trials)
    table(root/'centers.csv',[dict(cluster=k,**{'PC%d_A'%(j+1):v for j,v in enumerate(center)})
                                  for k,center in enumerate(centroids,1)])
    z={'pc':scores[:,:,:2],'site':np.stack([v.dist for v in data.values()])}
    fields={n:{} for n in data}
    sensitivity=[]
    for tag,pts in z.items():
        for bins in sorted(set([max(4,args.bins//2),args.bins,min(160,args.bins*2)])):
            edges=st.common_edges(pts,bins)
            for i,n in enumerate(data):
                hist=np.histogram2d(*pts[i].T,bins=edges)[0].astype(int)
                peak=hist.max()
                peak_set=np.argwhere(hist==peak)
                sensitivity.append(dict(member=n,field=tag,bins=bins,occupied=int(np.count_nonzero(hist)),
                        peak_count=int(peak),peak_pct=100*peak/len(pts[i]),tied_peaks=len(peak_set),
                        low_frames=int(hist[(st.energy(hist,args.temperature_K)<=args.low_kcal)&(hist>=args.min_hits)].sum())))
                if bins==args.bins:
                    fields[n][tag]=st.landscape(pts[i],edges,args.temperature_K,args.low_kcal,args.min_hits,args.max_regions)
    table(root/'grid-sensitivity.csv',sensitivity)
    overview=dict(pca_atoms=len(ids),fit=args.fit,rank=int(matrix['numerical_rank']),
        PC1_pct=float(100*ratio[0]),PC2_pct=float(100*ratio[1]),between_pct=float(matrix['between_fraction']*100),
        retained_pct=float(ratio[:args.cluster_pcs].sum()*100),effectively_1D=bool(ratio[0]>=.99))
    return scores,clusters,fields,labels,overview


def correlations(root,contexts,data,labels):
    matrices=[]
    result={}
    by_chain=[]
    for n,v in data.items():
        c=contexts[n]
        ligids=c.groups['LIG_Heavy']-mo.P
        order=sorted(ligids,key=lambda i:int(c.lig[i]['reference_row']))
        mass=c.mass[mo.P:]
        com=np.einsum('i,nij->nj',mass,v.lig)/mass.sum()
        # Each group is centered at its own time mean. Preserve true ligand motion.
        a=np.concatenate([v.ca,com[:,None],v.lig[:,order]],axis=1)
        matrix,rms=st.dccm(a)
        matrices.append(matrix)
        names=labels+['LIG_COM']+['Rref_'+c.lig[i]['reference_row'] for i in order]
        np.savez_compressed(root/n/'dccm.npz',correlations=matrix,rmsf_A=rms,labels=np.array(names))
        write_corr(root/n/'dccm.csv',names,matrix)
        table(root/n/'ligand-columns.csv',[dict(dccm_column=481+j,name=names[480+j],
            atom=c.lig[i]['atom'],member_row=int(i)+1,system_row=int(i)+1+mo.P,
            reference_row=c.lig[i]['reference_row']) for j,i in enumerate(order)])
        chain=np.array([s[0] for s in labels])
        for k,u in enumerate('BCD'):
            for w in 'BCD'[k:]:
                block=matrix[:479,:479][np.ix_(chain==u,chain==w)]
                if u==w:
                    block=block[np.triu_indices(len(block),1)]
                valid=block[np.isfinite(block)]
                by_chain.append(dict(member=n,chain1=u,chain2=w,valid_pairs=len(valid),
                    mean_correlation=finite(valid.mean()) if len(valid) else '',
                    mean_abs=finite(abs(valid).mean()) if len(valid) else ''))
        result[n]=dict(valid=int(np.isfinite(rms).sum()-np.sum(rms<=1.e-9)),
            zero_fluctuation=int((rms<=1.e-9).sum()),CA_rmsf_mean=float(rms[:479].mean()))
        del a
    delta=matrices[1]-matrices[0]
    write_corr(root/'dccm-S-minus-R.csv',names,delta)
    table(root/'chains.csv',by_chain)
    table(root/'ligand-correlations.csv',[dict(site=k,in_pocket=int(k in c.status['pocket']),
        R=finite(matrices[0][i,479]),S=finite(matrices[1][i,479]),delta=finite(delta[i,479]))
        for i,k in enumerate(labels)])
    return result


def sample_metrics(v,index):
    if v.masks is None:
        return {}
    masks=v.masks[index]
    return {k+'_pct':float(100*np.any((masks&bit)>0,axis=1).mean()) for k,bit in
        [('HB',1),('HP',2),('PI',12),('XB',16)]}


def member(root,args,v,scores,cluster,fields):
    d=root/v.n
    count=len(cluster)
    requested={}
    summaries=[]
    table(d/'clusters.csv',cluster_rows(args,v,scores,cluster,requested))
    for tag,(f,picks) in fields.items():
        np.savez_compressed(d/(tag+'-fel.npz'),**f)
        h=f['count']
        xx,yy=f['x_edges'],f['y_edges']
        table(d/(tag+'-fel.csv'),[dict(ix=i,iy=j,x0=xx[i],x1=xx[i+1],y0=yy[j],y1=yy[j+1],hits=int(h[i,j]),
            probability=h[i,j]/count,delta_kcal=finite(f['dG'][i,j]),region=int(f['regions'][i,j]))
            for i,j in np.ndindex(h.shape)])
        if tag=='pc':
            h1=h.sum(1)
            energy=st.energy(h1,args.temperature_K)
            table(d/'pc1-profile.csv',[dict(left=xx[i],right=xx[i+1],hits=int(value),probability=value/count,
                delta_kcal=finite(energy[i])) for i,value in enumerate(h1)])
        for pick in picks:
            tagid='%s-%02d'%(tag,pick['region'])
            i=pick['index']
            requested[tagid]=i
            inside=np.flatnonzero(f['frame_region']==pick['region'])
            summaries.append(dict(id=tagid,field=tag,**pick,**v.times[i],cluster=int(cluster[i]),
                **sample_metrics(v,inside)))
    table(d/'regions.csv',summaries)
    rows=[]
    for i,ix in enumerate(v.times):
        row=dict(ix,**{'PC%d_A'%(k+1):v0 for k,v0 in enumerate(scores[i])},
            B173_O16_A=v.dist[i,0],D91_O16_A=v.dist[i,1],cluster=int(cluster[i]))
        for tag,(f,picks) in fields.items():
            u,w=f['frame_bin'][i]
            row.update({tag+'_region':int(f['frame_region'][i]),tag+'_delta_kcal':float(f['dG'][u,w]),
                tag+'_bin_x':int(u),tag+'_bin_y':int(w)})
        if v.masks is not None:
            for k,bit in [('HB',1),('HP',2),('PI',12),('XB',16)]:
                row[k+'_residues']=int(np.count_nonzero(v.masks[i]&bit))
        rows.append(row)
    table(d/'projections.csv',rows)
    return requested,rows,summaries


def cluster_rows(args,v,scores,labels,requested):
    rows=[]
    for k in range(1,args.clusters+1):
        subset=np.flatnonzero(labels==k)
        row=dict(cluster=k,frames=len(subset),pct=100*len(subset)/len(labels))
        if len(subset):
            i,distance=st.medoid(scores[:,:args.cluster_pcs],subset)
            tag='cluster-%02d'%k
            requested[tag]=i
            row.update(id=tag,row=v.times[i]['row'],step=v.times[i]['step'],
                relative_ps=v.times[i]['relative_ps'],mean_dist_A=distance,**sample_metrics(v,subset))
        rows.append(row)
    keys=max(rows,key=len).keys()
    return [{k:r.get(k,'') for k in keys} for r in rows]
