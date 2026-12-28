"""Sampled direct H-bond episodes, right/left censoring, and time-origin survival curves."""
import numpy as np
from mw import require


def segments(active):
    boundaries=np.flatnonzero(np.diff(np.r_[False,active,False]))
    return boundaries.reshape((-1,2))


def bridge(active,gap):
    filled=active.copy()
    for first,end in segments(~active):
        if first>0 and end<len(active) and end-first<=gap:
            filled[first:end]=True
    return filled


def survival(raw,filled,limit):
    """Per identity. Only count time origins with observed follow-up, never wrap."""
    n=len(raw)
    step=np.arange(n)
    stop=np.minimum.accumulate(np.where(filled,n,step)[::-1])[::-1]
    for lag in range(min(limit,n-1)+1):
        origins=raw[:n-lag]
        total=int(origins.sum())
        uninterrupted=int((origins & (stop[:n-lag]>step[:n-lag]+lag)).sum())
        coincident=int((origins & raw[lag:]).sum())
        yield dict(lag_frames=lag,eligible=total,continuous_hits=uninterrupted,
            survival=uninterrupted/total if total else '',raw_endpoint_hits=coincident,
            endpoint_probability=coincident/total if total else '')


def summarize(identity,raw,clock,dt,gap,limit):
    require(len(raw)==len(clock) and len(raw)>=2 and raw.dtype==bool and raw.any(),'Invalid H-bond history')
    require(gap>=0 and dt>0 and limit>=0 and
        all(abs(b['relative_ps']-a['relative_ps']-dt)<1e-7 and b['row']==a['row']+1
            for a,b in zip(clock,clock[1:])),'Cannot bridge missing frames')
    result=[]
    episodes=[]
    curves=[]
    for allowance in ([0,gap] if gap else [0]):
        mode='strict' if not allowance else 'gap'
        label=dict(identity,mode=mode,allow_missing_samples=allowance)
        filled=bridge(raw,allowance)
        parts=[]
        for i,(first,end) in enumerate(segments(filled),1):
            n=int(end-first)
            observed=int(raw[first:end].sum())
            u,v=clock[first],clock[end-1]
            parts.append(dict(label,episode=i,start_row=u['row'],last_row=v['row'],start_step=u['step'],
                end_step=v['step'],start_ps=u['relative_ps'],last_ps=v['relative_ps'],
                hits=observed,bridged=n-observed,span_ps=(n-1)*dt,occupied_bins_ps=observed*dt,
                left_censored=int(first==0),right_censored=int(end==len(raw))))
        episodes.extend(parts)
        complete=[r for r in parts if not (r['left_censored'] or r['right_censored'])]
        total=int(raw.sum())
        result.append(dict(label,valid=len(raw),hits=total,occupancy_pct=100*total/len(raw),
            episodes=len(parts),complete=len(complete),left_censored=parts[0]['left_censored'],
            right_censored=parts[-1]['right_censored'],max_span_ps=max(r['span_ps'] for r in parts),
            mean_observed_span_ps=float(np.mean([r['span_ps'] for r in parts])),
            mean_complete_span_ps=float(np.mean([r['span_ps'] for r in complete])) if complete else '',
            mean_complete_bins_ps=float(np.mean([r['occupied_bins_ps'] for r in complete])) if complete else '',
            single_sample=int(sum((r['hits']==1 for r in parts))),bridged=int(filled.sum())-total))
        curves.extend(dict(label,lag_ps=r['lag_frames']*dt,**r) for r in survival(raw,filled,limit))
    return result,episodes,curves


def analyze(events,clock,rows,dt,gap,limit):
    """Keep simultaneous triplets, unique donor/acceptor pairs and residue OR separate."""
    histories={}
    for index,d,h,a in events:
        site=rows[d-1]['chain']+':'+rows[d-1]['resid']
        for key in ((site,'DA',d,0,a),(site,'DHA',d,h,a),(site,'residue',0,0,0)):
            if key not in histories:
                histories[key]=np.zeros(len(clock),bool)
            histories[key][index]=True
    summar=[],[],[]
    for (site,level,d,h,a),raw in sorted(histories.items()):
        name=lambda i:rows[i-1]['atom'] if i else ''
        identity=dict(site=site,level=level,donor=name(d),hydrogen=name(h),acceptor=name(a),
            donor_row=d or '',H_row=h or '',acceptor_row=a or '',
            reference_row=rows[a-1]['reference_row'] if a else '')
        for collection,output in zip(summar,summarize(identity,raw,clock,dt,gap,limit)):
            collection.extend(output)
    return summar
