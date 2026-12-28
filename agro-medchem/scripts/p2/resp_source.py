"""Validate a complete P1.5.2 delivery against its job and both archived fits. No engine calls."""
from decimal import Decimal as D
import re, shutil
import numpy as np
import ligands
import jobs, mw
from mw import read, sha, scratch, require
from poses import csvrows
from inputs import safe_stem
from stereo_map import coordinates
from multiwfn_io import distribute

PHASES=('gas','water')
NET=D('0.00001')


def net(values,formal,label):
    require(all(x.is_finite() for x in values) and abs(sum(values)-formal)<=NET,
            'Non-finite or incorrect net charge in '+label)


def precheck(folder,job,report):
    require(folder and (folder/'delivery/manifest.json').is_file(),
            'WAITING_RESP2: supply the complete verified P1.5.2 analyze folder for this job')
    meta=read(folder/'analysis/analysis.json')
    manifest=read(folder/'delivery/manifest.json')
    origin='individual selected poses' if job.get('origin')=='confirmed_pose' else 'P0 templates'
    require(manifest['job_sha256']==meta['job_sha256']==report['job_sha256'] and
            meta['reference']==job['reference'] and meta['members']==[m['name'] for m in job['members']]
            and meta['charge_coordinates']==manifest['coordinates']==origin,
            'Different quantum job, coordinate origin, reference or members')
    require(meta['delivery']=='verified' and meta['delta']==.5 and set(meta['resp'])==set(PHASES)
            and read(folder/'analysis/inspection.json')['verified_for_delivery'] is True,
            'Need verified two-phase RESP2(0.5) delivery')
    return meta,manifest


def same_optimization(previous,current):
    # Rigid fitting uses platform-specific LAPACK. Only the starting RMS fit
    # residual may round differently. All row IDs, hashes and history stay exact.
    if not isinstance(previous,dict) or not isinstance(current,dict):
        return False
    a,b=previous.copy(),current.copy()
    v,w=a.pop('max_initial_delta_A',None),b.pop('max_initial_delta_A',None)
    return (a==b and all(type(x) in (float,int) and np.isfinite(x) and x>=0 for x in (v,w))
            and abs(v-w)<=1.e-12)


def inspect_sources(folder,job,mols,rows,report):
    inputs=folder/'inputs'
    stored=read(inputs/'preflight.json')
    require(all(stored[k]==report[k] for k in ('reference','job_sha256','atom_count','stages','sites'))
            and all(sha(inputs/(s+'.gjf'))==report['stages'][s]['sha256'] for s in jobs.ROUTES),
            'Changed job inputs or fitting sites')
    require(csvrows(inputs/'mapping.csv')==[{k:str(v) for k,v in r.items()} for r in rows],
            'P1.5.2 member or hydrogen map mismatch')
    root=folder/'imported'
    files={s:[] for s in jobs.ROUTES}
    for rec in read(root/'origin.json'):
        f=root/rec['copy']
        require(f.name==rec['copy'] and f.stem in files and f.suffix in jobs.LOG+jobs.WAVE
                and sha(f)==rec['sha256'],'Invalid imported file or digest')
        files[f.stem].append(f)
    current,sources=jobs.verify(job,mols[0],files,report)
    previous=read(folder/'analysis/inspection.json')
    require(current['verified_for_delivery'] and same_optimization(previous['optimization'],current['optimization'])
            and previous['reference']==current['reference'],'Missing optimization/frequency proof')
    for phase in jobs.ROUTES:
        check=previous['files'][phase]
        actual=current['files'][phase]
        require(len(check)==len(actual) and all(
            all(a[k]==b[k] for k in ('sha256','wave','z','charge','multiplicity','route')) and
            a['atom_check']['row_map']==b['atom_check']['row_map'] for a,b in zip(check,actual)),
            'Mismatch between imported evidence and inspection for '+phase)
    return sources


class Archive:
    """Give the P1.5.2 validation code archived artifacts, never an executable."""
    def __init__(self,root):
        self.root=root

    def run(self,source,out,menu,names,extra=(),inputs=None):
        src=self.root/out.name
        cmd=read(src/'command.json')
        require(cmd['sha256']==sha(source) and cmd['additional_inputs']==list(inputs or {})
                and (src/'menu.txt').read_text('utf8')==menu and cmd['argv'][-len(extra):]==list(extra),
                'Unexpected Multiwfn input, wavefunction or constraints')
        for key,val in (inputs or {}).items():
            require((src/key).read_text('utf8')==val,'Changed frozen charges or constraints')
        text=(src/'multiwfn.log').read_text('utf8',errors='replace')
        require(not re.search(r'(?im)^\s*(?:forrtl: severe|fatal error)',text),'Failed Multiwfn record')
        blocks=re.findall(r'(?ms)^\s*Center\s+Charge\s*\n(.*?)^\s*Sum of charges:',text)
        require(blocks,'Missing Multiwfn charge printout')
        printed=re.findall(r'(?m)^\s*(\d+)\(\s*([A-Za-z]+)\s*\)\s+(\S+)',blocks[-1])
        emitted=[r.split() for r in (src/'phase.chg').read_text('ascii').splitlines() if r.strip()]
        require(len(printed)==len(emitted) and all(int(i)==j and elem.lower()==r[0].lower()
                and D(q)==D(r[-1]) for j,((i,elem,q),r) in enumerate(zip(printed,emitted),1)),
                'Multiwfn printed charge, element or index differs from CHG')
        out.mkdir(parents=True)
        for key in names:
            shutil.copyfile(src/key,out/key)
        return text


def phase_fits(folder,job,mol,sources,meta,manifest):
    root=folder/'analysis'
    keys=['inspection.json','resp-gas/phase.chg','resp-water/phase.chg']
    require(meta['fit_sha256']=={k:sha(root/k) for k in keys},'Changed P1.5.2 fit or inspection')
    phases={}
    exact={}
    constraint={}
    with scratch('resp23_') as tmp:
        for phase in PHASES:
            src=root/('resp-'+phase)
            detail=read(src/'selected.json')
            protect=[g['parent'] for g in detail['CH2'] if g['independent']]
            q,info=mw.fit(Archive(src),sources[phase],mol,tmp/phase,job['charge'],protect=protect)
            require(info==detail==meta['resp'][phase] and info['protocol']==manifest['protocols'][phase]
                    and sha(src/'phase.chg')==info['metrics']['chg_sha256'],
                    'Selected phase, fitted values or protocol disagree for '+phase)
            for mode in (tmp/phase).iterdir():
                if mode.is_dir():
                    require(read(mode/'fit.json')==read(src/mode.name/'fit.json'),
                            'Changed fitting statistics')
            order=info['reference_to_file']
            native=[D(row.split()[4]) for row in (src/'phase.chg').read_text('ascii').splitlines() if row.strip()]
            require(sorted(order)==list(range(1,len(native)+1)),'Bad FCHK row bijection')
            vec=[native[i-1] for i in order]
            net(vec,job['charge'],phase)
            require(all(x==x.quantize(D('1e-10')) for x in vec),'Unexpected phase precision')
            phases[phase]=q
            exact[phase]=vec
            constraint[phase]=dict(protocol=info['protocol'],reference_to_file=order,
                selected_groups=info['selected_groups'],released_CH2=info['released_CH2'],
                phase_sha256=sha(src/'phase.chg'),wave_sha256=sha(sources[phase][0]))
    require(all(constraint['gas'][k]==constraint['water'][k]
                for k in ('protocol','selected_groups','released_CH2')),'Different two-phase constraints')
    ref={i:(x+y)/2 for i,(x,y) in enumerate(zip(exact['gas'],exact['water']),1)}
    net(list(ref.values()),job['charge'],'reference RESP2')
    return phases,exact,ref,constraint


def delivery(root,job,mols,rows,report):
    meta,manifest=precheck(root,job,report)
    sources=inspect_sources(root,job,mols,rows,report)
    phases,exact,ref,constraint=phase_fits(root,job,mols[0],sources,meta,manifest)
    published=root/'delivery'
    label=[safe_stem(m['name']) for m in job['members']]
    require(len(set(s.casefold() for s in label))==len(label),'Ambiguous delivery names')
    expected={name+'/'+f for name in label for f in ['pose.sdf','resp2.csv','pose-resp2.chg']}
    require(set(manifest['files'])==expected and all(sha(published/key)==v for key,v in manifest['files'].items()),
            'Delivery file, digest or manifest mismatch')
    payload={}
    trace=[]
    records=distribute(job,mols,phases['gas'],phases['water'])
    for idx,(m,mol,(target,_)) in enumerate(zip(job['members'],mols,records)):
        name=m['name']
        member=published/label[idx]
        orig=root/'analysis'/('member-'+str(idx)+'-resp2')
        require(sha(member/'pose.sdf')==m['sha256'] and sha(member/'resp2.csv')==sha(orig.with_suffix('.csv'))
                and sha(member/'pose-resp2.chg')==sha(orig.with_suffix('.chg')),'Changed template or publication')
        csv=csvrows(member/'resp2.csv')
        lines=[s.split() for s in (member/'pose-resp2.chg').read_text('utf8').splitlines()]
        require(len(csv)==len(lines)==len(target),'Wrong charge count')
        values={}
        for j,(r,t,v,pt) in enumerate(zip(csv,target,lines,coordinates(mol)),1):
            i=t['reference_row']
            require(r=={k:str(val) for k,val in t.items()} and int(r['member_row'])==j,
                    'Changed member, parent, ion, row or phase value at '+name+' '+str(j))
            require(D(r['gas_e'])==exact['gas'][i-1] and D(r['water_e'])==exact['water'][i-1]
                    and D(r['resp2_e'])==ref[i],'Wrong 0.5 phase mixture or double mapping')
            require(len(v)==5 and v[0]==t['element'] and D(v[4])==ref[i]
                    and np.allclose(np.array(v[1:4],float),pt,rtol=0,atol=5.1e-9),
                    'Wrong charge, element or pose in delivered CHG')
            record=dict(r,**{p+'_file_row':str(constraint[p]['reference_to_file'][i-1]) for p in PHASES})
            trace.append(record)
            values[j]=record
        net([D(r['resp2_e']) for r in csv],job['charge'],name)
        payload[name]=values
    require(trace==csvrows(root/'analysis/trace.csv'),'Trace differs from independently validated source rows')
    return payload,ref,dict(protocol=constraint['gas']['protocol'],phases=constraint,
        charge_coordinates=manifest['coordinates'],delta=.5,job_sha256=report['job_sha256'],
        delivery_sha256=sha(published/'manifest.json'),analysis_sha256=sha(root/'analysis/analysis.json'),
        inspection_sha256=sha(root/'analysis/inspection.json'),trace_sha256=sha(root/'analysis/trace.csv'))
