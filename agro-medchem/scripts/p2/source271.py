"""Validate both P2.6.4 routes and reconstruct only their disposable endpoint fixtures."""
from types import SimpleNamespace
import gzip
import audit264 as audit, simple264 as short, end264 as end, watch263 as watch, relay263 as relay
import protocol261 as pt, protocol271 as prod, checkpoint262 as cp, static243 as ev
import handoff262 as hand, minimize, equilibrate as eq
from poses import csvrows
from mw import read,require,sha,scratch,save


def sealed(root):
    require(root.is_dir() and not root.is_symlink() and not any(p.is_symlink() for p in root.rglob('*')),
            'Expected a complete local archive without links')
    return minimize.verify_files(root)


def check_gate(g,n,phases,source,timing):
    require(g['schema']=='agro-264-handoff-preview-1' and g['mode']=='SYNTHETIC'
        and g['member']==n and g['phase']==phases[-1] and list(g['stage_states'])==list(phases)
        and g['source']['batch']==source and 'SYNTHETIC_INPUT' in g['blockers']
        and all(g[k] is False for k in ('queued','production_ready','may_prepare_production','permit_execution'))
        and g['steps_executed']==0 and g['real_checkpoint'] is None and g['real_coordinates'] is None,
        'Invalid route, member, provenance or production permission')
    status=next((s for s in g['stage_states'].values() if s!='PASS'),'PASS')
    e=g['endpoint']
    if status!='PASS':
        require(status in ('EXTEND','FAILED','REVIEW','INTERRUPTED','PENDING','BLOCKED') and e is None,
                'Unaccepted phase has a terminal pair')
        return status
    require(e and e['synthetic'] is True and e['restartable'] is False and e['check']=='TEST_PAIR_VERIFIED'
        and e['phase']==phases[-1] and e['member']==n and e['step']==timing['initial_step']
        and e['time_ps']==timing['initial_time_ps'] and e['coordinate_source']=='RECONSTRUCTED_SYNTHETIC_GEOMETRY'
        and e['velocity_source']=='ZERO_STEP_READBACK_X_1.003','Unpaired, stale or cross-member endpoint')
    return status


def sources(a,options=None):
    archive=sealed(a.audit)
    data=read(a.audit/'audit.json')
    batch=sealed(a.batch)
    q=batch['queue']
    src=sha(a.batch/'manifest.json')
    simple=batch['schema']==short.SCHEMA
    phases=short.PHASES if simple else pt.PHASES
    route='simple' if simple else 'standard'
    require(archive['schema']==data['schema']==audit.SCHEMA and archive['mode']==data['mode']==batch['mode']=='SYNTHETIC'
        and archive['source']==data['source']==src and archive['route']==data['route']==route
        and archive['policy']==data['outlier_policy'] and tuple(data['members'])==hand.NAMES
        and tuple(data['phases'])==tuple(q['stages'])==phases and data['source_case']==q['case']
        and data['protocol']==q['protocol'] and data['seeds']==q['seeds']
        and all(data[k]==archive[k]==batch[k]==v for k,v in watch.FLAGS.items()),
        'Wrong audit or batch, protocol or non-synthetic data')
    if simple:
        require(not (a.states or a.templates or a.paused) and q['protocol']==short.protocol(),
                'Simple 100 + 100 ps route needs only P2.5.2 lineage, batch and audit')
    else:
        require(a.states and a.templates and batch['schema']==audit.balance.SCHEMA and
            bool(a.paused)==bool(batch['resumed_from']),'Match the four-stage inputs and recovery lineage')
        if a.paused:
            require(sha(a.paused/'manifest.json')==batch['resumed_from'],'Wrong paused archive')
        pt.validate(q['protocol'])
    ids=short.manifest_ids(a) if simple else relay.attest(a)
    require(q['inputs']==ids,'Input manifest mismatch')
    hand.validate_seeds(q['seeds'])
    cfg=q['protocol']
    options=prod.options(a,cfg['common']['dt_ps']) if options is None else options
    timing=prod.schedule(cfg,phases[-1],options)
    members={}
    for name,m in data['members'].items():
        directory=a.audit/name
        g=read(directory/'handoff.json')
        require(g==m['handoff'] and g['source']['preparation']==ids['prepared']
            and g['source']['seeds']==q['seeds'][name] and g['source']['atom_map']==sha(directory/'atoms.csv')
            and g['source']['index']==sha(directory/'index.ndx')
            and g['source']['system_map']==sha(directory/'system-map.csv.gz')
            and g['source']['charge_map']==sha(a.prepared/'charge-map.csv'),
            'Wrong atom, seed or upstream binding')
        status=check_gate(g,name,phases,src,timing)
        require(all(k in phases and g['stage_states'][k]==v['status'] for k,v in m['stages'].items())
            and all((p in m['stages'])==(g['stage_states'][p] not in ('PENDING','BLOCKED')) for p in phases)
            and all((directory/f).exists()==(status=='PASS') for f in ('test-end.g96.gz','test-cpt-dump.txt.gz')),
            'Missing endpoint or inconsistent stage statuses')
        reasons=[v for s in m['stages'].values() for v in s['decision']['reasons']]
        if status=='PASS':
            require(not reasons and not m['stages'][phases[-1]]['position_restraints'] and
                m['stages'][phases[-1]]['last_step']==timing['initial_step'],'Terminal phase failed')
        members[name]=dict(upstream=status,eligible_for_preview=status=='PASS',reasons=reasons,
            handoff_sha256=sha(directory/'handoff.json'),blockers=g['blockers'])
    return dict(route=route,mode='SYNTHETIC',terminal=phases[-1],inputs=ids,batch=src,
        audit=sha(a.audit/'manifest.json'),fixture_seed=q['fixture_seed'],case=q['case'],members=members,
        schedule=timing,options=options,protocol=cfg,seeds=q['seeds'],policy=archive['policy'],
        compiled_steps=0,permit_execution=False,formal_tpr=False,**watch.FLAGS)


def replay(a,plan):
    args=SimpleNamespace(**vars(a),outliers=plan['policy'],full_replay=True)
    return audit.generate(args,a.audit,True)


def mapping(c,folder):
    rows=csvrows(folder/'atoms.csv')
    end.atom_check(c,rows)
    refs=[int(r['reference_row']) for r in rows]
    require(sorted(refs)==list(range(1,43)) and len(c.heavy)==26 and len(c.hrows)==3812
        and all(r['charge_source']=='ZERO_PLACEHOLDER' and r['mode']=='preview' and not r['resp2_e']
                for r in c.rows),'Expected zero-charge preview and complete atom ledger')
    for i,(r,ref) in enumerate(zip(rows,refs)):
        j=int(c.ids[i])
        require(j==int(r['dump_index'])==int(r['system_row'])-1 and
            int(r['member_row'])==int(r['itp_row'])==i+1 and not r['resp2_e'] and
            all(int(v)==ref for k,v in r.items() if k.endswith('_reference_row')),'Row or charge mismatch')
        if r['element']=='H':
            parent=int(r['parent_row'])-1
            require(0<=parent<len(rows) and rows[parent]['element']!='H'
                and int(r['parent_system'])-1==c.ids[parent] and c.adj[j]=={int(c.ids[parent])}
                and int(r['reference_parent'])==refs[parent],'Hydrogen reference parent mismatch')
    return rows


def binary(state,e):
    data=cp.synthetic(*state,e['step'],e['time_ps'],e['member'],e['phase']+'-END264')
    require(end.fingerprint(data)==e['temporary_cpt_sha256'],'Rebuilt checkpoint digest mismatch')
    return data


def endpoint(a,c,plan,folder,tools,verify):
    n=c.name
    base=a.audit/n
    gate=read(base/'handoff.json')
    e=gate['endpoint']
    phase=plan['terminal']
    cfg=plan['protocol']
    src=(a.batch if plan['route']=='simple' else a.states)/n/phase
    last=a.batch/n/phase
    require(sha(src/'dump.txt.gz')==e['source_zero_step_tpr_dump']
        and sha(base/'test-cpt-dump.txt.gz')==e['archived_cpt_dump']
        and e['atom_count']==len(c.ref),'Wrong terminal source')
    energy=audit.rows(last/'energy.csv')[-1]
    frame=audit.rows(last/'frames.csv')[-1]
    # Recreate the exact pre-serialization float arrays, never re-encode rounded text from dump.
    state=end.reconstruct(c,cfg,phase,energy,frame,src)
    data=binary(state,e)
    text=gzip.decompress((base/'test-end.g96.gz').read_bytes())
    require(end.fingerprint(text)==e['test_g96_sha256'],'Labeled endpoint digest mismatch')
    label=text.decode('ascii')
    path=folder/'checkpoint-dump.txt.gz'
    if not verify:
        with scratch('cpt271_') as wd:
            f=wd/'prior.cpt'
            f.write_bytes(data)
            cp.inspect_binary(f)
            raw,log=cp.dump(tools,wd,'-cp',f)
            save(folder/'checkpoint.log',log)
            ev.archive(path,raw)
    else:
        raw=ev.archive(path)
    got=end.check_pair(c,cfg,phase,raw,state,label)
    require(all(e[k]==v for k,v in got.items()),'Fresh CPT readback differs from archived terminal evidence')
    eq.copy(base/'test-end.g96.gz',folder/'start.g96.gz',verify)
    hand.check_box(SimpleNamespace(box=c.box/10),state[2],phase)
    return state,data,label,e
