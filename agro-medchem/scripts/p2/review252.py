"""Bind mode B model decisions and two-phase values to the verified P2.5.1 inputs."""
from decimal import Decimal as D
import json
import em,resp_source,rebuild244
from mw import require,read,sha
from poses import csvrows

TOPICS=('force_field','N7','N8','simplified_model','protonation','geometry','charge_mapping')
DANGER=('WAITING_RESP2','REVIEW_PARAMETERS','REVIEW_STRUCTURE')


def strict_json(path):
    def unique(items):
        obj=dict(items)
        require(len(items)==len(obj),'Duplicate key in decision file')
        return obj
    return json.loads(path.read_text('utf-8-sig'),object_pairs_hook=unique)


def ledger(a,doc,poses):
    """Recompute q from decimal source values; never permute member-order charges again."""
    real=doc['with_resp2']
    proof=doc['charge_proof']
    require(real==bool(a.analysis) and doc['charge_status']==('VERIFIED_RESP2' if real else 'WAITING_RESP2'),
            'Mismatched electronic and structural inputs')
    require(set(doc['blockers'])==set(DANGER[1:] if real else DANGER) and not doc['simulation_ready']
            and not doc['mdrun'] and not doc['steps_executed'] and doc['static_only'],'Wrong upstream status')
    if real:
        path=a.charged or a.audit/'charges'
        charge=read(path/'manifest.json')
        rebuild244.check_source(charge,read(a.wet/'manifest.json'))
        require(proof and proof['archive_sha256']==sha(path/'manifest.json') and
            proof['job_sha256']==doc['inputs']['job_sha256'] and proof['source']==charge['source']
            and proof['source']['delivery_sha256']==sha(a.analysis/'delivery/manifest.json')
            and proof['supplied_apply']==bool(a.charged),'Wrong charge provenance')
        source=csvrows(path/'rows.csv')
    else:
        require(proof is None and not a.charged,'Unexpected charge proof')
        source=[]
    staged=csvrows(a.stages/'ligand-map.csv')
    reference=doc['inputs']['reference']
    ref=[r for r in source if r['molecule']==reference]
    require(reference in poses and set(poses)==set(doc['members']),'Wrong member list')
    records={}
    for name,p in poses.items():
        rows=csvrows(a.repaired/name/'ligand-map.csv')
        prior=[r for r in staged if r['molecule']==name]
        accepted=[r for r in source if r['molecule']==name]
        require(len(rows)==len(prior)==len(p['rows']) and len(accepted)==len(ref)==(len(rows) if real else 0),
                'Incomplete charge table')
        q=mixture(accepted,ref,p['charge']) if real else None
        for stage in ('EM1','EM2','EM3'):
            decoded=doc['members'][name]['stages'][stage]['markers']['decoded_reference_rows']
            em.check.mapped(rows,p,q,decoded)
        for i,(r,t) in enumerate(zip(rows,prior)):
            require(all(t[k]==r[k] for k in ('atom','element','member_row','reference_row','reference_parent',
                'parent_row','parent_system','itp_row','dump_index','system_row','resp2_e','gas_file_row',
                'water_file_row','charge_status')) and all(t[k+'_reference_row']==r['reference_row']
                for k in ('EM1','EM2','EM3')) and r['pose_id']==p['pose_id'],'P2.5.1 map / pose mismatch')
            if real:
                require(all(accepted[i][k]==r[k] for k in rebuild244.IDENTITY+
                    ('gas_file_row','water_file_row','gas_e','water_e','resp2_e','itp_e')),
                    'P2.3 and rebuilt system rows differ')
        records[name]=(rows,q)
    return records


def mixture(rows,ref,formal):
    n=len(rows)
    require(n==len(ref)>0 and sorted(int(r['reference_row']) for r in rows)==list(range(1,n+1)),
            'Invalid reference permutation')
    for k in ('gas_file_row','water_file_row'):
        require(sorted(int(r[k]) for r in ref)==list(range(1,n+1)),'Bad phase row order')
    out=[]
    for j,r in enumerate(rows,1):
        i=int(r['reference_row'])
        base=ref[i-1]
        require(int(r['itp_row'])==int(r['member_row'])==j and int(base['member_row'])==int(base['reference_row'])==i
            and all(r[k]==base[k] for k in ('element','reference_parent','gas_file_row','water_file_row',
            'gas_e','water_e','resp2_e')),'Phase, hydrogen or reference identity mismatch')
        if r['element']=='H':
            parent=int(r['parent_row'])
            require(1<=parent<=n and rows[parent-1]['element']!='H' and
                rows[parent-1]['reference_row']==r['reference_parent'],'Incorrect hydrogen parent')
        q=(D(r['gas_e'])+D(r['water_e']))/2
        require(q.is_finite() and q==D(r['resp2_e'])==D(r['itp_e'])==D(r['expanded_e']),
                'Inconsistent RESP2(0.5) blend or second permutation')
        out.append(q)
    for phase in ('gas_e','water_e'):
        resp_source.net([D(r[phase]) for r in rows],formal,phase)
    resp_source.net(out,formal,'P2.5.2 mixture')
    require(any(out),'Refuse all-zero placeholder')
    return out


def evidence(a,doc):
    repaired=read(a.repaired/'manifest.json')
    members={}
    sites=csvrows(a.draft/'sites.csv')
    receptor=a.repaired/'receptor'
    residues=csvrows(receptor/'residues.csv')
    policy=doc['inputs']['nitrogen']
    require(repaired['geometry_thresholds']=='PASS' and repaired['charge_proof']==doc['charge_proof']
            and doc['repaired_sha256']==sha(a.repaired/'manifest.json'),'Stale repair evidence')
    for name,member in doc['members'].items():
        m=repaired['members'][name]
        s=m['summary']
        require(m['geometry_thresholds']=='PASS' and not m['water']['flagged_waters'] and
                not any(s[k] for k in ('bond_flags_after','close_after','periodic_after')) and
                not m['bonded']['angle_flags'] and s['ligand_gro_equal'] and
                all(v['summary']['status']=='STATIC_PASS' and not v['summary']['compiled_steps']
                    for v in member['stages'].values()),'Unresolved geometry flags or incomplete stages')
        terms=em.rec.section((a.repaired/name/'ligand.itp').read_text('utf8'),'dihedrals')
        torsions={tuple(t[:4]):t[5:] for t in terms if t[4]=='4'}
        review=[]
        for r in sites:
            if r['molecule']!=name or r['center'] not in ('C1','C2','C6','N7','N8'):
                continue
            ids=tuple(r['selected_rows'].split('-')) if r['selected_rows'] else ()
            require(r['chosen']==policy,'Different improper selection')
            matches=[key for key in torsions if key[2]==r['member_row']]
            require(matches==([ids] if ids else []),'Actual improper differs at '+name+' '+r['center'])
            if ids:
                require(list(map(D,torsions[ids]))==[D(r[k]) for k in ('phase_deg','k_kJ_mol','period')],
                        'Improper parameters differ')
            review.append({k:r[k] for k in ('center','action','selected_rows','full_rows','phase_deg',
                'k_kJ_mol','period','height_abs_A','selected_term_kJ_mol','full_term_kJ_mol',
                'source_sensitive','parmchk2_kind','penalty') if k in r})
        require({r['center'] for r in review}=={'C1','C2','C6','N7','N8'},'Require the five Pyd review sites')
        members[name]=dict(pose_id=s['pose_id'],cip=s['cip'],ligand_range=[s['first'],s['last']],
            impropers=review,geometry=m['bonded'],water=m['water'],periodic=m['periodic'],
            clearance_limits=m['extra_clearance_limits'],contacts_after=s['close_after'],
            HH_under_1_8=s['HH_under_1_8_after'],ligand_sha256=member['source_ligand_sha256'],
            coordinates_sha256=member['source_gro_sha256'])
    return dict(mode='3ABV B/C/D',job_sha256=doc['inputs']['job_sha256'],stages_sha256=sha(a.stages/'manifest.json'),
        repaired_sha256=doc['repaired_sha256'],audit_sha256=repaired['audit_sha256'],
        draft_sha256=doc['inputs']['draft_sha256'],protein_library_sha256=sha(receptor/'forcefield.json'),
        config=doc['config'],salt=repaired['salt'],protocol=doc['protocol'],ligand_ff='GAFF 2.2.30',
        nitrogen_policy=policy,charge_status=doc['charge_status'],charge_proof=doc['charge_proof'],
        members=members,chains=csvrows(receptor/'chains.csv'),histidines=csvrows(receptor/'histidines.csv'),
        cysteines=csvrows(receptor/'cysteines.csv'),flagged_sites=[r for r in residues if r['notes']],
        contacts=csvrows(receptor/'short-HH.csv'))


def request(evidence):
    import hashlib
    content=json.dumps(evidence,sort_keys=True,ensure_ascii=False,separators=(',',':'),allow_nan=False)
    return dict(schema='agro-3abv-review-1',evidence_sha256=hashlib.sha256(content.encode('utf8')).hexdigest(),
        stages_sha256=evidence['stages_sha256'],charge_status=evidence['charge_status'],
        decisions={k:dict(decision='pending',reviewer='',reason='') for k in TOPICS})


def authorize(form,wanted):
    require(wanted['charge_status']=='VERIFIED_RESP2','WAITING_RESP2: rebuild with the matching Pyd delivery first')
    require(isinstance(form,dict) and set(form)==set(wanted) and all(form[k]==v for k,v in wanted.items()
        if k!='decisions'),'Review belongs to different inputs, settings or charge delivery')
    require(isinstance(form['decisions'],dict) and set(form['decisions'])==set(TOPICS),'Missing review topics')
    for name,item in form['decisions'].items():
        require(isinstance(item,dict) and set(item)=={'decision','reviewer','reason'} and
           item['decision']=='approved' and all(isinstance(item[k],str) and item[k].strip()
           for k in ('reviewer','reason')),'Unresolved review: '+name)
