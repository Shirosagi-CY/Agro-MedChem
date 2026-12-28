"""Trace P2.9.2 Amber readback to the stereochemical draft and independent template evidence."""
from decimal import Decimal
import numpy as np
from gmx292 import P, CENTERS, require, close, key, csvrows


def members(file, n):
    return [v for v in csvrows(file) if v['molecule']==n]


def pyd(a, n, ref, ctx):
    rows = csvrows(a.handoff/n/'atom-crosswalk.csv')
    require(len(rows)==len(ref.atoms)
            and {key(tuple(edge)) for edge in ctx.edges}==ref.edges, 'Bond graph mismatch')
    ctx.tracker.validate(ctx.ref)
    require(ctx.identity['cip']=={'13':n[0]}, 'Wrong Pyd stereochemistry')
    draft = members(a.draft/'atom-map.csv',n)
    prod = csvrows(a.production/n/'ligand-readback.csv')
    require(len(draft)==len(prod)==42, 'Missing ligand provenance')
    for i,(v,u) in enumerate(zip(rows,ref.atoms)):
        require((v['atom'],v['gromacs_type'],v['chain'],v['residue'],int(v['resid']),int(v['itp_row']))==
                (u['name'],u['gromacs_type'],u['chain'],u['residue'],u['resnum'],u['itp_row'])
                and int(v['system_row'])==i+1==int(v['dump_index'])+1 and
                int(v['planned_com_res'])==u['residue_index'], 'GROMACS/trajectory identity differs')
        if i in ref.parents:
            require(int(v['parent_system'])==ref.parents[i]+1, 'Hydrogen parent changed')
        if i<P:
            continue
        x, y = draft[i-P], prod[i-P]
        require(all(x[k]==y[k]==v[k] for k in ('atom','element','itp_row','reference_row','reference_parent'))
                and x['pose_id']==y['pose_id']==ctx.status['pose_id'] and y['production_row']==v['itp_row']
                and y['system_row']==v['system_row'] and y['parent_system']==v['parent_system']
                and y['production_reference_row']==v['reference_row'] and 'PYD_'+x['gaff2_type']==u['gromacs_type']
                and not any(t['resp2_e'] for t in (x,y,v)) and u['charge']==0
                and v['ligand_charge_source']==y['source']=='ZERO_PLACEHOLDER', 'Draft/TPR/trajectory ligand mismatch')
    return rows


def template(a,n,ref):
    # Keep real charges strictly in their own nine-atom gas/water benchmark.
    rows = members(a.small/'charge-map.csv',n)
    charges = members(a.charges/'rows.csv',n)
    source = members(a.charges/'rows.csv','sample-02')
    lines = (a.small/n/'system.gro').read_text('utf8').splitlines()[2:-1]
    x = np.array([list(map(float,l[20:].split())) for l in lines])*10
    require(len(rows)==len(charges)==len(source)==len(x)==9 and ref.restraints==4, 'Invalid small template')
    expected = list(range(1,10))
    if n=='sample-01':
        expected[-2:] = [9,8]
    require([int(r['reference_row']) for r in rows]==expected, 'Template atom permutation changed')
    for i,(v,c,u) in enumerate(zip(rows,charges,ref.atoms)):
        r = source[expected[i]-1]
        require(c['reference']=='sample-02' and v['charge_source']=='RESP2(0.5)' and
                all(c[k]==v[k] for k in ('member_row','itp_row','reference_row','element','atom','parent_row',
                    'reference_parent','gas_e','water_e','gas_file_row','water_file_row','resp2_e'))
                and all(r[k]==c[k] for k in ('element','gas_e','water_e','gas_file_row','water_file_row','resp2_e'))
                and int(v['member_row'])==i+1==int(v['itp_row'])==int(lines[i][15:20])
                and v['atom']==u['name']==lines[i][10:15].strip() and c['gaff2_type']==u['gromacs_type']
                and v['parent_row']==(str(ref.parents[i]+1) if i in ref.parents else '')
                and v['reference_parent']==r['parent_row'], 'Template mapping or gas/water source changed')
        resp=(Decimal(c['gas_e'])+Decimal(c['water_e']))/2
        require(all(Decimal(t)==resp for t in (c['resp2_e'],c['itp_e'],c['expanded_e'],v['expanded_e'],
                str(u['charge']))), 'RESP2 gas/water average changed')
        close(float(resp),u['dump_charge'],'Template TPR',0,float(v['tol_e']))
        v.update(parent_system=v['parent_row'],system_row=i+1,site='L:1',pdb_serial='',origin='TEMPLATE')
    stereo = members(a.charges/'stereo.csv',n)
    require({r['member_center'] for r in stereo}=={'2','4'}, 'Template orientation evidence missing')
    for row in stereo:
        ids = [int(v)-1 for v in row['member_order'].split()]
        require([expected[i] for i in ids]==list(map(int,row['reference_order'].split())), 'Wrong chiral neighbors')
        u,v,w,z = x[ids]
        val = np.linalg.det([u-z,v-z,w-z])
        close(val,float(row['member_det_A3']),'Template local chirality',0,1e-6)
        require((val*float(row['reference_det_A3'])<0)==(n=='sample-01'), 'Template mirror mismatch')
    return rows


def impropers(q, offset):
    # Preserve signed order, including ParmEd's full C1 reversal in isolated LIG.
    result = {}
    for d in q.dihedrals:
        if not d.improper or d.atom1.idx<offset:
            continue
        ids = tuple(x.idx-offset+1 for x in (d.atom1,d.atom2,d.atom3,d.atom4))
        require(key(ids) not in result and d.ignore_end, 'Improper multiplicity or active 1-4')
        result[key(ids)] = (ids,d.type.per,d.type.phase,d.type.phi_k)
    return result


def centers(a,n,com,lig,leap):
    sites = members(a.draft/'sites.csv',n)
    keys = {key(tuple(map(int,v['selected_rows'].split('-')))) for v in sites if v['selected_rows']}
    require(set(com)==set(lig)==set(leap)==keys and len(keys)==11 and
            {v['center'] for v in sites if v['center'] in CENTERS}==set(CENTERS), 'Improper inventory mismatch')
    result=[]
    for v in sites:
        center = v['center']
        row = dict(member=n,center=center, local=int(v['member_row']),system=P+int(v['member_row']),
                   status=v['action'],itp=v['selected_rows'],com='',lig='',leap='',phase_deg='',
                   com_phase_deg='',lig_phase_deg='',leap_phase_deg='',
                   period='',k_kJ_mol='',k_kcal_mol='',full_reversal=False)
        if not v['selected_rows']:
            require(center=='N8' and v['action']=='DEFERRED', 'N8 must remain deferred in this draft')
        else:
            ids = tuple(map(int,v['selected_rows'].split('-')))
            require(v['action']==('PROVISIONAL_ESTIMATE' if center=='N7' else 'GAFF230_LIBRARY')
                    and ids[2]==row['local'] and center!='N8' and
                    set(ids[:2]+ids[3:])==set(map(int,v['neighbors'].split('-'))),'Wrong improper center')
            for label, table in (('com',com),('lig',lig),('leap',leap)):
                seq,period,phase,force = table[key(ids)]
                require(seq==ids or (seq==ids[::-1] and label!='com' and center=='C1'),
                        'Unapproved improper permutation')
                row[label] = '-'.join(map(str,seq))
                row[label+'_phase_deg'] = phase
                close(force*4.184,float(v['k_kJ_mol']),'Improper force')
                close(phase,float(v['phase_deg']),'Improper phase')
                close(period,int(v['period']),'Improper multiplicity')
            row.update(phase_deg=float(v['phase_deg']),period=period,k_kJ_mol=float(v['k_kJ_mol']),
                       k_kcal_mol=lig[key(ids)][3],full_reversal=row['lig']!=row['itp'])
        result.append(row)
    return result


def crosswalk(n, ref, rows, data):
    out=[]
    for i,(u,v) in enumerate(zip(ref.atoms,rows)):
        component = 'LIG' if ref.small or i>=P else 'REC'
        j = i-P if not ref.small and i>=P else i
        row = dict(member=n,site=v['site'],residue=u['residue'],atom=u['name'],element=v['element'],
                   pdb_serial=v['pdb_serial'],origin=v['origin'],system_row=i+1,dump_index=i,
                   itp_row=u['itp_row'],parent_system=v['parent_system'],reference_row=v['reference_row'],
                   reference_parent=v['reference_parent'],gmx_type=u['gromacs_type'],amber_type=u['alias'],
                   component=component,charge_source='RESP2(0.5)_TEMPLATE' if ref.small else
                   ('ZERO_PLACEHOLDER' if component=='LIG' else 'PROTEIN_FF'),
                   gas_e=v.get('gas_e',''),water_e=v.get('water_e',''),
                   resp2_e=v['resp2_e'],top_e=u['charge'],dump_e=u['dump_charge'])
        for model in ('PB','GB'):
            piece = data[model,component][j]
            whole = data[model,'COM'][i] if not ref.small else None
            require(whole is None or whole[2:]==piece[2:], 'COM/component atom or radius mismatch')
            row[model+'_radius_A'], row[model+'_screen'] = piece[3:]
            base = dict(com_atom=whole[0] if whole else '',com_res=whole[1] if whole else '',
                        component_atom=piece[0],component_res=piece[1],amber_e=piece[2],
                        abs_error_e=abs(piece[2]-u['charge']))
            require(model=='PB' or all(row[k]==val for k,val in base.items()), 'PB and GB MM identity mismatch')
            row.update(base)
        out.append(row)
    return out
