"""Compare actual LEaP improper assignments, with no reordering of the three outer atoms."""
import math
from collections import Counter
from itertools import combinations
import numpy as np
import topology as top
from comparison import join,lookup
from mw import require

N7='AROMATIC_N'
N8='N_ALKOXY_AMIDE'
STAGES=('library','aromatic','amide','both','full')


def role(p,types,i):
    """Match local connectivity and GAFF2 types, not names, molecule IDs or atom ordinals."""
    atom=p['mol'].GetAtomWithIdx(i-1)
    near=p['near'][i]
    if atom.GetAtomicNum()!=7 or len(near)!=3:
        return ''
    outer=sorted(lookup(types,near))
    if (types[i-1]=='na' and outer==['c3','cd','nd'] and atom.GetIsAromatic() and atom.IsInRingSize(5)):
        return N7
    if types[i-1]=='n' and outer==['c','c3','os'] and not atom.GetIsAromatic():
        carbon=next(j for j in near if types[j-1]=='c')
        oxygen=next(j for j in near if types[j-1]=='os')
        if ('o' in lookup(types,p['near'][carbon]) and 'c3' in lookup(types,p['near'][oxygen])):
            return N8
    return ''


def overrides(p,types,centers,supplement):
    """Never import repeated generic terms from the full supplemental frcmod into the draft."""
    text=supplement.read_text('ascii')
    rules={N7:[],N8:[]}
    allowed={N7:set(),N8:set()}
    keys=Counter(c['parmchk2_key'] for c in centers)
    for c in centers:
        i=c['center_row']
        what=role(p,types,i)
        if not what or c['parmchk2_kind'] not in ('ANALOGY','DEFAULT'):
            continue
        key=c['parmchk2_key']
        require(keys[key]==1,'Non-local override would affect multiple sites: '+key)
        require(c['k_kJ_mol']==4.6024 and c['phase_deg']==180 and c['period']==2,
                'Unexpected nitrogen candidate. Inspect the actual parmchk2 result')
        matched=[s for s in text.split('IMPROPER\n',1)[1].split('\nNONBON',1)[0].splitlines()
                 if s[:11].replace(' ','')==key]
        require(len(matched)==1,'Need exactly one supplemental record for '+key)
        rules[what].append(matched[0])
        allowed[what].add(i)
    def frc(rows):
        if not rows:
            return ''
        return ('Review only - targeted GAFF2 nitrogen term\nMASS\n\nBOND\n\nANGLE\n\nDIHE\n\nIMPROPER\n'+
                '\n'.join(rows)+'\n\nNONBON\n\n')
    return (dict(library='',aromatic=frc(rules[N7]),amide=frc(rules[N8]),
                 both=frc(rules[N7]+rules[N8]),full=text),
            dict(library=set(),aromatic=allowed[N7],amide=allowed[N8],both=allowed[N7]|allowed[N8]))


def height_angles(xyz,i,neighbors):
    pts=xyz[np.array(neighbors)-1]
    n=np.cross(pts[1]-pts[0],pts[2]-pts[0])
    require(np.linalg.norm(n)>1.e-6,'Collinear neighbors')
    h=float(np.dot(n/np.linalg.norm(n),xyz[i-1]-pts[0]))
    vec=pts-xyz[i-1]
    unit=vec/np.linalg.norm(vec,axis=1)[:,None]
    total=sum(math.degrees(math.acos(float(np.clip(np.dot(a,b),-1,1)))) for a,b in combinations(unit,2))
    return h,total


def angle_energy(xyz,entry):
    a,b,c,d=xyz[np.array(entry['ids'])-1]
    axis=c-b
    axis=axis/np.linalg.norm(axis)
    x=a-b-np.dot(a-b,axis)*axis
    y=d-c-np.dot(d-c,axis)*axis
    require(np.linalg.norm(x)*np.linalg.norm(y)>1e-8,'Undefined improper torsion')
    phi=math.atan2(np.dot(np.cross(axis,x),y),np.dot(x,y))
    delta,k,n=entry['values']
    return math.degrees(phi),k*(1+math.cos(n*phi-math.radians(delta)))


def audit(p,types,centers,natives,expected,chosen):
    byid={r['center_row']:r for r in centers}
    base=natives['library']
    full=natives['full']
    for stage,target in expected.items():
        actual=natives[stage]
        require(not set(base).intersection(target) and set(actual)==set(base)|target and
                all(actual[c]==base[c] for c in base) and all(actual[c]==full.get(c) for c in target),
                'A selective patch changed unrelated interactions: '+stage)
    require(set(base)<=set(full)<=set(byid),'Unmapped or lost improper')
    rows=[]
    ref={r['member_row']:r['reference_row'] for r in p['rows']}
    for i,item in sorted(byid.items()):
        ty=role(p,types,i)
        require(i in full,'Missing full LEaP assignment at '+str(i))
        param=full[i]['values']
        require(top.close(param,[item['phase_deg'],item['k_kJ_mol'],item['period']]),
                'parmchk2 and LEaP parameters differ at '+str(i))
        if i in base:
            require(top.close(base[i]['values'],param) and item['parmchk2_kind'] in ('LIBRARY','GENERAL'),
                    'Unexpected library override '+str(i))
        if ty:
            require(i not in base and i in expected['both'],'Changed nitrogen library coverage')
        h,angles=height_angles(p['xyz'],i,p['near'][i])
        phi,energy=angle_energy(p['xyz'],full[i])
        selected=natives[chosen].get(i)
        selected_phi,selected_e=angle_energy(p['xyz'],selected) if selected else ('','')
        sob_rows=item['sobtop_rows']
        sob_e=''
        if sob_rows:
            sob_e=angle_energy(p['xyz'],dict(ids=tuple(map(int,sob_rows.split('-'))),
                    values=list(map(float,item['sobtop_phase_k_n'].split()))))[1]
        action=('GAFF230_LIBRARY' if i in base else 'PROVISIONAL_ESTIMATE' if selected else 'DEFERRED')
        out=dict(molecule=p['molecule'],center=item['center'],member_row=i,reference_row=ref[i],
                 environment=ty,neighbors=join(p['near'][i]),reference_neighbors=join(ref[k] for k in p['near'][i]),
                 parmchk2_kind=item['parmchk2_kind'],source=item['source_rule'],penalty=item['penalty_score'],
                 source_sensitive=item['source_sensitive'],sobtop_rows=item['sobtop_rows'],
                 sobtop_origin=item['sobtop_origin'],sobtop_phase_k_n=item['sobtop_phase_k_n'],
                 action=action,chosen=chosen,selected_rows=join(selected['ids']) if selected else '',
                 selected_ref_rows=join(ref[j] for j in selected['ids']) if selected else '',
                 height_abs_A=abs(h),height_member_signed_A=h,angle_sum_deg=angles,
                 selected_dihedral_deg=selected_phi,selected_term_kJ_mol=selected_e,
                 sobtop_term_kJ_mol=sob_e,full_dihedral_deg=phi,
                 full_term_kJ_mol=energy,phase_deg=param[0],k_kJ_mol=round(param[1],8),period=param[2],
                 full_changes_library_order=i in base and full[i]['ids']!=base[i]['ids'])
        for stage,data in natives.items():
            term=data.get(i)
            out[stage+'_prmtop']=join(term['raw']) if term else ''
            out[stage+'_itp']=join(term['ids']) if term else ''
        rows.append(out)
    return rows


def gromacs_terms(native,entries,library):
    result={sec:list(v) for sec,v in entries.items() if sec!='impropers'}
    result['impropers']=[]
    for center,item in sorted(native.items()):
        phase,k,n=item['values']
        source='GAFF230_LIBRARY' if center in library else 'PROVISIONAL_N_IMPROPER'
        result['impropers'].append((item['ids'],('4',format(phase,'.8g'),format(k,'.9g'),str(n)),source))
    return result
