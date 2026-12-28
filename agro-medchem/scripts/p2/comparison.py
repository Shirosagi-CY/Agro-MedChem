"""Expand type-level frcmod results to member rows, preserving improper centers and order."""
from collections import Counter,defaultdict
from itertools import permutations
from mw import require
import topology as top
import frcmod as frc


def join(ids):
    return '-'.join(map(str,ids))


def lookup(types,ids):
    return tuple(types[i-1] for i in ids)


def values_string(values):
    return ' | '.join(' '.join(format(x,'.10g') for x in row) for row in values)


def classify_improper(terms,kind,origin,lib,key):
    """Check a declared direct/general match against the GAFF table independently."""
    if kind in ('LIBRARY','GENERAL','ANALOGY'):
        hits=[]
        for (sec,rule),data in lib.items():
            if sec!='IMPROPER':
                continue
            if origin and frc.pattern(sec,tuple(rule.split('-')))!=frc.pattern(sec,tuple(origin.split('-'))):
                continue
            if kind=='LIBRARY' and 'X' in rule:
                continue
            if kind!='ANALOGY' and not top.compatible(rule,key,True):
                continue
            for i,raw in data:
                if top.close(list(terms[0].native),list(raw)):
                    hits.append((rule,i))
        require(len(hits)==1,'Unverified improper source for '+join(key))
        return hits[0]
    return origin,''


def compare(p,types,at,entries,lib,flags,full,extra):
    rows=[]
    centers=[]
    alternatives=[]
    used=defaultdict(set)
    fingerprint=Counter()
    names=p['names']
    ref={r['member_row']:r['reference_row'] for r in p['rows']}

    def get(sec,ids,sob,source,rule):
        ty=lookup(types,ids[:1] if sec in ('MASS','LJ') else ids)
        key=frc.pattern(sec,ty)
        terms=full[sec].get(key,[])
        supplement=key in extra[sec]
        kind,origin,score=frc.origin(terms,supplement)
        if terms:
            used[sec].add(key)
        amber=[t.gmx(sec) for t in terms]
        equal=bool(sob and amber and frc.same_values(sob,amber))
        if not amber:
            status='NO_PARMCHK2'
        elif not sob:
            status='SOBTOP_MISSING'
        elif not equal:
            status='DIFFERENT'
        elif source not in ('GAFF2','GAFF2_WILDCARD','SOBTOP_MASS') or kind not in ('LIBRARY','GENERAL'):
            status='ESTIMATE_REVIEW'
        else:
            status='MATCH'
        if sec=='BOND' and status=='DIFFERENT' and kind=='LIBRARY':
            # The program prints r0 with three places (Angstrom), the table uses four.
            for _,native in lib.get((sec,rule),[]):
                if (frc.same_values(sob,[top.convert(sec,native)]) and
                    native[0]==terms[0].native[0] and abs(native[1]-terms[0].native[1])<=.000500001):
                    status='MATCH_PRINT_ROUNDING'
        if sec=='MASS' and status=='DIFFERENT' and kind=='LIBRARY' and abs(amber[0][0]-sob[0][0])<=.00501:
            status='MASS_DELTA_LE_0.00501_U'
        refs=tuple(ref[i] for i in ids)
        detail=dict(molecule=p['molecule'],section=sec,member_rows=join(ids),atoms=join(lookup(names,ids)),
                    reference_rows=join(refs),types=join(ty),
                    row_role=('NEIGHBOR_LOOKUP_ONLY' if not sob else
                              'TYPE_MEMBERS' if sec in ('MASS','LJ') else 'ITP_INTERACTION'),
                    sobtop_origin=source,sobtop_rule=rule,
                    sobtop_gmx=values_string(sob),parmchk2_key=terms[0].key if terms else '',
                    parmchk2_kind=kind,source_rule=origin,penalty_score=score,in_supplement=supplement,
                    all_frcmod_lines=','.join(str(t.line) for t in terms),
                    amber_native=values_string([t.native for t in terms]),amber_gmx=values_string(amber),
                    values_match=equal,status=status,notes=' | '.join(t.note for t in terms if t.note))
        if sec=='DIHEDRAL' and rule:
            groups=frc.special_series(lib,rule,sob,amber)
            if groups:
                alternatives.extend(dict(molecule=p['molecule'],atoms=detail['atoms'],**g) for g in groups)
                detail['status']='FOURIER_SERIES_REVIEW' if equal else 'FOURIER_SERIES_DIFFER'
        if sec=='IMPROPER':
            detail['source_rule'],line=classify_improper(terms,kind,origin,lib,ty)
            if source in ('NO_IMPROPER','SOBTOP_FALLBACK','ESTIMATE') or kind in ('ANALOGY','DEFAULT','ATTENTION'):
                require(detail['status']!='MATCH','Unsafe improper classification')
            # parmchk2 sorts the three outer types when preparing the lookup key.
            # Enumerate ambiguities; none of these are an instruction to reorder an ITP.
            candidates=[]
            if terms:
                for a,b,d in permutations((ids[0],ids[1],ids[3])):
                    option=(a,b,ids[2],d)
                    if join(lookup(types,option))==terms[0].key:
                        candidates.append(join(option))
                require(candidates,'Improper key lacks a valid atom mapping')
            center=ids[2]
            if not sob:
                action='REVIEW_OMISSION_NO_INSERT'
            elif status=='MATCH':
                action='KEEP_ORIGINAL_ORDER'
            else:
                action='REVIEW_EXISTING_NO_REPLACE'
            centers.append(dict(molecule=p['molecule'],center=names[center-1],center_row=center,
                reference_center=ref[center],neighbors=join(p['near'][center]),
                sobtop_rows=join(ids) if sob else '',sobtop_origin=source,sobtop_rule=rule,
                sobtop_phase_k_n=values_string(sob),parmchk2_key=detail['parmchk2_key'],
                possible_key_orders=' | '.join(candidates),parmchk2_kind=kind,
                source_rule=detail['source_rule'],gaff2_dat_line=line,penalty_score=score,
                pk_kcal_mol=terms[0].native[0] if terms else '',phase_deg=amber[0][0] if terms else '',
                k_kJ_mol=round(amber[0][1],8) if terms else '',period=amber[0][2] if terms else '',
                status=detail['status'],action=action,notes=detail['notes']))
        rows.append(detail)
        ident=(refs[2],) if sec=='IMPROPER' else top.canon(refs)
        if sec in ('MASS','LJ'):
            ident=tuple(sorted(refs))
        fingerprint[(sec,ident,key,source,kind,detail['source_rule'],score,detail['status'],
                     tuple(sorted(t.native for t in terms)))]+=1

    for rec,_ in at:
        ids=tuple(i for i,t in enumerate(types,1) if t==rec[0])
        get('MASS',ids,[[float(rec[2])]],'SOBTOP_MASS','')
        get('LJ',ids,[list(map(float,rec[5:]))],'GAFF2',rec[0])
    for section,sec in top.SECTION.items():
        groups=defaultdict(list)
        for ids,params,note in entries[section]:
            groups[ids if sec=='IMPROPER' else top.canon(ids)].append((ids,params,note))
        for records in groups.values():
            ids=records[0][0]
            values=[list(map(float,v[1:])) for _,v,_ in records]
            rules=set(n.split('prebuilt ')[-1].strip() if 'prebuilt ' in n else '' for _,_,n in records)
            require(len(rules)==1,'Mixed source rules for '+join(ids))
            rule=rules.pop()
            if rule:
                kind='GAFF2_WILDCARD' if 'X' in rule else 'GAFF2'
            elif sec=='IMPROPER' and 'ca-ha' in records[0][2]:
                kind,rule='SOBTOP_FALLBACK','X-X-ca-ha'
            else:
                kind='ESTIMATE'
            get(sec,ids,values,kind,rule)
    present={r['center_row'] for r in centers}
    for i,near in p['near'].items():
        if len(near)!=3 or i in present:
            continue
        if flags[types[i-1]] or p['mol'].GetAtomWithIdx(i-1).GetHybridization().name=='SP2':
            # Synthetic lookup order only. It is not a proposed GROMACS torsion.
            get('IMPROPER',(near[0],near[1],i,near[2]),[],'NO_IMPROPER','')
    for sec,data in full.items():
        require(set(data)==used[sec],'Unmapped frcmod keys in '+sec+': '+str(set(data)-used[sec]))
    centers.sort(key=lambda r:r['center_row'])
    return rows,centers,alternatives,fingerprint
