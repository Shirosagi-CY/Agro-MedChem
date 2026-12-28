"""Read the pinned Amber parameter table and parmchk2 frcmod files. No topology writes."""
from collections import defaultdict
from typing import NamedTuple
import hashlib
import math
import re
from mw import require
import gaff
import topology as top

# Fixed columns/line ranges apply only after checking the complete GAFF2 file.
BLOCKS = [('BOND',102,1437,5),('ANGLE',1438,11150,8),('DIHEDRAL',11151,12968,11),
          ('IMPROPER',12969,13007,11),('LJ',13012,13109,0)]
SECTIONS = {'MASS':'MASS','BOND':'BOND','ANGLE':'ANGLE','DIHE':'DIHEDRAL',
            'IMPROPER':'IMPROPER','NONBON':'LJ'}


def library(path):
    raw=path.read_bytes().replace(b'\r\n',b'\n')
    require(hashlib.sha256(raw).hexdigest()==gaff.REF_HASH,
            'Expected the pinned GAFF 2.2.20 gaff2.dat in dat/leap/parm (see references/p221.md)')
    lines=raw.decode('ascii',errors='replace').splitlines()
    lib=defaultdict(list)
    for sec,start,end,w in BLOCKS:
        for i in range(start,end):
            s=lines[i]
            key=s[:w].replace(' ','') if w else s.split()[0]
            numbers=s[w:].split() if w else s.split()[1:]
            vals=tuple(map(float,numbers[:gaff.SIZES[sec]]))
            lib[sec,key].append((i+1,vals))
    require(gaff.digest((s,k,v) for (s,k),rows in lib.items() for _,v in rows)==gaff.PARAMS,
            'Wrong Amber parameter table')
    return lib


class Term(NamedTuple):
    key: str
    native: tuple
    note: str
    line: int

    def gmx(self,sec):
        return list(self.native[:1]) if sec=='MASS' else top.convert(sec,self.native)


def pattern(sec,keys):
    """Canonicalize a *lookup key*, never reorder the interaction in the ITP."""
    if sec=='IMPROPER':
        a,b,d=sorted((keys[0],keys[1],keys[3]))
        return (a,b,keys[2],d)
    return min(keys,keys[::-1])


def parse(path):
    data={}
    sec=None
    pending=None
    for i,line in enumerate(path.read_text(encoding='ascii').splitlines(),1):
        s=line.strip()
        if not s or i==1:
            continue
        if s in SECTIONS:
            sec=SECTIONS[s]
            require(sec not in data and pending is None,'Duplicate section or truncated DIHE')
            data[sec]={}
            continue
        require(sec is not None,'Missing frcmod header')
        n={'BOND':2,'ANGLE':3,'DIHEDRAL':4,'IMPROPER':4}.get(sec,1)
        m=re.fullmatch(r'((?:[A-Za-z0-9*+_]+\s*-\s*){'+str(n-1)+r'}[A-Za-z0-9*+_]+)\s+(.+)',s)
        require(m,'Unexpected frcmod line '+str(i))
        key=re.sub(r'\s+','',m[1])
        index=pattern(sec,tuple(key.split('-')))
        nv=gaff.SIZES.get(sec,2)
        rest=m[2].split(None,nv)
        v=tuple(map(float,rest[:nv]))
        require(len(v)==nv and all(math.isfinite(x) for x in v),'Invalid numbers for '+key)
        if sec in ('DIHEDRAL','IMPROPER'):
            require(v[-1].is_integer() and v[-1]!=0 and
                    (v[0]>0 if sec=='DIHEDRAL' else v[-1]>0),'Invalid periodicity or divisor for '+key)
        require((pending is None and index not in data[sec]) or pending==(sec,key),
                'Duplicate term or broken DIHE continuation for '+key)
        data[sec].setdefault(index,[]).append(Term(key,v,rest[nv] if len(rest)>nv else '',i))
        pending=(sec,key) if sec=='DIHEDRAL' and v[-1]<0 else None
    require(list(data)==list(SECTIONS.values()) and pending is None,'Incomplete frcmod '+str(path))
    return data


def read_pair(folder):
    full=parse(folder/'all.frcmod')
    extra=parse(folder/'supplement.frcmod')
    for sec,rows in extra.items():
        for key,terms in rows.items():
            require(key in full[sec] and [t.native for t in terms]==[t.native for t in full[sec][key]],
                    'Full and supplemental frcmod disagree for '+str(key))
    return full,extra


def origin(terms,supplement):
    if not terms:
        return 'ABSENT','',''
    note=' '.join(t.note for t in terms)
    score=re.search(r'penalty score\s*=\s*([\d.]+)',note,re.I)
    m=re.search(r'(?:same as|general improper torsional angle)\s+([\w+*]+(?:\s*-\s*[\w+*]+)*)',note,re.I)
    source=re.sub(r'\s+','',m[1]) if m else ''
    if re.search(r'ATTN|need[s ]*revision|missing|not found',note,re.I):
        kind='ATTENTION'
    elif 'default' in note.lower():
        kind='DEFAULT'
    elif 'same as' in note.lower():
        kind='ANALOGY'
    elif 'using general improper' in note.lower():
        kind='GENERAL'
    elif supplement or note.strip():
        kind='OTHER_ESTIMATE'
    else:
        kind='LIBRARY'
    return kind,source,score[1] if score else ''


def series(lib,key):
    group=[]
    for line,v in lib.get(('DIHEDRAL',key),[]):
        group.append((line,v))
        if v[-1]>0:
            yield group
            group=[]
    require(not group,'Unterminated GAFF2 torsion '+key)


def same_values(a,b):
    # Preserve repeated components and match the complete phase, amplitude and period.
    return len(a)==len(b) and all(top.close(x,y) for x,y in zip(sorted(a),sorted(b)))


def special_series(lib,key,sob,amber):
    options=list(series(lib,key))
    if len(options)<2:
        return []
    result=[]
    for group in options:
        numbers=[top.convert('DIHEDRAL',v) for _,v in group]
        result.append(dict(rule=key,gaff2_lines=','.join(str(i) for i,_ in group),
                           native=' | '.join(' '.join(map(str,v)) for _,v in group),
                           sobtop_selected=same_values(sob,numbers),parmchk2_selected=same_values(amber,numbers)))
    return result
