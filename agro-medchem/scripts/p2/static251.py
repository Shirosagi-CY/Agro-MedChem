"""Check GROMACS P2.5.1 artifacts, independently of the restraint writer."""
from decimal import Decimal as D
import hashlib,re,shutil
import numpy as np
import protocol251 as protocol,static24 as st,static243 as ev,receptor24 as rec
from mw import require,save,scratch
from poses import validate_xyz
from stereo_map import labels,placed,stereo


def commands(active):
    args=['grompp','-f','preview.mdp','-c','ionized.gro','-n','index.ndx','-p','stage.top',
          '-po','effective.mdp','-pp','expanded.top','-o','preview.tpr']
    if active:
        args+=['-r','ionized.gro']
    return [args,['dump','-s','preview.tpr']]


def compile_only(tools,source,stage,files,marker=None):
    out=stage if marker is None else stage/'markers'
    if marker is not None:
        out.mkdir()
    gmx,lib=tools
    args=commands(any(k.startswith('posre_') for k in files))
    with scratch('em251_') as tmp:
        work=tmp/'member'
        work.mkdir()
        (tmp/'receptor').mkdir()
        for f in ['project.itp','chain_B.itp','chain_C.itp','chain_D.itp']:
            shutil.copyfile(source.parent/'receptor'/f,tmp/'receptor'/f)
        for f in ('ionized.gro','index.ndx','ligand_types.itp'):
            shutil.copyfile(source/f,work/f)
        if marker is None:
            shutil.copyfile(source/'ligand.itp',work/'ligand.itp')
        else:
            save(work/'ligand.itp',marker)
        for f,data in files.items():
            save(work/f,data)
        require(protocol.pairs(files['preview.mdp'])['nsteps']=='0','Only zero steps supported')
        log=rec.execute(gmx,lib,args[0],work)
        ev.check_log(log,0)
        save(out/'grompp.log',log)
        save(out/'effective.mdp',(work/'effective.mdp').read_text('utf8',errors='replace'))
        ev.archive(out/'expanded.txt.gz',(work/'expanded.top').read_text('utf8',errors='replace'))
        ev.archive(out/'dump.txt.gz',rec.execute(gmx,lib,args[1],work))


def method(mdp,dump,expected):
    require(expected['nsteps']==0,'Static settings changed')
    method_values(mdp,dump,expected)


def method_values(mdp,dump,expected):
    effective=protocol.pairs(mdp)
    for key,v in expected.items():
        val=effective.get(key.lower())
        require(val is not None and (val==v if isinstance(v,str) else float(val)==v),'Changed MDP '+key)
        if key in ('define','gen-vel','constraints'):
            continue
        field='vdw-type' if key=='vdwtype' else key
        found=re.findall(r'(?mi)^\s*'+field+r'\s*=\s*(\S+)',dump)
        if key=='continuation':
            v='false'
        require(len(found)==1 and (found[0].lower()==v.lower() if isinstance(v,str) else st.close(found[0],v)),
                'Unexpected TPR setting '+key)
    require(not effective.get('include'),'Unexpected MDP include')


def digest(text):
    return hashlib.sha256(text.encode('utf8')).hexdigest()


def expanded_data(text):
    # Retain every non-restraint section, including solvent and molecule counts.
    sections=re.split(r'(?m)^[ \t]*\[\s*(\w+)\s*\].*$',text)
    current=None
    items=[]
    pos={}
    for i in range(1,len(sections),2):
        key=sections[i]
        lines=[x.partition(';')[0].split() for x in sections[i+1].splitlines() if x.partition(';')[0].strip()]
        if key=='moleculetype':
            current=lines[0][0]
        if key=='position_restraints':
            require(current and current not in pos and lines,'Repeated or empty restraint block')
            pos[current]=lines
        else:
            items.append((key,lines))
    return digest(repr(items)),pos


def functions(head):
    rows=re.findall(r'functype\[\s*(\d+)\]=([^\n]+)',head)
    require(rows and all(int(k)==i for i,(k,v) in enumerate(rows)),'Malformed parameter table')
    return [v for _,v in rows]


def invariant(parts,ff):
    # Inserting a restraint changes subsequent functype IDs. Resolve every
    # interaction to its actual parameter string before comparing to P2.4.5.
    head=parts[0]
    result=[re.findall(r'moltype\s*=\s*(\d+) "([^"]+)"\s+#molecules\s*=\s*(\d+)',head),
            [v for v in ff if not v.startswith('POSRES,')]]
    require(len(parts)==8 and len(result[0])==7 and 'FBPOSRES,' not in head,'Unexpected molecule layout')
    require(st.close(re.search(r'fudgeQQ\s*=\s*(\S+)',head)[1],1/1.2),'Changed 1-4 scaling')
    for part in parts[1:]:
        before,sep,rest=part.partition('Position Rest.:')
        require(sep and 'Flat-bottom posres:' in rest,'Cannot identify restraint block')
        data=before+rest.split('Flat-bottom posres:',1)[1].split('\ngrp[')[0]
        require('(POSRES)' not in data,'Unexpected restraint')
        result.append(digest(re.sub(r' type=\s*(\d+) \(',lambda m:' type='+ff[int(m[1])]+' (',data)))
    return digest(repr(result))


def baseline(source):
    parts=ev.blocks(ev.archive(source/'dump.txt.gz'))
    return (expanded_data(ev.archive(source/'expanded.txt.gz'))[0],invariant(parts,functions(parts[0])))


def vectors(text,tag,n):
    rows=re.findall(r'(?m)^[ \t]*'+tag+r'\[\s*(\d+)\]=\{([^}]+)\}',text)
    require(len(rows)==n and all(int(i)==j for j,(i,v) in enumerate(rows)),'Wrong row sequence for '+tag)
    a=np.array([v.split(',') for i,v in rows],float).reshape(n,3)
    require(np.isfinite(a).all(),'Nonfinite '+tag)
    return a


def restraints(parts,ff,expanded,selected,solute,coords,scaled_box=None):
    blocks=re.split(r'(?m)^\s*molblock \(\d+\):',parts[0])[1:]
    require(len(blocks)==7,'Incomplete molecule blocks')
    expected={}
    used=[]
    posids={i for i,v in enumerate(ff) if v.startswith('POSRES,')}
    totals={}
    offset=0
    for h,block,c in zip(blocks,parts[1:],(*protocol.CHAINS,'SOL','NA','CL')):
        mol=c if c in ('SOL','NA','CL') else ('LIG' if c=='L' else 'Protein_chain_'+c)
        require(re.search(r'moltype\s*=\s*\d+ "([^"]+)"',h)[1]==mol and
                re.search(r'\bname="([^"]+)"',block)[1]==mol,'Unexpected molecule block '+mol)
        desired=selected.get(c,{})
        actual=st.interactions(block,'POSRES')
        require([ids for _,ids in actual]==[(i,) for i in desired],'Wrong TPR selection '+mol)
        require(int(re.search(r'Position Rest.:\s+nr:\s*(\d+)',block)[1])==2*len(desired),
                'Wrong restraint length '+mol)
        n=int(re.search(r'atom \((\d+)\)',block)[1])
        if c in protocol.CHAINS:
            require(n>0 and all(r['chain']==c and int(r['local_row'])==j
                    for j,r in enumerate(solute[offset:offset+n],1)),'Chain offset mismatch')
            totals[c]=len(desired)
        for state in ('A','B'):
            tag='posres_x'+state
            count=int(re.search('#'+tag+r'\s*=\s*(\d+)',h)[1])
            require(count==(n if desired else 0),'Wrong reference length '+mol)
            v=vectors(h,tag,count)
            if desired:
                ref=coords[offset:offset+n]
                # For refcoord-scaling=all the dump stores fractional coordinates.
                same=(np.array_equal(v,ref) if scaled_box is None else
                      np.allclose(v@scaled_box,ref,atol=6.e-5,rtol=0))
                require(same,'Reference coordinates changed '+mol+' '+state)
        if desired:
            expected[mol]=[[i,1,k,k,k] for i,k in desired.items()]
        for t,(j,) in actual:
            require(t in posids and 1<=j<=n and solute[offset+j-1]['element']!='H','Bad atom or type')
            used.append(t)
            for state in ('A','B'):
                found=re.findall('fc'+state+r'=\(([^)]+)\)',ff[t])
                require(len(found)==1 and len(found[0].split(','))==3 and
                        all(st.close(x,desired[j]) for x in found[0].split(',')),'Wrong force constant '+state)
        if c in protocol.CHAINS:
            offset+=n
    require(offset==len(solute) and set(used)==posids,'Unused restraints or wrong solute size')
    require(set(expanded)==set(expected) and all(
            [[float(v) for v in line] for line in expanded[k]]==vals for k,vals in expected.items()),
            'Expanded restraint scope or force constants changed')
    return totals


def mapped(rows,p,values,decoded):
    require(len(rows)==len(decoded)==len(p['rows']) and sorted(decoded)==list(range(1,len(rows)+1)),
            'Incomplete marker bijection')
    for j,(r,ref,raw) in enumerate(zip(rows,decoded,p['rows']),1):
        require(all(int(r[k])==j for k in ('member_row','itp_row','gro_row')) and
                int(r['repaired_system_row'])==int(r['system_row'])==int(r['dump_index'])+1 and
                all(int(r[k])==ref==int(raw['reference_row']) for k in ('reference_row','repaired_reference_row')) and
                r['atom']==p['names'][j-1] and r['element']==raw['element'] and
                str(raw['parent_row'])==r['parent_row'],'Mismatch in charge or atom mapping '+str(j))
        if r['element']=='H':
            par=int(r['parent_row'])
            require(p['near'][j]==[par] and int(r['parent_system'])==int(rows[par-1]['system_row']) and
                    int(r['reference_parent'])==decoded[par-1],'Wrong hydrogen parent')
        require((D(r['resp2_e'])==values[j-1] if values is not None else not r['resp2_e']),
                'Charge delivery mismatch')


def audit(out,base,params,selected,solute,xyz,box,p,rows,values,marker):
    text=(out/'grompp.log').read_text('utf8')
    ev.check_log(text,0)
    require('grompp' in text and '-maxwarn' not in text,'Invalid compilation log')
    parts=ev.blocks(ev.archive(out/'dump.txt.gz'))
    method((out/'effective.mdp').read_text('utf8'),parts[0],params)
    topology,pos=expanded_data(ev.archive(out/'expanded.txt.gz'))
    ff=functions(parts[0])
    require((topology,invariant(parts,ff))==base,'Non-restraint topology differs from P2.4.5')
    coords=vectors(parts[-1],'x',len(xyz))
    require(np.allclose(coords,xyz,rtol=6e-6,atol=1.e-6) and
            np.allclose(vectors(parts[-1],'box',3),box,atol=6e-5,rtol=0),'Wrong coordinates or box')
    counts=restraints(parts,ff,pos,selected,solute,coords)
    ids=[int(r['system_row'])-1 for r in rows]
    require(ids==list(range(len(solute)-len(rows),len(solute))),'Wrong coordinate offset')
    lig=coords[ids]*10
    validate_xyz(p['mol'],lig)
    cip=labels(stereo(placed(p['mol'],lig)))
    n=len(rows)
    q=[D(2*int(r['reference_row'])-n-1)/1000 for r in rows] if marker else (
        values if values is not None else [D(0)]*n)
    readback=ev.charge_readback(parts[4],q)
    decoded=[]
    if marker:
        for item in readback:
            tag=(D(item['q_e'])*1000+n+1)/2
            require(tag==int(tag),'Invalid compiled row tag')
            decoded.append(int(tag))
        mapped(rows,p,values,decoded)
    return dict(counts=counts,atoms=len(coords),cip=cip,ligand_bonds=len(p['graph']['bonds']),
            max_dump_delta_nm=round(float(abs(coords-xyz).max()),9),ligand_AB_rows=len(readback),
            decoded_reference_rows=decoded,notes=len(re.findall(r'(?m)^NOTE \d+',text)),
            coordinates_sha256=digest(coords.tobytes().hex()),nonrestraint_sha256=base[1])
