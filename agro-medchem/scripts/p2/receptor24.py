"""3ABV SDH mode B. Validate original and confirmed coordinates before adding any atom."""
from pathlib import Path
import os,re,shutil,subprocess
from collections import defaultdict, Counter
from decimal import Decimal as D
import numpy as np
import ligands
from mw import save,read,sha,require,scratch

CHAINS={'B':(9,247),'C':(6,143),'D':(35,136)}
STATES={'HID':0,'HIE':1,'HIP':2}
COORD_CYS={65,70,73,85,158,161,164,168,215,221,225}
FF=('amber99sb-ildn','amber99sb','amber03','amber14sb_parmbsc1')
WATER=('spce','tip3p','spc','tip4p')
BOX=('dodecahedron','cubic','octahedron')
HEADER='; P2.4.2 | MODE B | DRY PREVIEW ONLY | WAITING_RESP2 | NO MD\n'


def library(gmx,folder):
    for path in [folder,os.environ.get('GMXLIB'),gmx.parent.parent/'share/gromacs/top',
                 gmx.parent.parent/'share/top',Path('/usr/share/gromacs/top')]:
        if path and Path(path).is_dir() and (Path(path)/'residuetypes.dat').exists():
            return Path(path).resolve()
        require(not folder,'Check --gmxlib (the top directory containing force fields)')
    raise ValueError('Provide --gmxlib or set GMXLIB')


def options(folder):
    choices={}
    for ff in FF:
        f=folder/(ff+'.ff')
        if (f/'forcefield.itp').is_file() and (f/'ions.itp').is_file():
            choices[ff]=[w for w in WATER if (f/(w+'.itp')).is_file()]
    return dict(defaults=dict(ff=FF[0],water=WATER[0],box=BOX[0],padding_nm=1.2),
                detected_forcefield_water_files=choices,boxes=BOX,
                note='Detected files only. Check origins of third-party ports. Dry preview has no water or ions.')


def execute(gmx,folder,cmd,wd,answers=''):
    env=dict(os.environ,GMXLIB=str(folder),LC_ALL='C',GMX_MAXBACKUP='-1')
    res=subprocess.run([str(gmx),*cmd],input=answers.encode('ascii'),env=env,cwd=wd,
              stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180,
              creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
    text=res.stdout.decode('utf8',errors='replace').replace('\r','')
    require(not res.returncode and 'Fatal error:' not in text,'gmx '+cmd[0]+' failed\n'+text[-1350:])
    return text


def atoms(file):
    return [s for s in file.read_text('ascii',errors='replace').splitlines() if s.startswith('ATOM  ') and s[21] in CHAINS]


def xyz(line):
    return np.array([float(line[i:i+8]) for i in (30,38,46)])


def key(l):
    return (l[21],int(l[22:26]),l[17:20].strip(),l[12:16].strip())


def source(job,pdb):
    require('3ABV' in pdb.read_text('ascii',errors='replace').splitlines()[0],'Expected original 3ABV.pdb')
    records=atoms(pdb)
    original={key(l):l for l in records}
    confirmed=atoms(job.parent/'md/protein.pdb')
    require(len(original)==len(records)==len(confirmed)==3751 and set(original)==set(map(key,confirmed)),
            '3ABV B/C/D identity, chain, altloc or heavy atom count changed')
    for l in confirmed:
        a=original[key(l)]
        require(a[16]==a[26]==l[16]==l[26]==' ' and a[6:11]==l[6:11] and a[54:60]==l[54:60]
                and np.array_equal(xyz(l),xyz(a)),'Changed original protein atom '+l[:26])
    incomplete=[key(l) for l in confirmed if float(l[54:60])!=1]
    require(len(incomplete)==8 and all(k[:3]==('D',126,'ILE') and float(original[k][54:60])==.5
            for k in incomplete),'Unexpected partial occupancy')
    for c,(start,end) in CHAINS.items():
        res=[key(l) for l in confirmed if l[21]==c and key(l)[3]=='CA']
        require([k[1] for k in res]==list(range(start,end+1)),'Chain continuity changed '+c)
        for k,v in zip(res,res[1:]):
            sep=np.linalg.norm(xyz(original[k[:3]+('C',)])-xyz(original[v[:3]+('N',)]))
            require(1.15<sep<1.55,'Check peptide break at '+str(k))
    return ''.join(''.join(s+'\n' for s in confirmed if s[21]==c)+'TER\n' for c in CHAINS)+'END\n'


def choices(text,changes):
    plan={s[21]+':'+s[22:26].strip():'HIE' for s in text.splitlines() if s.startswith('ATOM')
          and key(s)[2:]==('HIS','CA')}
    require(len(plan)==12,'Expected 12 histidines')
    seen=set()
    for spec in changes:
        k,_,val=spec.upper().partition('=')
        require(k in plan and k not in seen and val in STATES,'Use --his B:216=HIE with a unique 3ABV His site')
        plan[k]=val
        seen.add(k)
    return plan


def section(text,name):
    pieces=re.split(r'(?m)^\s*\[\s*(\w+)\s*\].*$',text)
    return [l.partition(';')[0].split() for i in range(1,len(pieces),2) if pieces[i]==name
            for l in pieces[i+1].splitlines() if l.partition(';')[0].strip() and not l.lstrip().startswith('#')]


def selected_ff(folder,ff,water):
    ffdir=folder/(ff+'.ff')
    require(ff in FF and water in options(folder)['detected_forcefield_water_files'].get(ff,[]),
            'Selected Amber force field or water topology unavailable')
    txt=(ffdir/'forcefield.itp').read_text('utf8')
    defaults=section(txt,'defaults')
    require(len(defaults)==1 and defaults[0][:3]==['1','2','yes'] and float(defaults[0][3])==.5
            and abs(float(defaults[0][4])-1/1.2)<.00004,'Unsupported 1-4 policy')
    settings='\n'.join(l for l in txt.splitlines() if l.strip().startswith('#define '))
    includes=re.findall(r'(?m)^#include\s+"([\w.]+)"',txt)
    require(includes[:2]==['ffnonbonded.itp','ffbonded.itp'] and set(includes[2:])<=set(['gbsa.itp']),
            'Review non-standard ff includes')
    local=HEADER+settings+'\n[ defaults ]\n1 2 yes 0.5 0.833333333333\n'+''.join(
        '#include "'+ff+'.ff/'+k+'"\n' for k in includes)
    data={p.name:sha(p) for p in sorted(ffdir.iterdir()) if p.is_file()}
    return local,dict(forcefield=ff,water=water,files=data,original_defaults=defaults[0],
                      global_defaults=['1','2','yes','0.5','0.833333333333'])


def pdb2gmx(gmx,folder,wd,ff,water,plan,automatic=False):
    # Some Windows builds enumerate both the detected prefix and GMXLIB.
    # A private force field in cwd takes priority over either lookup path.
    shutil.copytree(folder/(ff+'.ff'),wd/(ff+'.ff'))
    cmd=['pdb2gmx','-f','BCD.pdb','-o','protein.pdb','-p','protein.top','-ff',ff,'-water',water,
         '-chainsep','id_or_ter','-merge','no']
    if not automatic:
        cmd.append('-his')
    log=execute(gmx,folder,cmd,wd,'' if automatic else ''.join(str(STATES[v])+'\n' for v in plan.values()))
    warnings=[s for s in log.splitlines() if re.match(r'(?i)^\s*WARNING',s)]
    require(all('0 atoms with zero occupancy and 8 atoms' in s for s in warnings),'Unexpected warning '+str(warnings))
    require(not re.search('(?i)long bond|missing atom|dangling bond|short bond',log),'Protein geometry warning')
    require('479 residues' in log,'Unexpected receptor size')
    if not automatic:
        require(log.count('Which HISTIDINE')==len(plan),'Check interactive His selection')
    require(section((wd/'protein.top').read_text('utf8',errors='replace'),'molecules')==
            [['Protein_chain_'+c,'1'] for c in CHAINS],'Wrong protein chain order')
    return log,cmd


def states(text):
    return {int(i):v for i,v in re.findall(r'(?m)^;\s*residue\s+(\d+)\s+\w+\s+rtp\s+(\w+)',text)}


def prepare(root,clean,gmx,folder,cfg):
    root.mkdir()
    save(root/'BCD.pdb',clean)
    plan=cfg['histidines']
    save(root/'histidines.json',plan)
    with scratch('sdh_auto_') as wd:
        save(wd/'BCD.pdb',clean)
        log,cmd=pdb2gmx(gmx,folder,wd,cfg['ff'],cfg['water'],plan,True)
        auto={}
        for c in CHAINS:
            t=(wd/f'protein_Protein_chain_{c}.itp').read_text('utf8',errors='replace')
            auto.update({c+':'+str(i):s for i,s in states(t).items() if s in STATES})
        require(set(auto)==set(plan),'Automatic His control incomplete')
        save(root/'automatic.json',auto)
        save(root/'automatic.log',log)
    with scratch('sdh_select_') as wd:
        save(wd/'BCD.pdb',clean)
        log,selected=pdb2gmx(gmx,folder,wd,cfg['ff'],cfg['water'],plan)
        save(root/'pdb2gmx.log',log)
        save(root/'commands.json',dict(automatic=cmd,selected=selected,
            answers=[STATES[v] for v in plan.values()],GMXLIB=str(folder),gmx=str(gmx),sha256=sha(gmx)))
        out=(wd/'protein.pdb').read_text('ascii',errors='replace')
        save(root/'protein.pdb','TITLE     3ABV BCD | P2.4.1 PREVIEW\n'+out.partition('\n')[2])
        for c in CHAINS:
            t=(wd/f'protein_Protein_chain_{c}.itp').read_text('utf8',errors='replace')
            save(root/f'chain_{c}.itp',HEADER+t[t.index('[ moleculetype ]'):])
            shutil.copyfile(wd/f'posre_Protein_chain_{c}.itp',root/f'posre_Protein_chain_{c}.itp')


def audit(root,clean,plan):
    require((root/'BCD.pdb').read_text('ascii')==clean and read(root/'histidines.json')==plan,
            'Changed receptor or His plan')
    orig={key(l):l for l in clean.splitlines() if l.startswith('ATOM')}
    auto=read(root/'automatic.json')
    lines=atoms(root/'protein.pdb')
    before=len(orig)
    rows=[]
    residues=[]
    summary=[]
    chains={}
    for c,(start,end) in CHAINS.items():
        offset=len(rows)
        t=(root/f'chain_{c}.itp').read_text('utf8')
        state=states(t)
        fields=section(t,'atoms')
        bonds=section(t,'bonds')
        require(section(t,'moleculetype')==[['Protein_chain_'+c,'3']] and len(state)==end-start+1
                and t.count('#include "posre_Protein_chain_'+c+'.itp"')==1,'Protein ITP structure')
        heavy=[int(r[0]) for r in fields if float(r[7])>2]
        pos=section((root/f'posre_Protein_chain_{c}.itp').read_text('utf8'),'position_restraints')
        require([int(r[0]) for r in pos]==heavy and all(list(map(float,r[1:]))==[1,1000,1000,1000]
                for r in pos),'Position restraints must use all chain-local heavy atoms')
        near=defaultdict(list)
        for r in bonds:
            i,j=map(int,r[:2])
            require(0<i<=len(fields) and 0<j<=len(fields) and i!=j,'Invalid chain bond')
            near[i].append(j)
            near[j].append(i)
            require(not fields[i-1][4]==fields[j-1][4]=='SG','Unexpected disulfide')
        byres=defaultdict(dict)
        for j,r in enumerate(fields,1):
            line=lines[offset+j-1]
            ch,num,res,atom=key(line)
            atom=re.sub(r'^(\d)(\S+)$',r'\2\1',atom)
            require(len(r)==8 and int(r[0])==j and ch==c and r[2:5]==[str(num),res,atom]
                    and atom not in byres[num],'PDB/ITP row mismatch '+line[:26])
            is_h=float(r[7])<2
            pt=xyz(line)
            source=''
            parent=''
            k=atom
            if atom=='CD' and res=='ILE':
                k='CD1'
            if num==end:
                k={'OC1':'OXT','OC2':'O'}.get(k,k)
            if is_h or (c=='B' and num==247 and atom=='OC1'):
                require(len(near[j])==1 and float(fields[near[j][0]-1][7])>2,'Nonunique parent')
                parent=near[j][0]
                origin='new_hydrogen' if is_h else 'new_terminal_oxygen'
                require((not is_h or atom.startswith('H')) and fields[parent-1][2]==r[2],'Incorrect added atom')
                if not is_h:
                    require(fields[parent-1][4]=='C','Invalid terminal oxygen')
            else:
                source=orig.pop((c,num,res,k))
                require(np.array_equal(pt,xyz(source)),'Protein heavy atom moved: '+line[:26])
                origin='original'
            row=dict(chain=c,resid=num,residue=res,rtp=state[num],chain_row=j,system_row=offset+j,
                     pdb_serial=int(source[6:11]) if source else '',original_atom=k if source else '',
                     occupancy=source[54:60].strip() if source else '',atom=atom,element='H' if is_h else atom[0],
                     atom_type=r[1],mass=r[7],charge_e=r[6],origin=origin,parent_local=parent,
                     parent_system=offset+parent if parent else '',x_A=pt[0],y_A=pt[1],z_A=pt[2])
            rows.append(row)
            byres[num][atom]=row
        for num,group in byres.items():
            res=group['CA']['residue']
            code=state[num]
            site=c+':'+str(num)
            flags=[]
            if num in (start,end):
                flags.append('N-term' if num==start else 'C-term')
            expected=plan.get(site,('N' if num==start else 'C' if num==end else '')+res)
            require(code==expected,'Unexpected RTP '+site+' '+code+' expected '+expected)
            if num==end:
                require({'OC1','OC2'}<=set(group),'Incomplete C terminus')
            if num>start:
                require(byres[num-1]['C']['chain_row'] in near[group['N']['chain_row']],'Broken peptide')
            def bound(child,parent):
                return child in group and group[child]['parent_local']==group[parent]['chain_row']
            if res=='CYS':
                require(bound('HG','SG'),'Cys is not a neutral thiol')
                if c=='B' and num in COORD_CYS:
                    flags.append('former_FeS')
            if res=='HIS':
                require(bound('HD1','ND1')==(code in ('HID','HIP')) and bound('HE2','NE2')==(code in ('HIE','HIP')),
                        'Wrong histidine proton placement')
                if site in ('C:101','D:79'):
                    flags.append('former_heme')
                if site in ('B:216','C:29'):
                    flags.append('pocket')
                if auto[site]!=code:
                    flags.append('differs_from_auto')
            if site=='D:126':
                flags.append('occupancy_0.50')
            q=sum(D(a['charge_e']) for a in group.values())
            expected_q=int(num==start)-int(num==end)+int(res in ('LYS','ARG') or code=='HIP')-int(res in ('ASP','GLU'))
            require(abs(q-expected_q)<D('0.00001'),'Residue formal charge discrepancy '+site)
            residues.append(dict(site=site,residue=res,selected=code,automatic=auto.get(site,''),
                 hydrogens=' '.join(k for k,a in group.items() if a['element']=='H'),
                 net_e=str(q),start_global=min(a['system_row'] for a in group.values()),
                 end_global=max(a['system_row'] for a in group.values()),notes=' '.join(flags)))
        q=sum(D(a[6]) for a in fields)
        count=Counter(v for k,v in plan.items() if k.startswith(c+':'))
        require(len(fields)==dict(B=3836,C=2171,D=1541)[c]+count['HIP'] and
                abs(q-(dict(B=3,C=4,D=2)[c]+count['HIP']))<D('0.00001'),'Unexpected chain size/charge')
        summary.append(dict(chain=c,residues=len(byres),atoms=len(fields),heavy=len(heavy),H=len(fields)-len(heavy),
                            charge_e=int(q.to_integral_value()),first=offset+1,last=len(rows)))
        chains['Protein_chain_'+c]=dict(atoms=fields,bonds=[tuple(map(int,r[:2])) for r in bonds],heavy=heavy)
    require(not orig and len(rows)==len(lines) and sum(r['origin']=='original' for r in rows)==before
            and sum('former_FeS' in r['notes'] for r in residues)==11,'Protein map incomplete')
    points=np.array([[r[k+'_A'] for k in 'xyz'] for r in rows])
    for r in rows:
        if r['parent_system']:
            dist=np.linalg.norm(points[r['system_row']-1]-points[r['parent_system']-1])
            require(.85<dist<1.50,'Added atom distance to parent out of range')
    return dict(rows=rows,residues=residues,summary=summary,chains=chains,xyz=points,lines=lines)
