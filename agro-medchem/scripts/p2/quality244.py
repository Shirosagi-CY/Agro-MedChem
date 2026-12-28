"""P2.4.4 geometry audit. Distances inside this module are in angstroms unless labeled."""
from collections import defaultdict,Counter
from itertools import combinations
import csv,gzip,re
import numpy as np
from scipy.spatial import cKDTree
import static243 as ev, static24 as st, geometry243 as geo
from mw import require
from poses import csvrows,validate_xyz
from stereo_map import stereo,placed,labels

LIMITS=dict(bond_relative=.10,angle_degrees=20.,water_length_A=.10,
            close_A={'H-H':1.20,'H-X':1.40,'X-X':2.00})


def read_coordinates(folder,solute,rows,p,expected,mat,shift,k):
    n=len(solute)
    raw=(folder/'ionized.gro').read_text('ascii').splitlines()
    require(int(raw[1])==len(raw)-3==expected,'Atom count does not match topology')
    require(raw[-1]==geo.cell_text(mat),'Box differs')
    xyz=geo.coords(raw[2:-1],8)
    original=np.array([[float(r[q+'_A']) for q in 'xyz'] for r in solute])
    delta=float(np.max(abs((xyz[:n]-shift)*10-original)))
    require(delta<=5.1e-8,'Original solute coordinates changed')
    with gzip.open(folder/'system-map.csv.gz','rt',encoding='utf-8-sig') as f:
        count=0
        for i,row in enumerate(csv.DictReader(f),1):
            require(i<=expected and int(row['system_row'])==i==int(row['dump_index'])+1 and
                int(raw[i+1][15:20])==i%100000==int(row['gro_serial']) and
                raw[i+1][10:15].strip()==row['atom'] and int(raw[i+1][:5])==int(row['resid'])%100000,
                'System map / GRO order differs at '+str(i))
            if i<=n:
                require(all(solute[i-1][key]==row[key] for key in
                    ('atom','parent_system','local_row','resid','chain','reference_row','molecule_type')),
                    'Dry to final solute mapping mismatch')
            elif row['molecule_type']=='SOL':
                site=(i-n-1)%k
                require(row['atom']==geo.NAMES[site] and row['parent_system']==(str(i-site) if site else ''),
                        'Wrong solvent parent site')
            count=i
    require(count==expected,'Incomplete global index table')
    ids=[int(r['system_row']) for r in rows]
    require(ids==list(range(n-len(rows)+1,n+1)) and
        all(all(int(r[q])==i for q in ('boxed_row','solvated_row','ionized_row'))
            and r['reference_row']==r['final_reference_row'] for i,r in zip(ids,rows)),'Wrong ligand order')
    lig=xyz[np.array(ids)-1]*10
    validate_xyz(p['mol'],lig)
    cip=labels(stereo(placed(p['mol'],lig)))
    require(cip==labels(p['mol']),'Wrong absolute configuration')
    return xyz*10,round(delta,11),cip,original


def description(line,i,solute):
    if i<len(solute):
        r=solute[i]
        return r['chain']+':'+r['residue']+r['resid']+':'+r['atom']
    return line[5:10].strip()+str(int(line[:5]))+':'+line[10:15].strip()


def parameterized(parts,kind,field):
    params={int(j):float(v) for j,v in re.findall(
        r'functype\[\s*(\d+)\]='+kind+r',\s+'+field+r'=\s*([^,]+),',parts[0])}
    offset=0
    groups=[]
    for b in parts[1:5]:
        for t,ids in st.interactions(b,kind):
            groups.append(([i+offset-1 for i in ids],params[t]))
        offset+=int(re.search(r'atom \((\d+)\)',b)[1])
    return np.array([x for x,t in groups],int),np.array([t for x,t in groups])


def excluded(neighbours):
    # Exclude covalent 1-2, 1-3 and 1-4 neighbours within the solute from the clash screen.
    result=set()
    for i in range(len(neighbours)):
        visited={i}
        for _ in range(3):
            visited.update({j for k in visited for j in neighbours[k]})
        result.update((i,j) for j in visited if j>i)
    return result


def bonded(parts,x,solute,names,original):
    n=len(solute)
    bonds,b0=parameterized(parts,'BONDS','b0A')
    angles,t0=parameterized(parts,'ANGLES','thA')
    b0*=10
    graph=[set() for i in range(n)]
    for i,j in bonds:
        graph[i].add(j)
        graph[j].add(i)
    require(all(graph),'Isolated solute atom')
    hydrogen=0
    for i,r in enumerate(solute):
        if r['element']=='H':
            require(graph[i]=={int(r['parent_system'])-1},'Hydrogen connected to wrong atom')
            hydrogen+=1
    orient=[]
    for i,adj in enumerate(graph):
        if len(adj)!=4:
            continue
        ids=sorted(adj)
        volume=lambda xyz:float(np.linalg.det(xyz[ids[:3]]-xyz[ids[3]]))
        before,after=volume(original),volume(x)
        require(abs(before)>1.e-5 and before*after>0,'Local inversion at '+names[i])
        orient.append(dict(system_row=i+1,atom=names[i],dry_volume6_A3=round(before,6),final_volume6_A3=round(after,6)))
    lengths=np.linalg.norm(x[bonds[:,0]]-x[bonds[:,1]],axis=1)
    require(len(bonds)>0 and np.all(b0>0) and lengths.min()>.5,'Missing or collapsed covalent bond')
    u=x[angles[:,0]]-x[angles[:,1]]
    v=x[angles[:,2]]-x[angles[:,1]]
    theta=np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i',u,v)/
            (np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1)),-1,1)))
    require(np.isfinite(theta).all(),'Nonfinite solute angle')
    issues=[]
    deviation=np.abs(lengths/b0-1)
    for tag,ids,observed,exp,err,limit in [('bond_A',bonds,lengths,b0,deviation,LIMITS['bond_relative']),
            ('angle_degrees',angles,theta,t0,abs(theta-t0),LIMITS['angle_degrees'])]:
        for j in np.where(err>=limit)[0]:
            issues.append(dict(metric=tag,rows='-'.join(str(v+1) for v in ids[j]),
                 atoms=' / '.join(names[v] for v in ids[j]),actual=round(float(observed[j]),6),
                 equilibrium=round(float(exp[j]),6),absolute_delta=round(abs(float(observed[j]-exp[j])),6),
                 relative_percent=round(float(err[j])*100,3) if tag=='bond_A' else ''))
    return dict(bonds=len(bonds),angles=len(angles),hydrogen_parents=hydrogen,orientations=len(orient),
        bond_flags=int(sum(deviation>=LIMITS['bond_relative'])),angle_flags=int(sum(abs(theta-t0)>=LIMITS['angle_degrees'])),
        max_bond_percent=round(float(deviation.max()*100),4),max_angle_deg=round(float(abs(theta-t0).max()),4)
        ),issues,orient,excluded(graph)


def water_geometry(parts,xyz,n,k,nw):
    ref=re.search(r'=SETTLE,\s*doh=\s*([^,]+),\s*dhh=\s*(\S+)',parts[0])
    require(ref is not None,'No compiled water geometry')
    target=np.array([float(ref[1]),float(ref[1]),float(ref[2])])*10
    waters=xyz[n:n+nw*k].reshape(-1,k,3)
    dist=np.linalg.norm(waters[:,[0,0,1]]-waters[:,[1,2,2]],axis=2)
    require(np.min(dist)>.5 and np.max(dist)<2.2,'Broken water molecule or order')
    deviation=np.abs(dist-target)
    if k==4:
        require(np.max(np.linalg.norm(waters[:,3]-waters[:,0],axis=1))<.4,'Water virtual site misplaced')
    return dict(waters=len(waters),water_hydrogen_parents=2*len(waters),
                max_water_error_A=round(float(deviation.max()),6),
                flagged_waters=int(np.any(deviation>=LIMITS['water_length_A'],axis=1).sum()))


def periodic_pairs(x,m,radius):
    # For any distance below radius, each fractional coordinate of the true minimum
    # displacement lies strictly in (-.5,.5). Bound via the reciprocal matrix.
    inv=np.linalg.inv(m)
    limit=np.linalg.norm(inv,2)*radius
    require(limit<.5,'Cell too small for unique periodic contact search')
    f=x@inv
    wrapped=f%1.
    wrapped[wrapped>=1.]=0.
    ids=cKDTree(wrapped,boxsize=1.).query_pairs(limit+1.e-9,output_type='ndarray')
    delta=f[ids[:,0]]-f[ids[:,1]]
    shift=np.rint(delta)
    vector=(delta-shift)@m
    lengths=np.linalg.norm(vector,axis=1)
    active=lengths<radius
    return ids[active],lengths[active],np.any(shift[active]!=0,axis=1)


def scan(x,m,solute,names,ignore,k,nw):
    n=len(solute)
    protein=sum(r['chain']!='L' for r in solute)
    end=n+nw*k
    hydrogen=np.zeros(len(x),bool)
    hydrogen[:n]=[r['element']=='H' for r in solute]
    hydrogen[n+1:end:k]=True
    hydrogen[n+2:end:k]=True
    # TIP4P M sites are not atomic nuclei.
    valid=np.ones(len(x),bool)
    if k==4:
        valid[n+3:end:k]=False
    ids,d,crossed=periodic_pairs(x[valid],m,max(LIMITS['close_A'].values()))
    ids=np.flatnonzero(valid)[ids]
    a,b=ids.T
    num=hydrogen[a].astype(int)+hydrogen[b]
    limit=np.array([LIMITS['close_A'][key] for key in ['X-X','H-X','H-H']])[num]
    same=(a>=n)&(b<end)&((a-n)//k==(b-n)//k)
    chosen=np.flatnonzero((d<limit)&~same)
    def group(i):
        return 'protein' if i<protein else 'ligand' if i<n else 'water' if i<end else 'ion'
    flags=[]
    for j in chosen:
        i,t=map(int,ids[j])
        if t<n and (i,t) in ignore:
            continue
        flags.append(dict(scope=group(i)+'-'+group(t),kind=['X-X','H-X','H-H'][num[j]],
            i=i+1,atom_i=names[i],j=t+1,atom_j=names[t],distance_A=round(float(d[j]),6),
            threshold_A=float(limit[j]),periodic=bool(crossed[j])))
    return sorted(flags,key=lambda r:(r['distance_A'],r['i'],r['j']))


def audit(folder,dry,m,shift,summary,k,p,tag):
    solute=csvrows(dry/'system-map.csv')
    rows=csvrows(folder/'ligand-map.csv')
    n,nw=len(solute),summary['water_after']
    xyz,delta,cip,original=read_coordinates(folder,solute,rows,p,summary['final_atoms'],m,shift,k)
    raw=(folder/'ionized.gro').read_text('ascii').splitlines()[2:-1]
    names=[description(s,i,solute) for i,s in enumerate(raw)]
    parts=ev.blocks(ev.archive(folder/'static'/(tag+'-dump.txt.gz')))
    cov,issues,orient,ignore=bonded(parts,xyz,solute,names,original)
    water=water_geometry(parts,xyz,n,k,nw)
    contacts=scan(xyz,m*10,solute,names,ignore,k,nw)
    result=dict(cip=cip,max_inverse_delta_A=delta,**cov,**water,close_pairs=len(contacts),
        by_scope=dict(Counter(r['scope'] for r in contacts)),by_kind=dict(Counter(r['kind'] for r in contacts)),
        across_boundary=sum(r['periodic'] for r in contacts),closest=contacts[:1])
    return result,issues,orient,contacts
