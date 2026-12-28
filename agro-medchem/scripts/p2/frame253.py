"""Read full G96 frames. Distances in angstroms, global IDs are one-based throughout exports."""
from itertools import product
import csv,gzip
import numpy as np
import quality244 as qc, placement245 as fix
from mw import require,read
from poses import csvrows,validate_xyz
from stereo_map import labels,placed,stereo

IMAGES=np.array(list(product((-1,0,1),repeat=3)))


def g96(text,ctx):
    records=text.splitlines()
    require(records[0]=='TITLE' and records.count('POSITION')==records.count('BOX')==1,'Single labeled G96 required')
    start=records.index('POSITION')+1
    stop=start+len(ctx.lines)
    require(records[stop]=='END' and records[-1]=='END' and records.index('BOX')==len(records)-3 and
            records.index('BOX')>stop,'Truncated coordinate or box block')
    vals=np.array(records[-2].split(),float)
    require(len(vals)==9 and np.allclose(vals[[0,3,4,5,1,6,7,8,2]].reshape(3,3)*10,ctx.box,
            atol=2e-5,rtol=0),'Cell vectors changed')
    xyz=np.empty_like(ctx.ref)
    offset=0
    for i,(s,g) in enumerate(zip(records[start:stop],ctx.lines)):
        # Some GROMACS releases renumber the contiguous single-residue block from LIG.
        if i==ctx.ids[0]:
            offset=int(s[:5])-int(g[:5])
        require(len(s)==69 and int(s[17:24])==i+1 and int(s[:5])==(int(g[:5])+offset)%100000
                and s[6:11].strip()==g[5:10].strip() and s[12:17].strip()==g[10:15].strip(),
                'G96 identity mismatch at global atom '+str(i+1))
        xyz[i]=[float(s[j:j+15]) for j in (24,39,54)]
    require(np.isfinite(xyz).all() and np.max(np.abs(xyz))<1e4,'Invalid coordinates')
    return xyz*10


def locate(ctx,ids):
    found={}
    with gzip.open(ctx.folder/'system-map.csv.gz','rt',encoding='utf-8-sig') as f:
        for i,r in enumerate(csv.DictReader(f),1):
            if i not in ids:
                continue
            require(int(r['system_row'])==i and int(r['dump_index'])==i-1,'Incorrect global map')
            found[i]=dict(r,residue=ctx.lines[i-1][5:10].strip(),site=ctx.names[i-1],
                          pdb_serial=ctx.sol[i-1]['pdb_serial'] if i<=ctx.n else '')
            if len(found)==len(ids):
                break
    require(set(found)==ids,'Force atom absent in global map')
    return found


def nearest(d,box):
    v=d-np.rint(d@np.linalg.inv(box))@box
    opts=v[...,None,:]+IMAGES@box
    j=np.argmin(np.sum(opts**2,axis=-1),axis=-1)
    return np.take_along_axis(opts,j[...,None,None],axis=-2)[...,0,:]


def whole(c,x):
    # Reference-guided imaging of each atom, then full graph and water-bond certification.
    inv=np.linalg.inv(c.box)
    anchor=c.fit[0]
    base=x[anchor]-c.ref[anchor]
    d=x-c.ref-base
    result=x-np.rint(d@inv)@c.box
    lig=c.ids
    delta=(result[lig]-c.ref[lig]).mean(0)-(result[c.fit]-c.ref[c.fit]).mean(0)
    result[lig]+=nearest(delta,c.box)-delta
    water=result[c.n:c.n+c.k*c.nw].reshape(-1,c.k,3)
    water[:,1:]-=np.rint((water[:,1:]-water[:,:1])@inv)@c.box
    return result


def motion(c,x,ref):
    p,q=x[c.fit],ref[c.fit]
    u,s,vt=np.linalg.svd((p-p.mean(0)).T@(q-q.mean(0)))
    require(s[1]>1e-6,'Degenerate alignment pocket')
    rot=u@np.diag([1,1,np.sign(np.linalg.det(u@vt))])@vt
    aligned=(x-p.mean(0))@rot+q.mean(0)
    diff=aligned-ref
    dr=np.linalg.norm(diff,axis=1)
    rms=lambda ids:round(float(np.sqrt(np.mean(dr[ids]**2))),7)
    peak=int(c.heavy[np.argmax(dr[c.heavy])])
    return dict(rmsd_A=rms(c.heavy),all_H_included_A=rms(c.ids),pocket_fit_A=rms(c.fit),
        max_heavy_A=round(float(dr[peak]),7),max_heavy_row=peak+1,max_atom=c.names[peak],
        com_A=round(float(np.linalg.norm(np.average(diff[c.ids],axis=0,weights=c.mass))),7),
        fit_atoms=len(c.fit),heavy_atoms=len(c.heavy)),dr


def level(value,warn,pause):
    return 'PAUSE' if value>pause else 'WARN' if value>warn else 'OK'


class System:
    def __init__(self,a,p):
        self.name=p['molecule']
        self.p=p
        self.folder=a.prepared/self.name
        self.lines=(self.folder/'system.gro').read_text('ascii').splitlines()[2:-1]
        self.sol=csvrows(a.dry/self.name/'system-map.csv')
        self.n=len(self.sol)
        self.ref=qc.geo.coords(self.lines,8)*10
        self.names=[qc.description(s,i,self.sol) for i,s in enumerate(self.lines)]
        meta=read(a.repaired/'manifest.json')
        self.box=np.asarray(meta['box']['cell_nm'])*10
        self.nw=meta['members'][self.name]['summary']['waters']
        self.k=meta['config']['water_sites']
        self.parts=qc.ev.blocks(qc.ev.archive(self.folder/'dump.txt.gz'))
        self.rows=[r for r in csvrows(a.prepared/'charge-map.csv') if r['molecule']==self.name]
        self.ids=np.array([int(r['system_row'])-1 for r in self.rows])
        self.heavy=np.array([i for i in self.ids if self.sol[i]['element']!='H'])
        self.fit=np.array((a.stages/'alignment.ndx').read_text().split(']')[1].split(),int)-1
        self.pocket=[r for r in csvrows(a.stages/'pocket.csv') if r['molecule']==self.name]
        self.adj=fix.network(self.parts,self.sol)[0]
        self.hh=fix.hh(self.ref,self.sol)
        lig=qc.ev.templates(qc.ev.archive(self.folder/'expanded.txt.gz'),['LIG'])['LIG']
        self.mass=[float(r[7]) for r in lig]
        require(len(self.fit)>=3 and len(set(self.fit))==len(self.fit) and
                all(self.sol[i]['atom'] in ('N','CA','C') for i in self.fit),'Invalid fixed pocket')
        require(len(self.ids)==len(self.mass)==p['mol'].GetNumAtoms() and all(
            self.sol[i]['atom']==r['atom'] and int(r['member_row'])==int(r['itp_row'])==j and
            self.sol[i]['reference_row']==r['reference_row'] and self.sol[i]['parent_system']==r['parent_system']
            for j,(i,r) in enumerate(zip(self.ids,self.rows),1)),'Wrong member, parent or charge mapping')
        self.monitor=diagnostics(self,self.ref)


def diagnostics(c,x):
    out={}
    def pair(key,i,j):
        d=np.linalg.norm(nearest(x[i]-x[j],c.box))
        out[key]=(int(i+1),int(j+1),round(float(d),6))
    for i,r in enumerate(c.sol):
        if r['residue']=='CYS' and r['atom']=='HG':
            pair('SH '+c.names[i],i,int(r['parent_system'])-1)
        if r['chain']=='B' and r['resid']=='247' and r['atom'] in ('OC1','OC2'):
            for j,t in enumerate(c.sol):
                if t['chain']=='B' and t['resid']=='200' and t['atom'] in ('OE1','OE2'):
                    pair(c.names[i]+' / '+c.names[j],i,j)
        if r['chain']=='L' and r['atom'] in ('N7','N8'):
            a,b,z=x[sorted(c.adj[i])]
            normal=fix.unit(np.cross(a-z,b-z))
            out[c.names[i]+' |plane|']=(i+1,'',round(abs(float((x[i]-z)@normal)),6))
    for i,j in c.hh:
        pair('HH '+str(i+1)+'-'+str(j+1),i,j)
    for r in c.pocket:
        ids=np.array([i for i,t in enumerate(c.sol) if t['chain']==r['chain'] and
                      t['resid']==r['resid'] and t['element']!='H'])
        d=nearest(x[ids,None]-x[c.heavy],c.box)
        i,j=np.unravel_index(np.argmin(np.sum(d*d,axis=-1)),d.shape[:2])
        pair('pocket '+r['chain']+':'+r['residue']+r['resid'],ids[i],c.heavy[j])
    oxy=np.arange(c.n,c.n+c.k*c.nw,c.k)
    for i,r in enumerate(c.sol):
        if ((r['chain']=='B' and r['resid']=='84' and r['atom']=='O') or
            (r['chain']=='L' and r['atom']=='O16')):
            d=x[oxy]-x[i]
            d-=np.rint(d@np.linalg.inv(c.box))@c.box
            pair(c.names[i]+' nearest OW',i,oxy[np.argmin(np.sum(d*d,axis=1))])
    return out


def assess(c,raw,prior,warn,pause):
    x=whole(c,raw)
    lig=x[c.ids]
    validate_xyz(c.p['mol'],lig)
    cip=labels(stereo(placed(c.p['mol'],lig)))
    cov,issues,orient,ignore=qc.bonded(c.parts,x,c.sol,c.names,c.ref)
    water=qc.water_geometry(c.parts,x,c.n,c.k,c.nw)
    flags=qc.scan(x,c.box,c.sol,c.names,ignore,c.k,c.nw)
    motion0,dr=motion(c,x,c.ref)
    previous,_=motion(c,x,prior)
    rms=level(motion0['rmsd_A'],warn,pause)
    wide=fix.hh(x,c.sol)
    spec=diagnostics(c,x)
    checks=[dict(metric=k,start_i=i,start_j=j,start_A=d,end_i=spec[k][0],end_j=spec[k][1],end_A=spec[k][2],
             delta_A=round(spec[k][2]-d,6)) for k,(i,j,d) in c.monitor.items()]
    table=[dict(**r,displacement_A=round(float(dr[i]),7),end_x_A=round(float(x[i,0]),8),
                end_y_A=round(float(x[i,1]),8),end_z_A=round(float(x[i,2]),8)) for i,r in zip(c.ids,c.rows)]
    details={'ligand.csv':table,'watch.csv':checks,'contacts.csv':flags,'bond-angle.csv':issues,
             'orientations.csv':orient,'wide-hh.csv':[dict(i=i+1,j=j+1,distance_A=round(float(
                np.linalg.norm(x[i]-x[j])),6),new=(i,j) not in c.hh) for i,j in wide]}
    return x,dict(cip=cip,**cov,**water,**motion0,stage_rmsd_A=previous['rmsd_A'],
        level=rms,global_atoms=len(x),ligand_h=len(c.ids)-len(c.heavy),cross_HH=len(wide),
        close_pairs=len(flags),geometry_ok=not (issues or water['flagged_waters'] or flags)),details
