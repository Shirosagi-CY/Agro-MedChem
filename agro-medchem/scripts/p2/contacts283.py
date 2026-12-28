"""P2.8.3 geometry on the tracked solute image. No fitting, reflection, reimaging or atom matching."""
from collections import OrderedDict
import re
import numpy as np
from scipy.spatial.distance import cdist
from mw import require
import motion282 as mo

BITS={'HB':1,'HP':2,'PF':4,'PT':8,'XB':16}
MASKS=dict(BITS,PI=12,ANY=31)
DEFAULTS=dict(hp_A=4.5,face_A=5.5,edge_A=6.5,face_deg=35.,edge_deg=50.,
    face_axis_deg=33.,edge_axis_deg=30.,offset_A=2.,ring_min_A=4.5,
    xb_A=3.5,cxa_deg=150.,xay_low=80.,xay_high=140.)
PHENYL='CG CD1 CE1 CZ CE2 CD2'
RINGS={'PHE':[PHENYL],'TYR':[PHENYL],
    'HIS':['CG ND1 CE1 NE2 CD2'],'TRP':['CG CD1 NE1 CE2 CD2','CD2 CE2 CZ2 CH2 CZ3 CE3']}
DONORS={'B:173':'NE1','C:46':'NE NH1 NH2','D:91':'OH'}
FIELDS='row step relative_ps kind site protein ligand hydrogen distance_A angle_deg axis_deg offset_A closest_A hit'.split()


def settings(params):
    require(params.keys()==DEFAULTS.keys() and all(np.isfinite(v) and 0<=v<=180 for v in params.values()),
            'Invalid thresholds')
    require(all(0<value<=10 for k,value in params.items() if k.endswith('_A')) and
        params['face_deg']<params['edge_deg']<=90 and params['xay_low']<=params['xay_high'] and
        max(params['face_axis_deg'],params['edge_axis_deg'])<=90,'Inconsistent geometric criteria')


def deg(c):
    return np.degrees(np.arccos(np.clip(c,-1,1)))


def angle(u,v):
    den=np.linalg.norm(u)*np.linalg.norm(v)
    require(den>1e-10,'Undefined contact angle')
    return float(deg((u@v)/den))


def xbond(x,carbon,hal,acceptor,base,opt):
    h=x[hal]
    a=x[acceptor]
    d=float(np.linalg.norm(a-h))
    cxa=angle(x[carbon]-h,a-h)
    xay=angle(h-a,x[base]-a)
    hit=(d<=opt['xb_A'] and cxa>=opt['cxa_deg'] and opt['xay_low']<=xay<=opt['xay_high'])
    return d,cxa,xay,int(hit)


def planes(rings):
    centers=rings.mean(axis=1)
    _,s,v=np.linalg.svd(rings-centers[:,None,:],full_matrices=False)
    require(np.isfinite(s).all() and s[:,1].min()>1.e-5,'Invalid aromatic ring plane')
    return centers,v[:,2,:]


def orient(c,n,d,m):
    delta=c-d
    length=np.linalg.norm(delta,axis=-1)
    require(np.all(length>1e-8),'Coincident ring centers')
    direction=delta/length[...,None]
    dot=lambda a,b:abs((a*b).sum(axis=-1))
    cosine=np.maximum(dot(direction,n),dot(direction,m))
    return length,deg(dot(n,m)),deg(cosine),length*np.sqrt(np.maximum(0,1.-cosine**2))


def pi_class(dist,alpha,beta,offset,nearest,opt):
    if offset<=opt['offset_A'] and nearest<=opt['ring_min_A']:
        if dist<=opt['face_A'] and alpha<=opt['face_deg'] and beta<=opt['face_axis_deg']:
            return 'PF'
        if dist<=opt['edge_A'] and alpha>=opt['edge_deg'] and beta<=opt['edge_axis_deg']:
            return 'PT'
    return 'PI'


def token(i):
    return str(int(i)+1)


class Geometry:
    def __init__(self,c,params,sites,pairs):
        settings(params)
        self.c=c
        self.opt=params
        self.protein=OrderedDict()
        rows=c.rows
        for i,r in enumerate(rows[:mo.P]):
            grp=self.protein.setdefault(mo.site(r),{})
            require(r['atom'] not in grp,'Duplicate atom name in one residue')
            grp[r['atom']]=i
        self.keys=list(self.protein)
        require(len(self.keys)==479 and all('CA' in g for g in self.protein.values()),'Incomplete protein map')
        self.lookup={k:i for i,k in enumerate(self.keys)}
        self.names={k:rows[g['CA']]['residue'] for k,g in self.protein.items()}
        self.ident={i:k for k,g in self.protein.items() for i in g.values()}
        self.lig={r['atom']:mo.P+j for j,r in enumerate(c.lig)}
        self.heavy=c.groups['LIG_Heavy']
        self.selected=list(dict.fromkeys([*mo.KEYS,*sites]))
        require(all(k in self.protein for k in self.selected),'Unknown site, use original chain:resid')
        self.distances={}
        for site in self.selected:
            g=self.protein[site]
            ids=[i for i in g.values() if rows[i]['element']!='H']
            self.distances[site+'|nearest']=(ids,self.heavy.tolist())
            self.distances[site+'|O16']=(ids,[self.lig['O16']])
            if site in DONORS:
                self.distances[site+'|donor-O16']=([g[u] for u in DONORS[site].split()],[self.lig['O16']])
        for label in pairs:
            m=re.fullmatch(r'([BCD]:\d+):([A-Za-z0-9]+)/([A-Za-z0-9]+)',label)
            require(m and m[1] in self.protein and m[2] in self.protein[m[1]] and m[3] in self.lig
                and label not in self.distances,'Expected unique B:173:HE1/O16 etc. with original atom names')
            self.distances[label]=([self.protein[m[1]][m[2]]],[self.lig[m[3]]])
            if m[1] not in self.selected:
                self.selected.append(m[1])
        self.selections={k:(np.array(i),np.array(j)) for k,(i,j) in self.distances.items()}
        self.hydro=[]
        self.accept=[]
        self.hal=[]
        for i,r in enumerate(rows):
            el=r['element']
            heavy=[int(j) for j in c.adj[i] if rows[j]['element']!='H']
            if el=='C' and (i>=mo.P or r['atom'] not in ('C','CA')) and not any(
                    rows[j]['element'] in ('N','O','F') for j in heavy):
                self.hydro.append(i)
            if i<mo.P and (el=='O' or (r['residue']=='HIS' and r['atom'] in ('ND1','NE2') and
                    len(c.adj[i])==len(heavy))):
                require(len(heavy) in (1,2),'Unexpected X-bond acceptor')
                self.accept.append((i,sorted(heavy)))
            if i>=mo.P and el=='Cl':
                require(len(heavy)==1 and rows[heavy[0]]['element']=='C','Invalid C-Cl bond')
                self.hal.append((i,heavy[0]))
        self.hp=np.array([i for i in self.hydro if i<mo.P])
        self.hl=np.array([i for i in self.hydro if i>=mo.P])
        self.xa=np.array([i for i,g in self.accept])
        self.xl=np.array([i for i,g in self.hal])
        require([rows[i]['atom'] for i in self.xl]==['Cl18','Cl19','Cl23'] and
            len(self.hl)>0 and len(self.hp)>0 and len(self.xa)>0,'Unexpected contact features')
        self.rings=[]
        for k,group in self.protein.items():
            for template in RINGS.get(self.names[k],[]):
                self.rings.append([group[v] for v in template.split()])
        self.split=len(self.rings)
        for ring in c.mol.GetRingInfo().AtomRings():
            if all(c.mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
                self.rings.append([j+mo.P for j in ring])
        require(len(self.rings)==self.split+2 and all(len(r) in (5,6) and
            all(j in c.adj[i] for i,j in zip(r,r[1:]+r[:1])) for r in self.rings),'Broken aromatic ring map')
        self.part=[]
        for size in (5,6):
            ids=[j for j,r in enumerate(self.rings) if len(r)==size]
            self.part.append((ids,np.array([self.rings[j] for j in ids])))
        self.rlabels=['+'.join(map(token,r)) for r in self.rings]
        self.prot_sites=[self.ident[i] for i in self.hp]
        self.catalog=dict(protein_hydrophobic=(self.hp+1).tolist(),ligand_hydrophobic=(self.hl+1).tolist(),
            halogen_C_X=[[j+1,i+1] for i,j in self.hal],acceptor_A_Y=[[i+1,*[j+1 for j in ids]] for i,ids in self.accept],
            rings=[dict(atoms=[i+1 for i in r],site=self.ident[r[0]] if r[0]<mo.P else 'L:1') for r in self.rings],
            distances={k:[[i+1 for i in l],[j+1 for j in r]] for k,(l,r) in self.distances.items()},
            keys=self.keys,names=self.names,selected=self.selected)

    def observe(self,x,ix,hits):
        opt=self.opt
        found=[]
        mask=np.zeros(len(self.keys),np.uint8)
        def emit(kind,k,atom,lig,d,h='',ang='',axis='',offset='',nearest='',hit=1):
            if hit:
                mask[self.lookup[k]]|=BITS[kind]
            found.append((ix['row'],ix['step'],ix['relative_ps'],kind,k,atom,lig,h,
                d,ang,axis,offset,nearest,hit))
        for r in hits:
            emit('HB',r['site'],str(r['donor_row']),str(r['acceptor_row']),r['DA_A'],str(r['H_row']),r['DHA_deg'])
        hp=cdist(x[self.hp],x[self.hl])
        for i,j in zip(*np.where(hp<=opt['hp_A'])):
            emit('HP',self.prot_sites[i],token(self.hp[i]),token(self.hl[j]),hp[i,j])
        hal=cdist(x[self.xl],x[self.xa])
        for j,(cl,carbon) in enumerate(self.hal):
            # Keep the nearest acceptor for each chlorine, even when it fails geometry.
            cand=hal[j]<=opt['xb_A']
            cand[hal[j].argmin()]=True
            for u in np.flatnonzero(cand):
                a,bases=self.accept[u]
                options=[(*xbond(x,carbon,cl,a,y,opt),y) for y in bases]
                d,cxa,xay,hit,y=min(options,key=lambda z:(-z[3],abs(z[2]-110.),z[4]))
                emit('XB',self.ident[a],token(a)+'+'+token(y),token(carbon)+'+'+token(cl),d,
                    ang=cxa,axis=xay,hit=hit)
        centers=np.empty((len(self.rings),3))
        normal=np.empty_like(centers)
        for ids,g in self.part:
            centers[ids],normal[ids]=planes(x[g])
        s=self.split
        geom=orient(centers[:s,None],normal[:s,None],centers[s:],normal[s:])
        candidates=(geom[0]<=max(opt['face_A'],opt['edge_A']))
        candidates[geom[0].argmin(axis=0),np.arange(2)]=True
        for i,j in zip(*np.where(candidates)):
            dist,alpha,beta,offset=[f[i,j] for f in geom]
            nearest=cdist(x[self.rings[i]],x[self.rings[s+j]]).min()
            kind=pi_class(dist,alpha,beta,offset,nearest,opt)
            emit(kind,self.ident[self.rings[i][0]],self.rlabels[i],self.rlabels[s+j],dist,
                ang=alpha,axis=beta,offset=offset,nearest=nearest,hit=int(kind!='PI'))
        detail=[]
        for tag,(left,right) in self.selections.items():
            lengths=cdist(x[left],x[right])
            i,j=divmod(int(lengths.argmin()),len(right))
            detail.append((float(lengths[i,j]),int(left[i])+1,int(right[j])+1))
        return mask,found,detail
