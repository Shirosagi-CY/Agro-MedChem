"""Assemble a guarded dry topology in the receptor frame. Do not publish charge markers."""
from decimal import Decimal as D
import math
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
import receptor24 as rec, charge_io
from mw import require
from poses import csvrows


def protein_contacts(prot):
    points=prot['xyz']
    rows=prot['rows']
    contacts=[]
    for a,b in sorted(cKDTree(points).query_pairs(1.8)):
        i,j=rows[a],rows[b]
        if (i['chain'],i['resid'])==(j['chain'],j['resid']) or i['element']!='H' or j['element']!='H':
            continue
        contacts.append(dict(i=a+1,site_i=label(i),j=b+1,site_j=label(j),
                             distance_A=round(float(np.linalg.norm(points[a]-points[b])),5)))
    return sorted(contacts,key=lambda x:x['distance_A'])


def label(r):
    return r['chain']+':'+r['residue']+str(r['resid'])+':'+r['atom']


def pocket(prot,p,cutoff):
    contact=[]
    whole=cdist(prot['xyz'],p['xyz'])
    heavy=np.flatnonzero([r['element']!='H' for r in p['rows']])
    rows=prot['rows']
    protein_heavy=np.array([r['element']!='H' for r in rows])
    near=whole[:,heavy].min(axis=1)
    sites={(r['chain'],r['resid']) for i,r in enumerate(rows) if protein_heavy[i] and near[i]<=cutoff}
    ids=[r['system_row'] for r in rows if (r['chain'],r['resid']) in sites]
    for a,b in zip(*np.where(whole<2.0)):
        r=rows[a]
        contact.append(dict(protein_row=int(a)+1,protein_atom=label(r),member_row=int(b)+1,ligand_atom=p['names'][b],
             distance_A=round(float(whole[a,b]),6),HH=r['element']==p['rows'][b]['element']=='H'))
    contact.sort(key=lambda v:v['distance_A'])
    mins={c:round(float(near[protein_heavy & np.array([r['chain']==c for r in rows])].min()),5) for c in rec.CHAINS}
    return ids,sorted(c+':'+str(num) for c,num in sites),mins,contact


def dimensions(prot,poses,padding):
    # Convex hull vertices suffice for the diameter. Use the larger dry complex for all members.
    from scipy.spatial import ConvexHull
    from scipy.spatial.distance import pdist
    require(np.isfinite(padding) and .5<=padding<=10,'Check padding in nm')
    spans={}
    for name,p in poses.items():
        x=np.vstack([prot['xyz'],p['xyz']])
        spans[name]=round(float(pdist(x[ConvexHull(x).vertices]).max()/10),8)
    return spans,math.ceil((max(spans.values())+2*padding)*1000)/1000


def merged_rows(prot,p,src,probe):
    prior=[r for r in csvrows(probe/'rows.csv') if r['molecule']==p['molecule']]
    orig=csvrows(src/'atom-map.csv')
    n=len(prot['rows'])
    require(len(prior)==len(orig)==len(p['rows']) and p['charge']==0,'Need validated neutral pose')
    result=[]
    for j,(q,a,v) in enumerate(zip(prior,orig,p['rows']),1):
        require(q['member_row']==q['itp_row']==q['gro_row']==str(j) and q['decoded_reference_row']==q['reference_row']
                and not a['resp2_e'] and not q['resp2_e'] and q['status']=='NONPHYSICAL_TEST_ONLY'
                and all(a[k]==q[k] for k in ('pose_id','molecule','member_row','reference_row','source_row',
                        'parent_row','reference_parent','sobtop_row','amber_row','gaff2_type','atom','itp_row'))
                and all(str(v[k])==q[k] for k in ('member_row','reference_row','parent_row','reference_parent','atom')),
                'Inconsistent P1.5.1 / P2.2.2 / P2.3 crosswalk')
        if v['element']=='H':
            require(p['near'][j]==[v['parent_row']] and
                p['rows'][v['parent_row']-1]['reference_row']==v['reference_parent'],'Wrong H parent')
        result.append(dict(a,system_row=n+j,dump_index=n+j-1,
             parent_system=n+v['parent_row'] if v['parent_row'] else '',
             system_type='PYD_'+a['gaff2_type'],charge_status='WAITING_RESP2'))
    require(sorted(int(r['reference_row']) for r in result)==list(range(1,len(result)+1)),
            'Reference is not bijective')
    return result


def topology_texts(cfg,p,src,rows,tagged=False):
    types=[r['gaff2_type'] for r in rows]
    q=[D(2*int(r['reference_row'])-len(rows)-1)/1000 if tagged else D(0) for r in rows]
    plain=charge_io.make_text(src,p,types,q,True,False)
    def rename(text,section,idx):
        out=[]
        active=False
        for l in text.splitlines()[1:]:
            if l.startswith('['):
                active=l.split(']')[0].strip('[ ')==section
            if active and l and l[0] not in ';#[':
                fields=l.split()
                require(fields[idx] in types,'Unknown atom type')
                fields[idx]='PYD_'+fields[idx]
                l=' '.join(fields)
            out.append(l)
        return rec.HEADER+'\n'.join(out)+'\n'
    fields=rename(plain['ligand_types.itp'],'atomtypes',0)
    block=rename(plain['ligand.itp'],'atoms',1).replace('AGRO_STATIC_CHECK','AGRO_P24_PREVIEW')
    if tagged:
        block='; NONPHYSICAL TEMPORARY ID PROBE ONLY\n'+block
    ty=[r['system_type'] for r in rows]
    atoms,entries=charge_io.inspect(block,p,ty,q)
    posre=rec.HEADER+plain['posre_lig.itp'].partition('\n')[2]
    pos=rec.section(posre,'position_restraints')
    require([int(s[0]) for s in pos]==[i for i,r in enumerate(rows,1) if r['element']!='H']
            and all(list(map(float,s[1:]))==[1,1000,1000,1000] for s in pos),'Wrong ligand restraint rows')
    top=rec.HEADER+'#ifdef AGRO_P24_PREVIEW\n#include "../receptor/project.itp"\n#include "ligand_types.itp"\n'
    top+=''.join('#include "../receptor/chain_'+c+'.itp"\n' for c in rec.CHAINS)
    top+='#include "ligand.itp"\n'
    top+=''.join('#include "'+cfg['ff']+'.ff/'+k+'.itp"\n' for k in (cfg['water'],'ions'))
    top+='\n[ system ]\n3ABV BCD '+p['molecule']+' dry preview\n\n[ molecules ]\n'
    top+=''.join('Protein_chain_'+c+' 1\n' for c in rec.CHAINS)+'LIG 1\n#endif\n'
    return dict(zip(('topol.top','ligand_types.itp','ligand.itp','posre_lig.itp'),(top,fields,block,posre))),atoms,entries


def index(groups):
    out=''
    for name,ids in groups.items():
        require(len(ids)==len(set(ids)) and len(ids)>0,'Empty or duplicated atom group '+name)
        out+='[ '+name+' ]\n'
        for i in range(0,len(ids),15):
            out+=' '.join(map(str,ids[i:i+15]))+'\n'
    return out


def coordinates(prot,p,rows):
    n=len(prot['rows'])
    title='3ABV BCD + '+p['molecule']+' | DRY PREVIEW, NO MD'
    pdb='TITLE     '+title+'\n'
    gro=title+'\n'+str(n+len(rows))+'\n'
    system=[]
    last=''
    for i,r in enumerate(prot['rows']+rows,1):
        protein=i<=n
        require(r['system_row']==i,'Inconsistent global numbering')
        if protein:
            c,num,res,atom=r['chain'],r['resid'],r['residue'],r['atom']
            typ,local,charge=r['atom_type'],r['chain_row'],r['charge_e']
            mol='Protein_chain_'+c
            pt=prot['xyz'][i-1]
            line=prot['lines'][i-1][:76].ljust(76)+r['element'].rjust(2)
        else:
            c,num,res,atom='L',1,'LIG',r['atom']
            typ,local,charge=r['system_type'],int(r['member_row']),''
            mol='LIG'
            pt=p['xyz'][local-1]
            label=((' '+atom) if len(r['element'])==1 and len(atom)<4 else atom).ljust(4)
            line=f'HETATM{i:5d} {label} LIG L   1    '+''.join(f'{v:8.3f}' for v in pt)+'  1.00  0.00          '+r['element'].rjust(2)
        if last and c!=last:
            pdb+='TER\n'
        last=c
        require(int(line[6:11])==i and max(abs(rec.xyz(line)-pt))<=.000501,'PDB export precision')
        pdb+=line+'\n'
        gro+=f'{num:5d}{res:<5}{atom:>5}{i:5d}'+''.join(f'{x/10:13.8f}' for x in pt)+'\n'
        system.append(dict(system_row=i,dump_index=i-1,molecule_type=mol,chain=c,resid=num,
            residue=res,atom=atom,element=r['element'],local_row=local,parent_system=r['parent_system'],
            pdb_serial=r.get('pdb_serial',''),reference_row=r.get('reference_row',''),atom_type=typ,
            charge_e=charge,x_A=pt[0],y_A=pt[1],z_A=pt[2]))
    pdb+='TER\n'
    for i,neighbors in p['near'].items():
        pdb+='CONECT'+f'{n+i:5d}'+''.join(f'{n+j:5d}' for j in neighbors)+'\n'
    return pdb+'END\n',gro+' 0.00000 0.00000 0.00000\n',system
