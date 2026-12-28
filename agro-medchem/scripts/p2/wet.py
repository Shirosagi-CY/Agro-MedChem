"""P2.4.3. Single-pass 3ABV mode B common box + water + NaCl preview. No dynamics."""
import argparse,sys,re,shutil,csv,io,gzip
from pathlib import Path
from collections import Counter
import numpy as np
import preview as drycli, geometry243 as geo, static243 as ev
import ligands, static24 as st, receptor24 as rec, assembly24 as asm
from mw import save,sha,read,require,scratch
from poses import csvrows,validate_xyz,load_poses
from gaussian_io import binary

SCHEMA='agro-3abv-wet-preview-1'
TITLE='P2.4.3 | MODE B | PREVIEW ONLY | WAITING_RESP2 | NO MD'
HEAD='; '+TITLE+'\n'
STAGES=('boxed','solvated','ionized')


def ndx(path):
    out={}
    for line in path.read_text().splitlines():
        if line.startswith('['):
            key=line.strip('[ ]')
            require(key not in out,'Duplicate group')
            out[key]=[]
        else:
            out[key]+=list(map(int,line.split()))
    return out


def snapshot(folder,src,name,stage,base,x,fluid,k,m,waters,na,cl,verify,title=TITLE):
    n=len(base)
    groups=ndx(src/'index.ndx')
    require(groups['System']==list(range(1,n+1)) and groups['Protein_LIG']==groups['System'],
            'Invalid input index')
    require(waters*k+na+cl==len(fluid) and 0<=waters and (stage=='boxed')==(not waters)
            and (stage=='ionized')==bool(na+cl),'Bad stage inventory')
    total=n+len(fluid)
    groups['System']=list(range(1,total+1))
    begin=n+1
    molecules=dict(Protein_chain_B=1,Protein_chain_C=1,Protein_chain_D=1,LIG=1)
    heads=[s[:20] for s in base]
    res=1
    for molecule,count,atoms in [('SOL',waters,geo.NAMES[:k]),('NA',na,['NA']),('CL',cl,['CL'])]:
        if count:
            molecules[molecule]=count
            groups[molecule]=list(range(begin,begin+count*len(atoms)))
            begin+=count*len(atoms)
            for _ in range(count):
                res+=1
                for atom in atoms:
                    heads.append(f'{res%100000:5d}{molecule:<5}{atom:>5}{(len(heads)+1)%100000:5d}')
    if waters:
        groups['Water_and_ions']=list(range(n+1,total+1))
        if na+cl:
            groups['Ions']=groups['NA']+groups['CL']
    require(begin==total+1 and len(heads)==total,'Wrong coordinate blocks')
    prefix='topol' if stage=='ionized' else stage
    topology=(src/'topol.top').read_text('utf8')
    require(rec.section(topology,'molecules')==[[s,'1'] for s in list(molecules)[:4]]
            and topology.count('[ molecules ]')==1,'Refuse salted or incorrect input topology')
    topology=topology.partition('[ molecules ]')[0].replace(rec.HEADER,'; '+title+'\n').replace(
        ' dry preview',' '+stage+' preview')+'[ molecules ]\n'
    topology+=''.join(f'{mol} {count}\n' for mol,count in molecules.items())+'#endif\n'
    emit=lambda file,obj:drycli.emit(folder,file,obj,verify)
    emit(prefix+'.top',topology)
    emit('index.ndx' if stage=='ionized' else stage+'.ndx',asm.index(groups))
    if stage=='solvated':
        emit('water-only.ndx',asm.index({'SOL':groups['SOL']}))
    xyz=np.vstack([x,fluid])
    text=[title+' | '+name+' | '+stage,str(total)]
    text.extend(h+f'{a:13.8f}{b:13.8f}{c:13.8f}' for h,(a,b,c) in zip(heads,xyz))
    text.append(geo.cell_text(m))
    emit(stage+'.gro','\n'.join(text)+'\n')
    return molecules,xyz


def wet_map(folder,solute,kept,ions,k,verify):
    # Streaming rows avoid a large expansion of Python dictionaries. GRO serials wrap at 100000.
    path=folder/'system-map.csv.gz'
    with scratch('mapping243_') as temp:
        new=temp/'system.csv.gz'
        with new.open('xb') as binary_file:
            with gzip.GzipFile(filename='',mode='wb',fileobj=binary_file,compresslevel=4,mtime=0) as stream:
                with io.TextIOWrapper(stream,encoding='utf-8-sig',newline='') as txt:
                    w=csv.writer(txt)
                    w.writerow(['system_row','dump_index','gro_serial','molecule_type','molecule_number',
                        'chain','resid','atom','local_row','parent_system','reference_row','water_before','oxygen_before'])
                    for r in solute:
                        i=int(r['system_row'])
                        w.writerow([i,i-1,i%100000,r['molecule_type'],1,r['chain'],r['resid'],r['atom'],
                                    r['local_row'],r['parent_system'],r['reference_row'],'',''])
                    n=len(solute)
                    for j,before in enumerate(kept,1):
                        oxygen=n+k*(j-1)+1
                        for h,atom in enumerate(geo.NAMES[:k]):
                            i=oxygen+h
                            w.writerow([i,i-1,i%100000,'SOL',j,'',j+1,atom,h+1,oxygen if h else '',
                                        '',before+1,n+k*before+1])
                    counts=Counter()
                    for j,r in enumerate(ions):
                        i,kind=r['system_row'],r['ion']
                        counts[kind]+=1
                        w.writerow([i,i-1,i%100000,kind,counts[kind],'',len(kept)+2+j,kind,1,'','',
                                    r['water_before'],r['oxygen_before']])
        if verify:
            require(gzip.decompress(new.read_bytes())==gzip.decompress(path.read_bytes()),
                    'Changed system mapping or water provenance')
        else:
            shutil.copyfile(new,path)


def run_member(a,doc,p,root,m,shift,original,plan,tools,work):
    dry=a.dry
    verify=a.action=='verify'
    cfg=doc['config']
    name=p['molecule']
    src,folder=dry/name,root/name
    out=folder/'static'
    wd=work/'member'
    config=tools['config']
    rebuild=tools.get('rebuild')
    title=tools['title']
    values=None
    k=config['water_sites']
    base,x0=original
    n=len(x0)
    x=(x0+shift).round(8)
    header=doc['members'][name]['summary']
    rows=csvrows(src/'ligand-map.csv')
    solute=csvrows(src/'system-map.csv')
    offset=header['protein_atoms']
    require(len(solute)==n==offset+len(rows) and header['net_dry_e']==config['solute_charge_e']
            and not header['simulation_ready'],'Bad dry inventory')
    require([int(r['system_row']) for r in rows]==list(range(offset+1,n+1)) and all(
        r['reference_row']==r['decoded_reference_row'] and not r['resp2_e'] for r in rows),
        'Incorrect input ligand mapping')
    geo_check=geo.image_check(x,m,cfg['padding_nm'])
    if not verify:
        out.mkdir(parents=True)
        wd.mkdir()
        (work/'receptor').mkdir()
        for f in (root/'receptor').glob('*.itp'):
            shutil.copyfile(f,work/'receptor'/f.name)
    emit=lambda file,data:drycli.emit(folder,file,data,verify)
    for f in sorted(src.glob('*.itp')):
        content=f.read_text('utf8').replace(rec.HEADER,'; '+title+'\n')
        if rebuild and f.name=='ligand.itp':
            values,content=rebuild.merge(p,rows,content)
        emit(f.name,content)

        if not verify:
            shutil.copyfile(folder/f.name,wd/f.name)
    require(not rebuild or values is not None,'Missing charged ligand')
    records=[]
    def tool(label,args,stdin='',dump=False):
        records.append(dict(label=label,argv=args,stdin=stdin))
        path=out/(label+('.txt.gz' if dump else '.log'))
        if verify:
            return ev.archive(path) if dump else path.read_text('utf8')
        local=[str(tools['lib']/arg) if arg==config['water_template'] else arg for arg in args]
        text=rec.execute(tools['gmx'],tools['lib'],local,wd,stdin)
        if dump:
            return ev.archive(path,text)
        save(path,text)
        return text
    def raw(stage):
        path=out/(stage+'-raw.gro.gz')
        text=ev.archive(path) if verify else ev.archive(path,(wd/(stage+'-raw.gro')).read_text('ascii'))
        return geo.raw_gro(text,m,base,x,p)
    def stage(tag,fluid,nw,na=0,cl=0):
        molecules,xyz=snapshot(folder,src,name,tag,base,x,fluid,k,m,nw,na,cl,verify,title)
        # Read exported coordinates back in the common frame. No atom-specific transformation.
        with (folder/(tag+'.gro')).open('r',encoding='ascii') as f:
            next(f)
            require(int(next(f))==len(xyz),'Snapshot atom count changed')
            restored=geo.coords([next(f).rstrip('\r\n') for _ in range(n)],8)-shift
        require(np.max(abs(restored-x0))<1.e-8,'Translation not reversible')
        validate_xyz(p['mol'],restored[offset:]*10)
        if not verify:
            for item in [tag+'.gro',('topol' if tag=='ionized' else tag)+'.top']:
                shutil.copyfile(folder/item,wd/item)
        return molecules,xyz
    def compile_stage(tag,mode,inventory,xyz):
        mdp=st.MDP+(' -DPOSRES -DPOSRES_LIG' if mode=='zero' else '')+'\nld-seed = 243\n'
        drycli.emit(out,tag+'.mdp',mdp,verify)
        if not verify:
            shutil.copyfile(out/(tag+'.mdp'),wd/(tag+'.mdp'))
        wet=tag=='solvated'
        gro='solvated.gro' if wet else 'ionized.gro'
        args=['grompp','-f',tag+'.mdp','-c',gro,'-p','solvated.top' if wet else 'topol.top',
              '-pp',tag+'.pp.top','-o',tag+'.tpr']
        if mode=='zero':
            args+=['-r',gro]
        log=tool(tag,args)
        charge=header['net_dry_e'] if wet else 0
        ev.check_log(log,charge)
        path=out/(tag+'-expanded.txt.gz')
        expanded=ev.archive(path) if verify else ev.archive(path,(wd/(tag+'.pp.top')).read_text('utf8',errors='replace'))
        dump=tool(tag+'-dump',['dump','-s',tag+'.tpr'],dump=True)
        return ev.inspect(dump,expanded,mode,src,p,rows,inventory,xyz,m,charge,
                          values if mode=='zero' else None)
    stage('boxed',np.empty((0,3)),0)
    log=tool('solvate',['solvate','-cp','boxed.gro','-cs',config['water_template'],'-o','solvated-raw.gro'])
    lines,water,sol_error=raw('solvated')
    nw=geo.water_blocks(lines,k)
    require(int(re.search(r'Number of solvent molecules:\s*(\d+)',log)[1])==nw and nw>plan['water_replaced'],
            'Incorrect solvation count')
    warnings=re.findall(r'(?m)^\s*WARNING[^\n]*',log)
    require(all('radii will be guessed' in msg for msg in warnings),'Check solvate warnings')
    inventory,wetxyz=stage('solvated',water,nw)
    before=compile_stage('solvated','zero',inventory,wetxyz)
    require(ndx(folder/'water-only.ndx')=={'SOL':list(range(n+1,n+k*nw+1))},'Must select only complete waters')
    if not verify:
        shutil.copyfile(folder/'water-only.ndx',wd/'water-only.ndx')
    log=tool('genion',['genion','-s','solvated.tpr','-n','water-only.ndx','-o','ionized-raw.gro',
             '-conc',str(config['salt_mol_L']),'-neutral','-pname','NA','-nname','CL','-rmin',
             str(config['rmin_nm']),'-seed',str(config['seed'])],'0\n')
    require(not re.search(r'(?im)^\s*WARNING\b',log),'Review genion warnings')
    repl=geo.replacements(log,n,nw,k,plan,config['seed'])
    lines,final,ion_error=raw('ionized')
    kept,ions=geo.verify_change(n,k,water,final,lines,repl,plan)
    remaining=len(kept)
    distances,watch=geo.contacts(x,final,ions,k,m,solute,doc['members'][name]['pocket'],config['rmin_nm'])
    inventory,xyz=stage('ionized',final,remaining,plan['NA'],plan['CL'])
    require(len(wetxyz)-len(xyz)==(k-1)*len(ions),'Atom balance mismatch')
    actual='reconstructed' if rebuild else 'zero'
    zero=compile_stage(actual,'zero',inventory,xyz)
    # Row identities are encoded only in a private temporary ITP for the second final static compile.
    if not verify:
        marker=asm.topology_texts(cfg,p,a.draft/name,rows,True)[0]['ligand.itp']
        (wd/'ligand.itp').write_text(marker,encoding='ascii')
    marked=compile_stage('markers','markers',inventory,xyz)
    for r,reference in zip(rows,marked['decoded_reference_rows']):
        i=int(r['system_row'])
        require(i-1==int(r['dump_index']) and int(r['reference_row'])==reference
            and (not r['parent_system'] or int(r['parent_system'])==offset+int(r['parent_row'])),
            'Atom/parent/charge mismatch')
        r.update(boxed_row=i,solvated_row=i,ionized_row=i,final_reference_row=reference,
                 final_x_nm=x[i-1,0],final_y_nm=x[i-1,1],final_z_nm=x[i-1,2])
    if rebuild:
        rebuild.finish(name,rows,before,zero)
    emit('ligand-map.csv',rows)
    emit('ion-replacements.csv',ions)
    emit('water-contacts.csv',watch)
    wet_map(folder,solute,kept,ions,k,verify)
    drycli.emit(out,'commands.json',dict(commands=records,nsteps=0,mdrun=False,temporary_tpr=True),verify)
    summary=dict(molecule=name,pose_id=p['pose_id'],cip=header['cip'],dry_atoms=n,solvated_atoms=len(wetxyz),
        water_before=nw,water_after=remaining,NA=plan['NA'],CL=plan['CL'],net_e=0,final_atoms=len(xyz),
        first=offset+1,last=n,ligand_H=header['ligand_H'],minimum_ion_solute_nm=distances['ion_solute_nm'],
        salt_pairs=plan['pairs'],salt_mol_L=plan['salt_mol_L'],charge_status='WAITING_RESP2',
        simulation_ready=False)
    checks=dict(summary=summary,geometry=geo_check,distances=distances,raw_roundoff_nm=[sol_error,ion_error],
        solvate_warnings=[s.strip() for s in warnings],molecules=inventory,solvated=before,zero=zero,
        markers=marked,dry_short_contacts=doc['members'][name]['short_contacts'])
    if rebuild:
        summary['charge_status']=rebuild.status
        checks['reconstructed']=checks.pop('zero')
    emit('checks.json',checks)
    print(name,nw,'->',remaining,'waters',plan['NA'],'NA',plan['CL'],'CL',len(xyz),'atoms, charge 0,',
          len(rows),'mapped, no MD',flush=True)
    return checks,rows


def run(a,rebuild=None):
    verify=a.action=='verify'
    root=a.check if verify else a.out
    upstream=argparse.Namespace(**vars(a))
    upstream.action='verify'
    upstream.check=a.dry
    doc=drycli.run(upstream)
    require(doc['mode']=='3ABV BCD dry preview' and doc['water_count']==doc['ion_count']==0
            and doc['charge_status']=='WAITING_RESP2' and not doc['simulation_ready'],'Requires a dry preview')
    cfg=doc['config']
    poses,proof=load_poses(a.job)
    info,originals,m,shift=geo.common(a.dry,cfg,poses)
    q=sum(r['charge_e'] for r in doc['chains'])
    four=cfg['water']=='tip4p'
    template='tip4p.gro' if four else 'spc216.gro'
    schema=SCHEMA if not rebuild else 'agro-3abv-reconstruction-1'
    if verify:
        stored=read(root/'manifest.json')
        require(sha(root/'manifest.json')==(root/'manifest.sha256').read_text().strip()
            and stored['schema']==schema and ligands.hashes(root)==stored['files'],'Changed wet preview')
        params=stored['config']
        seed,rmin,conc=params['seed'],params['rmin_nm'],params['salt_mol_L']
        assets=stored['assets']
        tools={}
    else:
        require(not root.exists() and all(path.resolve() not in root.resolve().parents
            for path in [a.dry,a.job.parent,a.previous,a.draft,a.probe]),'Choose a fresh directory outside inputs')
        seed,rmin,conc=a.seed,a.rmin,a.salt
        gmx=binary(a.gmx,['gmx','gmx_mpi'])
        lib=rec.library(gmx,a.gmxlib)
        project,ff=rec.selected_ff(lib,cfg['ff'],cfg['water'])
        require(ff==read(a.dry/'receptor/forcefield.json') and
            project==(a.dry/'receptor/project.itp').read_text('utf8'),'Force field changed since dry preview')
        assets={f:sha(lib/f) for f in [template,'vdwradii.dat']}
        tools=dict(gmx=gmx,lib=lib)
    require(type(seed)==int and 1<=seed<=2147483647 and .1<=rmin<=2.,'Require positive seed and rmin 0.1-2 nm')
    config=dict(ff=cfg['ff'],water=cfg['water'],water_template=template,water_sites=4 if four else 3,
         solute_charge_e=q,salt_mol_L=conc,rmin_nm=rmin,seed=seed)
    title=TITLE if not rebuild else rebuild.title
    tools.update(config=config,rebuild=rebuild,title=title)
    plan=geo.salt(info['volume_nm3'],conc,q)
    record=dict(schema=schema,dry_manifest_sha256=sha(a.dry/'manifest.json'),inputs=doc['inputs'],
        mode='3ABV BCD wet preview',config=config,assets=assets,box=info,salt=plan,
        charge_status='WAITING_RESP2',parameters='REVIEW_PARAMETERS',simulation_ready=False,
        gaussian=False,steps_executed=0,mdrun=False,members={})
    if rebuild:
        record.update(charge_status=rebuild.status,charge_input=rebuild.proof)
    if not verify:
        (root/'receptor').mkdir(parents=True)
    for file in sorted((a.dry/'receptor').glob('*.itp')):
        drycli.emit(root/'receptor',file.name,file.read_text('utf8').replace(rec.HEADER,'; '+title+'\n'),verify)
    for file in ['protein-map.csv','short-HH.csv','chains.csv','histidines.csv','cysteines.csv','residues.csv','forcefield.json']:
        old,new=a.dry/'receptor'/file,root/'receptor'/file
        if not verify:
            shutil.copyfile(old,new)
        require(sha(old)==sha(new),'Receptor record differs')
    rows=[]
    for name,p in poses.items():
        with scratch('p243_') as work:
            checks,ligand=run_member(a,doc,p,root,m,shift,originals[name],plan,tools,work)
        record['members'][name]=checks
        rows.extend(ligand)
    for f,values in [('summary',[r['summary'] for r in record['members'].values()]),
                     ('ligand-map',rows),('hydrogens',[r for r in rows if r['element']=='H'])]:
        drycli.emit(root,f+'.csv',values,verify)
    drycli.emit(root,'box.json',info,verify)
    drycli.emit(root,'salt.json',plan,verify)
    record['files']=ligands.hashes(root)
    require(not any(Path(f).suffix in ('.tpr','.xtc','.trr','.edr','.cpt') for f in record['files']),
            'Unexpected dynamics input/output')
    if verify:
        require(record==stored,'Preview record differs from readback')
    else:
        save(root/'manifest.json',record)
        save(root/'manifest.sha256',sha(root/'manifest.json')+'\n')
    print('P2.4.4 reconstruction' if rebuild else 'P2.4.3',a.action,'PASS.',record['charge_status'],'REVIEW_PARAMETERS. No simulation.',flush=True)
    return record


def parser():
    cli=argparse.ArgumentParser(description=__doc__)
    sub=cli.add_subparsers(dest='action',required=True)
    for action in ('preview','verify'):
        p=sub.add_parser(action)
        for key in ('pdb','job','draft','probe','dry','amber-home'):
            p.add_argument('--'+key,type=Path,required=key!='amber-home')
        p.add_argument('--from',dest='previous',type=Path,required=True)
        if action=='preview':
            p.add_argument('--out',type=Path,required=True)
            p.add_argument('--gmx')
            p.add_argument('--gmxlib',type=Path)
            p.add_argument('--salt',type=float,default=.154,help='NaCl mol/L before neutralizing counterions')
            p.add_argument('--rmin',type=float,default=.6,help='Minimum separation in nm')
            p.add_argument('--seed',type=int,default=243,help='genion placement seed only')
        else:
            p.add_argument('--check',type=Path,required=True)
    return cli


if __name__=='__main__':
    try:
        run(parser().parse_args())
    except Exception as exc:
        sys.exit('P2.4.3 REVIEW: '+str(exc))
