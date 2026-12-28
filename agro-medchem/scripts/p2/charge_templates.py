"""Independent P0 template benchmark. Never promote template coordinates to MD poses."""
from pathlib import Path
import re, shutil
import topology, gaff, gaff230, leap_top, evaluate230, sites230
from mw import require, table, read, save, sha, scratch
from poses import graph, mol2, validate_xyz
from stereo_map import coordinates
from gaussian_io import binary


def templates(job,mols,rows):
    require(job.get('origin')!='confirmed_pose' and 0<len(mols)<=50,'Expected P1.1 template job')
    result={}
    for member,m in zip(job['members'],mols):
        name=member['name']
        require(name not in result and name not in ('','.','..') and not re.search(r'[/\\:]',name),
                'Unsafe or duplicated molecule name')
        mr=[dict(r,atom=r['element']+str(r['member_row']),reference=job['reference'],pose_id='',
                 coordinate_source='P0 template',source_row=r['member_row']) for r in rows if r['molecule']==name]
        g,near=graph(m)
        xyz=coordinates(m)
        validate_xyz(m,xyz)
        result[name]=dict(mol=m,xyz=xyz,rows=mr,names=[r['atom'] for r in mr],graph=g,near=near,
            charge=job['charge'],molecule=name,pose_id='',mirror=member['mapping']['mirror'])
    return result


def prepare(args,poses,job,base,verify):
    with scratch('p23_baseline_') as wd:
        if verify:
            home=args.amber_home or Path(read(base/'forcefield.json')['home'])
            lib,masses,_=gaff230.materialize(home/'dat/leap/parm/gaff2.dat',wd)
        else:
            base.mkdir()
            tool=gaff230.install(args.amber_home,args.sobtop_dir,wd)
            lib,masses=tool['lib'],tool['masses']
            shutil.copyfile(wd/'forcefield.json',base/'forcefield.json')
            exe=binary(args.obabel,['obabel'])
        for member in job['members']:
            name=member['name']
            p=poses[name]
            folder=base/name
            p['source']=folder
            if not verify:
                folder.mkdir()
                shutil.copyfile(args.job/member['template'],folder/'pose.sdf')
                table(folder/'atoms.csv',p['rows'])
                bonds=mol2(p,exe,folder)
                types,_=gaff.sobtop(tool['sob'],folder,p['xyz'],p['names'],bonds)
                gaff230.type_molecule(tool,folder,p,bonds,types)
                gaff230.assemble(tool,folder,'library')
            require(sha(folder/'pose.sdf')==member['sha256'],'Wrong P0 template')
            types=(folder/'raw/types.txt').read_text('ascii').split()
            order,_,atoms,at,entries=topology.read_raw(folder,p,types)
            _,issues,_=topology.audit(p,types,atoms,at,entries,lib)
            require(not issues,'Use a fully covered template to test real charge writing')
            native,log=leap_top.inspect(folder/'leap/library',p,types,lib,masses,entries)
            require(not log['unassigned'] and len(native)==len(entries['impropers']),
                    'Benchmark requires complete GAFF parameter coverage')
            entries=sites230.gromacs_terms(native,entries,native)
            for a in atoms:
                a[7]=format(masses[a[1]],'.6f')
            for t,_ in at:
                t[2]=format(masses[t[0]],'.6f')
            sig=topology.signature(p,atoms,at,entries)
            if name==job['reference']:
                baseline=sig
            require(sig==baseline,'Different template parameters after reference projection')
            rows=[dict(r,itp_row=i,gro_row=i,amber_row=i,sobtop_row=order.index(i)+1,
                       gaff2_type=types[i-1],resp2_e='') for i,r in enumerate(p['rows'],1)]
            dest=wd/name if verify else folder
            if verify:
                dest.mkdir()
            table(dest/'atom-map.csv',rows)
            evaluate230.draft(dest,p,atoms,at,entries,'library')
            title=(dest/'ligand.gro').read_text('utf8').replace('isolated original docking frame','P0 template test only')
            with (dest/'ligand.gro').open('w',encoding='utf8',newline='\n') as f:
                f.write(title)
            if verify:
                require(all(sha(f)==sha(folder/f.name) for f in dest.iterdir()),'Rebuilt template differs')
