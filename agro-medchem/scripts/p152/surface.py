"""Multiwfn function 12 (surface quadrature), function 5 (VMD volumes)."""
import math
import re
import shutil
import numpy as np
from mw import require, sha, save, table
from multiwfn_io import cube_check
from stereo_map import permutation

FACTORS={'kcal/mol':627.5094740631,'eV':27.211386245988,'a.u.':1.}
BOHR=.529177210903


def span(low,high,limits=None):
    require(np.isfinite([low,high]).all() and low<high,'Invalid ESP limits')
    if limits is not None:
        a,b=limits
        require(np.isfinite(limits).all() and a<=low and high<=b,'Fixed limits clip the ESP surface')
        require(not a<0<b or math.isclose(-a,b),'Use symmetric cross-zero limits to keep white at zero')
        return [a,b]
    extent=max(abs(low),abs(high)) if low<0<high else high-low
    step=10.**math.floor(math.log10(extent))/2
    if low<0<high:
        bound=math.ceil(extent/step)*step
        return [-bound,bound]
    return [math.floor(low/step)*step,math.ceil(high/step)*step]


def extrema(path,xyz,mapping,unit):
    result=[]
    kind=None
    counts={}
    inv=np.argsort(permutation(mapping))
    for line in path.read_text().splitlines():
        head=re.search(r'Number of surface (minima|maxima):\s+(\d+)',line)
        if head:
            kind=head[1][:3]
            counts[kind]=int(head[2])
        cols=line.replace('*',' ').split()
        if not cols or not cols[0].isdigit():
            continue
        require(kind and len(cols)==7,'Unrecognized surfanalysis.txt')
        num,au,ev,kcal,x,y,z=map(float,cols)
        require(np.isfinite([au,ev,kcal,x,y,z]).all() and abs(au*FACTORS['kcal/mol']-kcal)<.0002
                and abs(au*FACTORS['eV']-ev)<.00002,'Invalid ESP or inconsistent units')
        dist=np.linalg.norm(xyz-[x,y,z],axis=1)
        i=int(np.argmin(dist))
        result.append(dict(kind=kind,local_id=int(num),is_global=False,
                           value={'a.u.':au,'eV':ev,'kcal/mol':kcal}[unit],unit=unit,
                           x_A=x,y_A=y,z_A=z,au=au,eV=ev,kcal_mol=kcal,
                           nearest_file_row=i+1,nearest_reference_row=int(inv[i])+1,distance_A=float(dist[i])))
    for k,op in [('min',min),('max',max)]:
        group=[r for r in result if r['kind']==k]
        require(group and len(group)==counts[k],'Missing or incomplete local extrema')
        op(group,key=lambda x:x['value'])['is_global']=True
    return result


def histogram(log,bins,unit,limits):
    """Use Multiwfn's triangle areas. Vertices are not equal-area samples."""
    header=re.search(r'Begin\s+End\s+Center\s+Area\s+%',log)
    area=re.search(r'Overall surface area:.*?\(\s*([\d.]+)\s+Angstrom',log)
    require(header and area,'No Multiwfn surface histogram')
    rows=[]
    for l in log[header.end():].splitlines():
        c=l.split()
        if c and c[0]=='Sum:':
            total,percent=map(float,c[1:3])
            break
        if len(c)==5:
            rows.append(list(map(float,c)))
    else:
        raise ValueError('Missing histogram total')
    arr=np.array(rows)
    require(len(rows)==bins and np.isfinite(arr).all() and np.all(arr[:,3:]>=0) and total>0
            and abs(total-float(area[1]))<=.001 and abs(percent-100)<.002
            and abs(arr[:,3].sum()-total)<=bins*.00006+.0002
            and abs(arr[:,4].sum()-100)<=bins*.00006+.0002,'Surface area or bin count mismatch')
    edges=np.linspace(*limits,bins+1)
    factor=FACTORS['kcal/mol']/FACTORS[unit]
    require(np.max(np.abs(arr[:,:2]-np.array([edges[:-1],edges[1:]]).T*factor))<.0002,
            'Histogram limits differ from selected color scale')
    out=[dict(lower=edges[i],upper=edges[i+1],center=(edges[i]+edges[i+1])/2,unit=unit,
              area_A2=a,area_percent=b) for i,(_,_,_,a,b) in enumerate(rows)]
    return out,float(area[1])


def scaled_cube(src,dst,unit):
    with src.open() as f,dst.open('x',newline='\n') as g:
        g.write('Surface ESP in '+unit+' (native totesp.cub is in a.u.)\n')
        f.readline()
        g.write(f.readline())
        head=f.readline()
        g.write(head)
        for _ in range(3+int(head.split()[0])):
            g.write(f.readline())
        for line in f:
            g.write(' '.join(f'{float(t)*FACTORS[unit]:.8E}' for t in line.split())+'\n')


def area_intervals(limits, unit, bins, fixed):
    if bins is not None:
        return limits, bins
    if unit!='kcal/mol':
        return limits, 24
    a,b=limits
    if not fixed:
        a=5*math.floor(a/5)
        b=5*math.ceil(b/5)
        if b-a<20:
            if a<0<b:
                a,b=-10,10
            elif b<=0:
                a=b-20
            else:
                b=a+20
    # An explicit display range must not be silently changed.
    n=round((b-a)/5)
    if 4<=n<=300 and all(abs(x-5*round(x/5))<1.e-8 for x in (a,b)):
        return [a,b],n
    if fixed:
        return limits,24
    raise ValueError('ESP span exceeds 300 intervals. Specify --bins for a different grid.')


def analyze_surface(engine,source,mol,folder,label,args):
    file,xyz,mapping=source
    unit=args.unit
    bins=args.bins
    require((bins is None or 4<=bins<=300) and .05<=args.spacing<=.35,'Use 4..300 bins and 0.05..0.35 bohr spacing')
    folder.mkdir(parents=True)
    start=f'12\n3\n{args.spacing:.6f}\n0\n'
    end='-1\n-1\nq\n'
    files=['mol.pdb','vtx.pdb','vtx.txt','surfanalysis.txt','surfanalysis.pdb','extrema.pqr','vtx.pqr']
    log=engine.run(file,folder/'surface',start+'1\n2\n5\nmol.pdb\n6\n7\n8\n'+end,files)
    require(re.search(r'Electron density, iso:\s+0\.00100\b',log) and
            re.search(r'Spacing of grid points for generating molecular surface:\s+'+
                      re.escape(f'{args.spacing:.6f}'),log),'Unexpected surface definition')
    for f in files:
        shutil.move(str(folder/'surface'/f),str(folder/f))
    rows=extrema(folder/'surfanalysis.txt',xyz,mapping,unit)
    table(folder/'extrema.csv',rows)
    ends={r['kind']:r for r in rows if r['is_global']}
    table(folder/'global-extrema.csv',[ends['min'],ends['max']])
    vtx=np.loadtxt(folder/'vtx.txt',skiprows=1,ndmin=2)
    with (folder/'vtx.txt').open() as f:
        count=int(f.readline())
    require(vtx.shape==(count,6) and np.isfinite(vtx).all(),'Invalid surface point table')
    pdb=np.array([[float(l[i:i+8]) for i in (30,38,46)] for l in
                  (folder/'vtx.pdb').read_text().splitlines() if l.startswith(('ATOM','HETATM'))])
    require(pdb.shape==vtx[:,:3].shape and np.allclose(pdb,vtx[:,:3]*BOHR,atol=.0006,rtol=0),
            'Point order/coordinates do not match vtx.pdb')
    values=vtx[:,{'a.u.':3,'eV':4,'kcal/mol':5}[unit]]
    np.savetxt(folder/'point-values.txt',values,fmt='%.11g')
    limits=span(min(ends['min']['value'],float(min(values))),max(ends['max']['value'],float(max(values))),
                args.limits)
    limits,bins=area_intervals(limits,unit,bins,bool(args.limits))
    a,b=[v*FACTORS['kcal/mol']/FACTORS[unit] for v in limits]
    menu=start+f'9\nall\n{a:.10f},{b:.10f}\n{bins}\n3\n'+end
    histlog=engine.run(file,folder/'area',menu,[])
    hist,total=histogram(histlog,bins,unit,limits)
    area=re.search(r'Overall surface area:.*?\(\s*([\d.]+)\s+Angstrom',log)
    require(area and abs(float(area[1])-total)<.001,'Quantitative surfaces differ')
    table(folder/'histogram.csv',hist)
    grid={'low':1,'medium':2,'high':3}[args.grid]
    # Both fields must use exactly the same quality setting and cube axes.
    menu=f'5\n1\n{grid}\n2\n0\n5\n12\n{grid}\n2\n0\nq\n'
    cubes=['density.cub','totesp.cub']
    volume_log=engine.run(file,folder/'volumes',menu,cubes,['-ESPrhoiso','0.001'])
    require(re.search(r'around isosurface of electron density of\s+0\.00100+\b',volume_log),
            'Surface-only grid domain not confirmed by Multiwfn')
    for f in cubes:
        shutil.move(str(folder/'volumes'/f),str(folder/f))
    grids=[cube_check(folder/f,mol,xyz,mapping) for f in cubes]
    require(grids[0]==grids[1],'Cube dimensions or axes disagree')
    scaled_cube(folder/'totesp.cub',folder/'ESP.cub',unit)
    require(cube_check(folder/'ESP.cub',mol,xyz,mapping)==grids[0],'Scaled ESP grid mismatch')
    result=dict(label=label,file=str(file),source_sha256=sha(file),reference_to_file=mapping['row_map'],
                quantity='surface electrostatic potential',unit=unit,scale_from_au=FACTORS[unit],
                density_iso_au=.001,spacing_bohr=args.spacing,grid=grids[0],
                domain='near 0.001 a.u. density surface only',point_count=count,area_A2=total,bins=bins,
                limits=limits,scale='fixed' if args.limits else 'automatic',**ends)
    from plots import plot
    plot(folder,result,hist,args.vmd,args.render)
    save(folder/'esp.json',result)
    print(label,ends['min']['value'],ends['max']['value'],unit,limits,'area',total,flush=True)
    return result
