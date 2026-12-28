"""GROMACS XVG ordering and two-window temperature drift for restrained stages."""
import re
import numpy as np
from assets_live_md import require


def norm(term):
    return re.sub(r"[^a-z0-9]", "", term.lower())


def xvg(path, keys, require_legend=False):
    """Map by legend instead of assuming the order in the interactive menu."""
    legends = {}
    vals = []
    with path.open(encoding="utf-8", errors="replace") as src:
        for line in src:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("@"):
                m = re.match(r'@\s+s(\d+)\s+legend\s+"(.+?)"', line)
                if m:
                    i = int(m[1])
                    require(i not in legends, "Duplicate XVG legend")
                    legends[i] = norm(m[2])
                continue
            vals.append([float(v) for v in line.split()])
    arr = np.asarray(vals, dtype=float)
    require(arr.ndim == 2 and arr.shape[1] == len(keys) and len(arr) and np.isfinite(arr).all(),
            "Malformed or nonfinite energy data")
    if legends:
        require(set(legends)==set(range(len(keys)-1)), "Missing or extra XVG legend")
        names = [legends[i] for i in range(len(keys)-1)]
        require(sorted(names) == sorted(map(norm, keys[1:])), "Unexpected energy legend or group")
        arr = arr[:, [0]+[1+names.index(norm(k)) for k in keys[1:]]]
    elif require_legend and len(keys) > 2:
        raise ValueError("Cannot confirm energy column order without XVG legends")
    return arr


def temperature_check(stage, values, change):
    """Keep the original endpoint test and report transient intermediate excursions.

    For a restrained NPT handoff, use the two equal duration windows from
    P2.6.3. A flagged first/last block contrast may be transient only if
    both half windows agree and the final three blocks are individually stable.
    """
    require(len(values)>=10 and np.isfinite(values).all(),'Insufficient temperature data')
    n=len(values)//2
    # Exclude a common left boundary on a right-closed grid, as in rules263.
    first,second=np.split(values[-2*n:],2)
    half=float(second.mean()-first.mean())
    means=[float(block.mean()) for block in np.array_split(values,5)]
    ok=abs(float(values.mean())-300)<=2. and abs(half)<=2.
    transient=(abs(change)>2. and ok and stage in ('npt1','npt2') and
               all(abs(x-300)<=2. for x in means[1:]) and max(means[2:])-min(means[2:])<=2.)
    if stage=='nvt' and ok and abs(change)>2.:
        # This is a restrained warm-up handoff, not a claim of final equilibrium.
        # Preserve the five-block warning. Require both original P263 half-window
        # means and each adjacent 20 ps mean to stay in the same 2 K band.
        blocks=np.array([b.mean() for b in np.array_split(values[-2*n:],5)])
        windows=(blocks[:-1]+blocks[1:])*.5
        diff=np.diff(blocks)
        transient=bool(len(values)>=501 and np.all(np.abs(windows-300.)<=2.)
                       and max(abs(first.mean()-300.),abs(second.mean()-300.))<=2.
                       and np.any(diff>0) and np.any(diff<0)
                       and np.sum(np.abs(blocks-300.)>2.)<=1)
    return dict(ok=bool(ok and (abs(change)<=2. or transient)),half_change_K=half,
                transient=bool(transient),block_change_K=float(change),block_means_K=means)
