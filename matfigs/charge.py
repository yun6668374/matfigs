"""Total electron density on a periodic crystallographic plane."""
import math
import sys
from itertools import product

import numpy as np

from .mag import _open
from .volume import lattice, determinant, vector


def read(path, *, groups=False, structure_only=False):
    if path.is_dir():
        path = path / ("CHGCAR.gz" if not (path/"CHGCAR").exists() and
                       (path/"CHGCAR.gz").exists() else "CHGCAR")
    with _open(path) as f:
        a, scale = lattice(f)
        volume = determinant(a)
        fields = f.readline().partition("!")[0].split()
        names = [] if fields[0].isdigit() else fields
        if names:
            fields = f.readline().partition("!")[0].split()
        counts = list(map(int, fields))
        if min(counts) < 0 or not sum(counts) or names and len(names) != len(counts):
            raise ValueError("CHGCAR 元素与原子数不匹配")
        mode = f.readline().strip().lower()
        if mode.startswith("s"):
            mode = f.readline().strip().lower()
        if not mode.startswith(("d", "c", "k")):
            raise ValueError("缺少 Direct / Cartesian 坐标模式")
        coords = np.array([vector(f.readline()) for _ in range(sum(counts))])
        if coords.shape != (sum(counts), 3) or not np.isfinite(coords).all():
            raise ValueError("CHGCAR 原子坐标不完整")
        if not mode.startswith("d"):
            coords = coords * scale @ np.linalg.inv(a)
        atoms = []
        if names:
            atoms = list(zip(np.repeat(names, counts), coords % 1))
        else:
            if groups:
                atoms = list(zip([""]*sum(counts), coords % 1))
            else:
                print("缺少元素名，省略原子标注", file=sys.stderr)
        if structure_only:
            return a, atoms, None, counts
        shape = tuple(map(int, next((s for s in f if s.strip()), "").split()))
        if len(shape) != 3 or min(shape) < 1:
            raise ValueError(f"需要三维 CHGCAR 网格，收到 {shape}")
        size = math.prod(shape)
        # Stop at the first block, before PAW augmentation and magnetization.
        if path.suffix != '.gz' and size > path.stat().st_size:
            raise ValueError(f'CHGCAR 文件不足以容纳网格 {shape}')
        data = np.empty(size)
        pos = 0
        while pos < size:
            lines = f.readlines(262144)
            if not lines:
                raise ValueError(f"CHGCAR 总密度截断 {pos}/{size}")
            words = "".join(lines).replace("D", "E").replace("d", "e").split()
            chunk = words[:size-pos]
            data[pos:pos+len(chunk)] = chunk
            pos += len(chunk)
        if not np.isfinite(data).all():
            raise ValueError("总密度含非有限值")
        data /= volume
        result = a, atoms, data.reshape(shape, order="F")
        return (*result, counts) if groups else result


def sample(rho, frac):
    q = frac * rho.shape
    base = np.floor(q).astype(np.int64)
    d = q - base
    result = 0.
    for corner in product((0, 1), repeat=3):
        indices = (base + corner) % rho.shape
        weight = np.where(corner, d, 1-d).prod(axis=-1)
        result += weight * rho[tuple(np.moveaxis(indices, -1, 0))]
    return result


def directions(hkl):
    h, k, l = hkl
    if not any(hkl):
        raise ValueError("晶面指数不能全为零")
    if not h and not k:
        return [1,0,0], [0,1,0]
    # Extended Euclid gives a primitive pair spanning the integer kernel.
    r, s, x, y = h, k, 1, 0
    while s:
        q = r // s
        r, s, x, y = s, r-q*s, y, x-q*y
    t = l // math.gcd(r, l)
    b = (r-h*x)//k if k else 0
    return [k//r, -h//r, 0], [-x*t, -b*t, r//math.gcd(r,l)]


def section(a, atoms, rho, hkl, center, u, v, repeat, tol):
    default = directions(hkl)
    if u is None and v is None:
        u, v = default
    if u is None or v is None or np.any(np.array([u,v]) @ hkl):
        raise ValueError("需同时指定晶面内的 --u 和 --v，方向与 hkl 点积应为零")
    if min(repeat) <= 0 or tol < 0 or not np.isfinite([*repeat, *center, tol]).all():
        raise ValueError("周期须为正，标注距离非负，参数须有限")
    U, V = np.array([u,v], float) * np.array(repeat)[:,None]
    normal = np.cross(U @ a, V @ a)
    if not np.any(np.cross(U, V)):
        raise ValueError("面内方向不能共线或为零")
    normal /= np.linalg.norm(normal)
    width, height = np.linalg.norm([U @ a, V @ a], axis=1)
    if max(np.linalg.norm(vec*rho.shape) for vec in (U,V)) > 800:
        print('切片采样上限为每边 2400，细节可能欠采样', file=sys.stderr)
    nx, ny = [max(128, min(2400, math.ceil(3*np.linalg.norm(vec*rho.shape))))
              for vec in (U,V)]
    z = np.empty((ny,nx))
    xx = ((np.arange(nx)+.5)/nx-.5)[:,None]*U
    for start in range(0, ny, 32):
        yy = ((np.arange(start, min(start+32,ny))+.5)/ny-.5)[:,None,None]*V
        z[start:start+32] = sample(rho, center + xx + yy)
    # Transform periodic images to panel coordinates and signed distance in Å.
    frame = np.array([U, V, normal @ np.linalg.inv(a)])
    inverse = np.linalg.inv(frame)
    span = np.array([.5,.5,tol]) @ abs(frame)
    labels = []
    for name, pos in atoms:
        delta = pos - center
        ranges = [range(math.ceil(-w-p-1e-10), math.floor(w-p+1e-10)+1)
                  for w,p in zip(span, delta)]
        for shift in product(*ranges):
            x, y, dist = (delta + shift) @ inverse
            if abs(dist) <= tol+1e-10 and max(abs(x),abs(y)) < .5-1e-10:
                labels.append((x+.5,y+.5,name))
    return width, height, z, labels


def run(args, style):
    from .bader import annotate, summarize
    a, atoms, rho, counts = read(args.source, groups=True)
    atoms, charges = annotate(args, a, atoms, counts, rho.mean()*determinant(a))
    bars = summarize(atoms, charges) if getattr(args, "with_bars", False) else None
    if not atoms[0][0]:
        print("缺少元素名，省略原子标注", file=sys.stderr)
        atoms = []
    sites = [(i,p) for i,(_,p) in enumerate(atoms)]
    u, v = args.u, args.v
    if u is None and v is None:
        u, v = directions(args.hkl)
    w, h, z, labels = section(a, sites, rho, args.hkl, args.center, u, v,
                              args.repeat, args.tol)
    cosine = np.dot(u @ a, v @ a)*math.prod(args.repeat)/(w*h)
    angle = math.acos(np.clip(cosine,-1,1))
    lo, hi = args.range or (min(0., z.min()), z.max())
    if args.range is None and lo == hi:
        hi = lo + 1
    if not np.isfinite([lo,hi]).all() or hi <= lo:
        raise ValueError("--range 需要有限递增色限")
    volume = determinant(a)
    print(f"CHGCAR {rho.shape}  V={volume:.8f} Å³  N={rho.mean()*volume:.8f}")
    print(f"hkl={args.hkl} center={args.center} u={u} v={v} repeat={args.repeat}")
    print(f"{w:.6f} × {h:.6f} Å  {math.degrees(angle):.6f}°  tol={args.tol} Å")
    print(f"切片 {z.shape}  {z.min():.8g} … {z.max():.8g} e/Å³  色限 {lo:g} … {hi:g}")
    if z.min() < lo or z.max() > hi:
        print(f"色限外饱和显示 低 {np.mean(z<lo):.3%} 高 {np.mean(z>hi):.3%}", file=sys.stderr)
    if args.check:
        return
    draw(args, style, atoms, charges, w, h, angle, z, labels, lo, hi, bars)
    print(f"{style} → {args.output}")


def draw(args, style, atoms, charges, w, h, angle, z, labels, lo, hi, bars=None):
    from matplotlib.figure import Figure
    from matplotlib.colors import LinearSegmentedColormap
    from matplotlib.transforms import Affine2D
    from matplotlib.ticker import MaxNLocator

    paper = style == "paper"
    dx, dy = h*math.cos(angle), h*math.sin(angle)
    width = w + abs(dx)
    extent = (3.65 if paper else 6) if bars else (4.5 if paper else 8.16)
    unit = extent/max(width, dy)
    W, H = width*unit, dy*unit
    left = .98 if paper else 1.43
    bottom = (.43 if charges is not None else .13) if paper else .68
    bottom += max(0, 1.5-H)/2
    fw, fh = left+W+.19, bottom+H+.46+max(0, 1.5-H)/2
    if bars:
        from .bader import bar_layout, figure
        bw, bh = bar_layout(bars[0], style)[:2]
        gap = .22 if paper else .36
        bottom += max(0, bh-fh)/2
        fh = max(fh, bh)
        canvas = Figure(figsize=(fw+gap+bw, fh))
        fig, right = canvas.subfigures(1, 2, width_ratios=[fw, gap+bw], wspace=0)
    else:
        canvas = fig = Figure(figsize=(fw,fh))
    ax = fig.add_axes([left/fw,bottom/fh,W/fw,H/fh])
    tr = Affine2D.from_values(w,0,dx,dy,max(0,-dx),0)
    cmap = LinearSegmentedColormap.from_list("density", [
        "#0821CF","#0089FF","#00FFDF","#31FF37","#EAFF00","#FF7B00","#F60000"], N=1024)
    im = ax.imshow(z, origin="lower", extent=(0,1,0,1), transform=tr+ax.transData,
                   interpolation="bilinear", cmap=cmap, vmin=lo, vmax=hi)
    ax.set(xlim=(0,width), ylim=(0,dy))
    ax.set_axis_off()
    bar = min(max(H*.84, 1.5), 4 if paper else 7)
    cax = fig.add_axes([.21/fw,(bottom+(H-bar)/2)/fh,(.14 if paper else .265)/fw,bar/fh])
    cb = fig.colorbar(im, cax=cax)
    cb.locator = MaxNLocator(nbins=min(6,max(2,int(bar*2))), steps=[1,2,2.5,5,10])
    cb.update_ticks()
    cb.outline.set_linewidth(.7)
    cax.tick_params(direction="in" if paper else "out", length=3 if paper else 4,
                    labelsize=8 if paper else 12)
    cax.set_title("e/Å³", fontsize=9 if paper else 13, pad=9)
    size = 8 if paper else 14
    used = []
    small = 6 if paper else 10
    if bars:
        size, small = (7, 5.5) if paper else (11, 8)
    half = size*.55 if charges is None else size
    for x,y,i in labels:
        name = atoms[i][0]
        value = "" if charges is None else f"{charges[i]:+.3f}"
        px,py = tr.transform((x,y))*unit*72
        radius = max(size*max(.55,len(name)*.36), len(value)*small*.38)
        if (min(px,W*72-px) < radius or min(py,H*72-py) < half or
                any(abs(px-i)<radius+r and abs(py-j)<2*half for i,j,r in used)):
            continue
        used.append((px,py,radius))
        for text, offset, font in [(name, .43*size if value else 0, size),
                                   (value, -.57*size, small)]:
            if text:
                ax.annotate(text, (x,y), xycoords=tr+ax.transData,
                            xytext=(0,offset), textcoords="offset points",
                            annotation_clip=False, ha="center", va="center",
                            fontsize=font, weight="bold")
    print(f"元素标注 {len(used)}/{len(labels)}（边缘或重叠时省略）")
    caption = "Bader net charge (e)" if charges is not None and used else ""
    if paper and caption:
        fig.text(.5, (bottom-.24 if bars else .19)/fh, caption, ha="center", va="center", fontsize=8)
    if not paper:
        indices = " ".join(str(i) if i>=0 else r"\overline{%d}" % -i for i in args.hkl)
        from collections import Counter
        counts = Counter(name for name, _ in atoms)
        factor = math.gcd(*counts.values()) if counts else 1
        formula = "".join(str(name) + (f"$_{{{n//factor}}}$" if n > factor else "")
                          for name,n in counts.items())
        if len(formula) > 40 or W < 2 or (bars and len(formula) > max(10, W*5-8)):
            formula = ""
        title = f"{formula}   $({indices})$"
        if caption:
            title += ("   |   " if W >= 3.5 else "\n") + caption
        fig.text((left+W/2)/fw if W >= 3.5 else .5,(bottom-.34 if bars else .34)/fh,title,
                 ha="center",va="center",fontsize=12,color="#172E42")
    if bars:
        figure(*bars, style, panel=right, full_height=fh, gap=gap)
    with args.output.open("xb") as stream:
        canvas.savefig(stream, format=args.output.suffix[1:].lower(),dpi=320)
