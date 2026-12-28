"""Periodic spin neighborhoods from final, ion-indexed VASP projections."""
from copy import copy
from dataclasses import dataclass
from itertools import combinations
import math
import textwrap

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrow

from .bonds import read_structure, shell, nearest_distance
from .moments import _read_projection, _selection
from .mag_plot import COLORS, GRAY, INK, _header


@dataclass
class Scene:
    row: object
    atoms: list
    spins: dict
    ratio: str
    points: dict
    links: list
    center: object
    vector: bool


def rotation(axis):
    # VASP spinor components -> Cartesian, Rz(alpha) Ry(beta).
    x, y, z = axis
    a, b = math.atan2(y, x), math.atan2(math.hypot(x, y), z)
    ca, sa, cb, sb = math.cos(a), math.sin(a), math.cos(b), math.sin(b)
    return np.array([[ca*cb, -sa, ca*sb], [sa*cb, ca, sa*sb], [-sb, 0, cb]])


def neighborhood(row, atoms, spins, vector, radius):
    ids = list(spins)
    reciprocal = np.linalg.norm(np.linalg.inv(row.basis), axis=0)

    def within(i, candidates, limit):
        return shell(row, i, candidates, None, limit, reciprocal)

    distances = {i: nearest_distance(row, i, ids, reciprocal) for i in ids}
    counts = []
    for i in ids:
        hits = within(i, ids, radius or distances[i]*1.15)
        dots = [np.dot(spins[i]/np.linalg.norm(spins[i]), spins[j]/np.linalg.norm(spins[j])) for _, j, _, _ in hits
                if np.any(spins[i]) and np.any(spins[j])]
        counts.append((sum(bool(x < -1e-12) for x in dots), len(dots)))
        print(row.name, atoms[i], i+1, spins[i], "μB", "反向/有效", counts[-1],
              "近邻(编号,平移,Å)", [(j+1, t.tolist(), round(d, 6)) for d,j,t,_ in hits])
    a, b = counts[0] if len(set(counts)) == 1 else map(sum, zip(*counts))
    ratio = f"{a}/{b}" if b else "N/A"
    row = copy(row)
    row.xyz = row.xyz % 1
    others = [i for i in range(len(atoms)) if i not in spins]
    d = min(distances.values())
    # A compact coordination polyhedron is useful only if it represents
    # every selected ion. Otherwise keep the actual cell plus a local shell.
    center = None
    for i in sorted(others, key=lambda i: np.linalg.norm((row.xyz[i]-.5) @ row.basis)):
        hits = within(i, ids, 1.14*d)
        if (len(hits) >= 4 and hits[0][0] >= .65*d and
                {j for _,j,_,_ in hits} == set(ids)):
            center = (i, 0, 0, 0)
            points = {(j, *map(int,t)): v for _,j,t,v in hits}
            points[center] = np.zeros(3)
            break
    if center is None:
        points = {(i,0,0,0): p for i,p in enumerate(row.xyz @ row.basis)}
        i = ids[0]
        for _,j,t,v in within(i, ids, distances[i]*1.15):
            points[j,*map(int,t)] = points[i,0,0,0] + v

    links = []
    bridges = {}
    for u,v in combinations([k for k in points if k[0] in spins], 2):
        length = np.linalg.norm(points[u]-points[v])
        if length > 1.15*min(distances[u[0]], distances[v[0]]):
            continue
        mid = (points[u]+points[v])/2
        # Search for an actual intervening atom, never invent a midpoint.
        best = .23*length
        bridge = None
        if others and u[0] not in bridges:
            bridges[u[0]] = within(u[0], others, .84*distances[u[0]])
        for _,j,t,offset in bridges.get(u[0], ()):
            p = points[u]+offset
            err = np.linalg.norm(p-mid)
            if err < best:
                bridge = (j, *map(int,t+u[1:]))
                best, pos = err, p
        if bridge is not None:
            points[bridge] = pos
            links.extend([(u, bridge), (bridge, v)])
        else:
            links.append((u,v))
    print(row.name, "截取中心", center[0]+1 if center else "整胞及首位近邻",
          "展示(编号,平移)", [(k[0]+1,*k[1:]) for k in points], "反向", ratio)
    return Scene(row, atoms, spins, ratio, points, links, center, vector)


def scenes(runs, elements=None, sites=None, radius=None, structure=read_structure,
           projection=_read_projection):
    if radius is not None and not 0 < radius < math.inf:
        raise ValueError("--spin-radius 需要正有限值 (Å)")
    result = []
    for name, path in runs.items():
        try:
            r, values, fields = projection(name, path)
            row = structure(name, path)
            if (r.elements, r.counts) != (row.elements, row.counts):
                raise ValueError("结构和投影位点顺序冲突")
            atoms = [s for s,n in zip(r.elements,r.counts) for _ in range(n)]
            vector = len(values) == 3
            rot = rotation(fields["SAXIS"]) if vector else None
            spins = {i: rot @ [values[a][i+1] for a in "xyz"] if vector else values["x"][i+1]
                     for i in range(len(atoms))}
            if elements is None and sites is None:
                strength = {i: np.linalg.norm(v) for i,v in spins.items()}
                peak = max(strength.values())
                keep = {atoms[i] for i,x in strength.items() if x >= .1*peak}
                print(name, "自动选择峰值≥全局最大值10%的元素", sorted(keep))
                spins = {i:v for i,v in spins.items() if atoms[i] in keep}
            else:
                spins = {i-1:spins[i-1] for i in _selection(atoms, elements, sites)}
            print(name, r.source, row.source, *r.notes, *row.notes, fields)
            result.append(neighborhood(row, atoms, spins, vector, radius))
        except (ValueError, IndexError, OSError, EOFError) as exc:
            raise ValueError(f"{name} {path} {exc}") from exc
    return result


def view(s, azimuth, tilt):
    a, _, c = s.row.basis
    up = c/np.linalg.norm(c)
    side = np.cross(up,a)
    side /= np.linalg.norm(side)
    front = np.cross(side,up)
    # Shared orthographic view in the lattice frame.
    right = math.cos(azimuth)*front + math.sin(azimuth)*side
    vertical = math.cos(tilt)*up + math.sin(tilt)*np.cross(up,right)
    axes = np.stack([right, vertical]).T
    xy = {k:v@axes for k,v in s.points.items()}
    x = np.array(list(xy.values()))
    mid = (x.min(0)+x.max(0))/2
    return axes, {k:v-mid for k,v in xy.items()}, np.ptp(x,axis=0)


def layout(data):
    # Try the same camera for all panels. Avoid coincident projections and
    # spins nearly parallel to the line of sight. Keep a common Å scale.
    best = -1
    for angle in ((.318, .348), (.71, .49), (-.56, .73), (1.12, -.29), (.21, -.68)):
        views = [view(s, *angle) for s in data]
        scale = 164/max(1e-10, max(max(v[2]) for v in views))
        score = 1.
        for scene, (axes, xy, _) in zip(data, views):
            coords = np.array(list(xy.values()))*scale
            for i, key in enumerate(xy):
                if key[0] not in scene.spins:
                    continue
                delta = coords-coords[i]
                delta[i] = np.inf
                score = min(score, np.linalg.norm(delta, axis=1).min()/14)
                m = scene.spins[key[0]]
                if scene.vector and np.any(m):
                    score = min(score, np.linalg.norm(m@axes)/np.linalg.norm(m)/.55)
        if score > best:
            best = score
            chosen = views, scale
        if best >= 1:
            break
    if best < .45:
        print("警告：投影密集或磁矩接近视线，请结合逐位点日志核实，或用 --sites 缩小范围")
    return *chosen, max(.23, best)


def figure(data, paper, cn, page=None):
    n = len(data)
    cols = math.ceil(math.sqrt(n))
    rows = math.ceil(n/cols)
    unit = (180/25.4*72/792 if cols > 1 else 85/25.4*72/427) if paper else 1.
    views, scale, marker = layout(data)
    labels = [textwrap.fill(s.row.name, 20) for s in data]
    extra = max(t.count("\n") for t in labels)*17
    w = 365*cols+62
    hpanel = 260+extra
    colors = {}
    sizes = {}
    keys = {}
    for panel,s in enumerate(data):
        for k in s.points:
            i = k[0]
            symbol = s.atoms[i]
            if i in s.spins:
                m = s.spins[i]
                sign = "0" if not np.any(m) else "3D" if s.vector else "+" if m>0 else "−"
                key = f"{symbol} ({sign})"
                colors[key] = {"+":"#BC4936","−":"#236CAA","0":GRAY,"3D":"#008475"}[sign]
                sizes[key] = 11
            else:
                key = symbol
                if key not in colors:
                    palette = ["#E3A12C","#8795AA","#48A9A6","#9261AD","#AD7A52"]
                    colors[key] = "#8795AA" if k == s.center else palette[sum(size == 6 for size in sizes.values())%5]
                sizes[key] = 17 if k == s.center else 6
            keys[panel,k] = key
    order = sorted(colors, key=lambda k: (sizes[k]!=11,sizes[k], k))
    nc = min(len(order), max(1,int((w-36)/105)))
    top = (24 if paper else 144)+math.ceil(len(order)/nc)*25
    vectors = any(s.vector for s in data)
    cluster = all(s.center for s in data)
    selected = sorted({s.atoms[i] for s in data for i in s.spins})
    shapes = {el: "osD^vph<>X"[i % 10] for i, el in enumerate(selected)}
    title = ("末步结构中的 " + "、".join(selected) + " 自旋排列" if cn else "Final spin arrangements")
    if all(s.row.relaxed for s in data):
        title = title.replace("末步", "弛豫")
    if len(title)>25:
        title = "末步结构中的自旋排列"
    if cn:
        note = ("周期展开，截取中心原子、周围自旋及桥接原子。" if cluster else "周期展开，显示局部配位或晶胞及首位近邻。")
        if cluster:
            descriptions = set()
            for scene in data:
                count = sum(k[0] in scene.spins for k in scene.points)
                center = scene.atoms[scene.center[0]]
                bridges = len(scene.points)-count-1
                descriptions.add(f"周期展开，截取 {count} 个自旋位点、{bridges} 个桥接原子和中心 {center}。")
            if len(descriptions) == 1:
                note = descriptions.pop()
        note += ("3D 箭头为单位磁矩投影，点积为负计反向。" if vectors else "箭头仅表示共线正负，不表示易轴或大小。")
        note += "反向比例按周期近邻统计。"
    else:
        note = ("Periodic coordination clusters. " if cluster else "Periodic neighborhoods. ")
        note += ("3D: projected unit spins. Opposed: negative dot product." if vectors else
                 "Arrows show spin sign only. Opposed fractions use periodic neighbors.")
    foot = textwrap.fill(note, int(w/(12 if cn else 7)))
    h = top+hpanel*rows+31+15*foot.count("\n")
    fig = Figure(figsize=(w*unit/72,h*unit/72))
    def label(x,y,t,size,color=INK,**kw):
        fig.text(x/w,1-y/h,t,fontsize=size*unit,color="black" if paper else color,va="center",**kw)
    if not paper:
        header = _header([s.row for s in data]) if all(s.row.formula==data[0].row.formula for s in data) else ""
        label(50,43,header,min(11,(w-145)/max(1,len(header))*1.6),COLORS["G-AFM"],weight="bold")
        if page:
            label(w-44,39,page,10.5,GRAY,ha="right")
        label(50,110,title,min(22,(w-80)/len(title)),weight="bold")
    for j,key in enumerate(order):
        x = w/2+(j%nc-(nc-1)/2)*min(110,(w-24)/nc)
        y = top-15-25*(math.ceil(len(order)/nc)-1-j//nc)
        fig.add_artist(Line2D([ (x-21)/w ],[1-y/h],marker=shapes.get(key.split()[0], "o") if "(" in key else "o", ms=9*unit,
                              color=colors[key],transform=fig.transFigure))
        label(x-8,y,key,12,colors[key],weight="bold")
    for j,(s,(axes,xy,_)) in enumerate(zip(data,views)):
        x = 31+(j%cols)*365
        y = top+(j//cols)*hpanel
        label(x+30,y+13+extra/2,labels[j],14,COLORS.get(s.row.name,INK),weight="bold")
        label(x+30,y+34+extra,s.ratio+(" 反向" if cn else " opposed"),11,GRAY)
        ax = fig.add_axes([x/w,1-(y+hpanel-14)/h,365/w,225/h])
        ax.set(xlim=(-182.5,182.5),ylim=(-112.5,112.5))
        ax.set_axis_off()
        for u,v in s.links:
            ax.plot(*(np.array([xy[u],xy[v]])*scale).T,color="#90A4B1",lw=1.8*unit*marker,zorder=0)
        for k,p in xy.items():
            key = keys[j,k]
            pos = p*scale
            color = colors[key]
            if k[0] in s.spins and np.any(m := s.spins[k[0]]):
                direction = m@axes/np.linalg.norm(m) if s.vector else np.array([0,np.sign(m)])
                if np.linalg.norm(direction) > .04:
                    ax.add_patch(FancyArrow(*pos,*(25*marker*direction),width=4*marker,head_width=13*marker,
                                 head_length=marker*min(11,14*np.linalg.norm(direction)),
                                 length_includes_head=True,color=color,lw=0,clip_on=False))
            shape = shapes[s.atoms[k[0]]] if k[0] in s.spins else "o"
            ax.plot(*pos, marker=shape, ls="none", ms=sizes[key]*unit*marker,mec="white",mew=.95*unit*marker,color=color,
                    zorder=4 if k[0] in s.spins else 2)
    label(w/2,h-21-7*foot.count("\n"),foot,10.5,GRAY,ha="center")
    return fig
