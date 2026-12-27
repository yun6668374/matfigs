"""Absorption, path bands, total and orbital DOS on separate physical axes."""
import gzip
from pathlib import Path
import xml.etree.ElementTree as ET

from matplotlib.figure import Figure
import numpy as np

from .band import _analyse, _path
from .band_plot import _bands
from .combo import _incar, _match, _method, _poscar
from .dos import _atom_rows, numbers
from .optics import read_optics


def _metadata(stream, base, block=None):
    # Only keep the selected direct calculation children, never projected eigenvalues.
    stack, sites, params = [], [], {}
    step = count = 0
    optical_step = None
    selected = last_dos = ne = None
    coords = geometry = eig = None
    for event, node in ET.iterparse(stream, events=("start", "end")):
        tag = node.tag
        if event == "start":
            stack.append(tag)
            if tag == "calculation":
                step += 1
                geometry = eig = None
            continue
        name = node.get("name")
        if tag == "incar":
            params = {i.get("name"): (i.text or "").strip() for i in node}
        if tag == "i" and name == "NELECT":
            ne = float(node.text)
        if tag == "array" and name == "atoms":
            sites = [r.get("element", "") for r in _atom_rows(node)]
        if tag == "varray" and name == "kpointlist":
            coords = np.array([numbers(v.text) for v in node])
        if tag == "dielectricfunction":
            count += 1
            if count == block and "calculation" in stack:
                optical_step = step
        if stack[-2:] == ["calculation", "dos"]:
            last_dos = step
        if stack[-2:] == ["calculation", "structure"]:
            geometry = node
        if stack[-2:] == ["calculation", "eigenvalues"]:
            eig = node
        if tag == "calculation" and ((block is None and eig is not None) or
                                     (step == optical_step)):
            selected = step, geometry, eig
        if not (set(stack) & {"incar", "atominfo", "kpoints", "structure"} or
                (block is None and stack[1:3] == ["calculation", "eigenvalues"])):
            node.clear()
        stack.pop()
    if selected is None or selected[1] is None or not sites:
        raise ValueError("XML 缺对应计算步骤的结构或元素，无法验证面板来源")
    step, geometry, eig = selected

    def vectors(query):
        return np.array([numbers(v.text) for v in geometry.findall(query)])

    _match(base, (vectors("crystal/varray[@name='basis']/v"), sites,
                  vectors("varray[@name='positions']/v")))
    return dict(step=step, last_dos=last_dos, nelect=ne, sites=sites, params=params,
                eig=eig, coords=coords)


def xml_band(folder):
    route = _path(folder)
    try:
        with (folder/"vasprun.xml").open("rb") as f:
            meta = _metadata(f, _poscar(folder/"POSCAR"))
        k = meta["coords"]
        if k is None or k.shape != route[1][:, :3].shape or not np.allclose(
                k, route[1][:, :3], atol=1e-7, rtol=1e-7):
            raise ValueError("XML k 点或顺序与 KPOINTS 不匹配")
        eig = meta["eig"]
        fields = [v.text.strip() for v in eig.findall("array/field")]
        ix = [fields.index(key) for key in ("eigene", "occ")]
        rows = np.array([[[numbers(r.text) for r in point.findall("r")]
                          for point in spin.findall("set")]
                         for spin in eig.findall("array/set/set")])
        if (rows.ndim != 4 or len(rows) not in (1, 2) or rows.shape[1] != len(k)
                or rows.shape[2] < 2 or meta["nelect"] is None):
            raise ValueError("XML 本征值维度或电子数不完整")
        raw = np.concatenate([rows[..., i].transpose(1, 2, 0) for i in ix], axis=-1)
        return _analyse(folder, None, False, route, raw, meta["nelect"], ""), meta
    except (ET.ParseError, KeyError, AttributeError, TypeError) as exc:
        raise ValueError(f"路径 XML 数据不完整：{exc}") from exc


def absorption(pair, folder, dos, source=None, block=None, components=None):
    dos = Path(dos)
    if dos.is_dir():
        dos /= "vasprun.xml" if (dos/"vasprun.xml").exists() else "DOSCAR"
    path = Path(source) if source else dos
    if path.is_dir():
        path = next((path/(name+ext) for name in ("vasprun.xml", "OUTCAR")
                     for ext in ("", ".gz") if (path/(name+ext)).is_file()), path)
    if not source and path.name == "DOSCAR":
        raise ValueError("DOSCAR 无动态介电谱，请用 --optics 指定同体系光学文件")
    spectrum = read_optics(path, block, components)
    base = _poscar(folder/"POSCAR")
    with path.open("rb") as raw:
        stream = gzip.open(raw) if raw.peek(2).startswith(b"\x1f\x8b") else raw
        if stream.peek(1).lstrip(b"\xef\xbb\xbf \r\n\t").startswith(b"<"):
            meta = _metadata(stream, base, block or 1)
            if path.samefile(dos) and meta["step"] != meta["last_dos"]:
                raise ValueError("介电响应与 DOS 不在同一计算步骤")
            if (pair.nelect is not None and meta["nelect"] is not None and
                    abs(pair.nelect - meta["nelect"]) > 1e-5):
                raise ValueError("光学与 DOS 电子数不符")
            params = meta["params"]
        else:
            # OUTCAR needs a companion static structure.
            _match(base, _poscar(path.with_name("POSCAR")))
            params = _incar(path.parent)
    _method(_incar(folder), params.copy())
    print("光学结构一致，方法核查", _method((pair.params or {}).copy(), params))
    return spectrum



def quad_figure(c, spectrum, paper, cn):
    b, d = c.band, c.dos
    n = len(d.orbitals)
    width = max(180/25.4 if paper else 12, n*(1.82 if paper else 2.7),
                len(b.labels)*(.49 if paper else .76))
    fs, lw = (8, .8) if paper else (11, 1.5)
    fig = Figure(figsize=(width, 138/25.4 if paper else 8.3))
    grid = fig.add_gridspec(2, 2, left=.091, right=.968, bottom=.095 if paper else .116,
                            top=.915 if paper else .82, hspace=.47, wspace=.27)
    a, band, total = [fig.add_subplot(grid[i]) for i in range(3)]
    sub = grid[3].subgridspec(1, n, wspace=.13)
    orbit = [fig.add_subplot(sub[i], sharey=band) for i in range(n)]
    blue = "#183B61"
    for ax in fig.axes:
        ax.tick_params(labelsize=fs, direction="in" if paper else "out", pad=3)
        for spine in ax.spines.values():
            spine.set_linewidth(1 if paper else .8)
            if not paper:
                spine.set_color("#637C92")
        if not paper:
            ax.set_axisbelow(True)
            ax.grid(color="#DFE8EF", lw=.65)
    def legend(ax, cols):
        ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.005), ncol=cols,
                  fontsize=fs-1, frameon=False, handlelength=1.4, columnspacing=1,
                  borderaxespad=0, handletextpad=.35)
    label = dict(size=fs+1, weight="bold" if paper else "normal")
    ref = "VBM" if c.reference == "vbm" else "F,DOS"
    energy = r"$E-E_{\mathrm{" + ref + r"}}$ (eV)"
    for (k, v), col in zip(spectrum.alpha.items(), ("blue" if paper else "#00899C", "#8E3695", "#CE512A")):
        a.plot(spectrum.energy, v, color=col, lw=lw, label=k)
    a.set_xlabel("光子能量 (eV)" if cn else "Photon energy (eV)", **label)
    a.set_ylabel(r"$\alpha$ (cm$^{-1}$)", **label)
    a.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4), useMathText=True)
    a.yaxis.get_offset_text().set_size(fs)
    a.margins(x=.015)
    legend(a, 3)
    _bands(band, b, c.limits, .62 if paper else 1.05, paper)
    if paper and len(b.labels) > 8:
        band.tick_params(axis="x", labelsize=7)
    band.set_ylabel(energy, **label)
    orbit[0].set_ylabel(energy, **label)
    total.set_xlabel(energy, **label)
    total.set_ylabel("DOS (states/eV)", **label)
    total.set_xlim(c.limits)
    lo, hi = c.limits
    for ax in [band, *orbit]:
        ax.axhline(0, ls="--", lw=.7, color="#333333")
    if d.channels == 2:
        total.text(.98, .93, "↑", ha="right", transform=total.transAxes, size=fs+1)
        total.text(.98, .04, "↓", ha="right", transform=total.transAxes, size=fs+1)
    total.axvline(0, ls="--", lw=.7, color="#333333")
    if not paper:
        if c.dos_edges:
            total.axvspan(*c.dos_edges, color="#FFF2BF", zorder=0)
            for ax in orbit:
                ax.axhspan(*c.dos_edges, color="#FFF2BF", zorder=0)
        if d.fermi is not None:
            ef = d.fermi + (c.y[0] - d.energy[0])
            if lo <= ef <= hi:
                total.axvline(ef, color="#6A28B8", ls="--", lw=1.2)
                for ax in orbit:
                    ax.axhline(ef, color="#6A28B8", ls="--", lw=1.2)
    if c.band_edges:
        v, h = c.band_edges
        if lo <= v < h <= hi:
            if paper:
                grad = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
                band.imshow(grad, aspect="auto", extent=(*band.get_xlim(), lo, hi))
            else:
                band.axhspan(v, h, color="#FFF4C6", zorder=0)
            for edge in (v, h):
                band.axhline(edge, color="#D32A26", ls="--", lw=.75)
            if h-v > .14*(hi-lo):
                band.annotate("", (.22, h), (.22, v), xycoords=("axes fraction", "data"),
                              arrowprops=dict(arrowstyle="<->", color="#D32A26", lw=1))
                band.text(.28, (h+v)/2, f"$E_g$ = {h-v:.3f} eV",
                          transform=band.get_yaxis_transform(), va="center", size=fs+1)
    if c.band_edges and (c.band_edges[1]-c.band_edges[0] <= .14*(hi-lo)
                         or c.band_edges[0] < lo or c.band_edges[1] > hi):
        band.set_title(f"$E_g$ = {b.gap:.3g} eV", loc="right", size=fs)
    if b.energy.shape[0] == 2:
        from matplotlib.lines import Line2D
        band.legend([Line2D([], [], ls=ls, color="black" if paper else "#2B6CB0")
                     for ls in ("-", "--")], ["自旋向上", "自旋向下"] if cn else ["Spin up", "Spin down"], ncol=2,
                    loc="lower center", bbox_to_anchor=(.36, 1), fontsize=fs-1, frameon=False)
    mask = (c.y >= lo) & (c.y <= hi)
    def curve(ax, values, name, color, vertical=False, fill=False):
        peak = 0.
        for i, column in enumerate(values.T):
            x = -column if i else column
            peak = max(peak, abs(x[mask]).max(initial=0), *abs(np.interp([lo, hi], c.y, x)))
            if fill:
                (ax.fill_betweenx if vertical else ax.fill_between)(c.y, 0, x, color=color,
                                                                   alpha=.32, linewidth=0)
            ax.plot(*((x, c.y) if vertical else (c.y, x)), color=color, lw=lw*.87,
                    label=None if i else name)
        return peak
    def limits(peak):
        top = (peak or 1)*1.08
        return (-top if d.channels == 2 or (d.density < 0).any() else -.025*top), top
    palette = ["#823EAC", "#1359C3", "#00884D", "#C13237", "#BD6A00", "#038C99"]
    peak = curve(total, d.density, "总态" if cn else "Total", "#727B84", fill=True)
    if n > len(palette):
        from matplotlib import colormaps
        palette = colormaps["turbo"](np.linspace(.04, .95, n))
    for j, (el, values) in enumerate(d.projected.items()):
        peak = max(peak, curve(total, values, el, palette[j % len(palette)]))
    total.set_ylim(limits(peak))
    total.axhline(0, color="#555555", lw=.55)
    legend(total, n+1)
    colors = dict(s="#D90070", p="#008C42", d="#144CEA", f="#AB5B00")
    seen = {}
    for j, (ax, (el, groups)) in enumerate(zip(orbit, d.orbitals.items())):
        peak = curve(ax, d.projected[el], "投影和" if cn else "Sum", "#808080", True, True)
        for key, values in groups.items():
            peak = max(peak, curve(ax, values, key, colors.get(key, "#792F92"), True))
        ax.set_xlim(limits(peak))
        ax.axvline(0, color="#555555", lw=.55)
        ax.locator_params(axis="x", nbins=3, prune="both")
        ax.tick_params(labelleft=j == 0)
        ax.set_title(el, fontsize=fs+1, weight="bold", pad=3)
        handles, labels = ax.get_legend_handles_labels()
        seen.update(zip(labels, handles))
    box = grid[3].get_position(fig)
    fig.legend(seen.values(), seen.keys(), loc="lower center", frameon=False,
               bbox_to_anchor=(box.x0+box.width/2, box.y1+.031), ncol=len(seen),
               columnspacing=1, handletextpad=.35, handlelength=1.3, fontsize=fs-1)
    fig.text(box.x0+box.width/2, box.y0-.056, "PDOS (states/eV)", ha="center", **label)
    headings = (["光吸收", "能带", "总态与元素投影", "轨道投影"] if cn else
                ["Absorption", "Bands", "Total and element DOS", "Orbital DOS"])
    for j, ax in enumerate([a, band, total, orbit[0]]):
        pos = ax.get_position()
        if paper:
            fig.text(pos.x0-.071, pos.y1+.024, f"({chr(97+j)})", size=14, weight="bold")
        else:
            fig.text(pos.x0, pos.y1+.052, f"({chr(97+j)})  {headings[j]}", size=13, weight="bold", color=blue)
    if not paper:
        fig.text(.5, .95, "光吸收、能带与态密度" if cn else "Absorption, bands and density of states",
                 size=19, color=blue, weight="bold", ha="center")
        from collections import Counter
        counts = Counter(d.sites)
        composition = "  ".join(el + (str(num) if num > 1 else "") for el, num in counts.items())
        subtitle = f"{composition}    ·    NEDOS = {len(c.y)}"
        if d.fermi is not None and lo <= ef <= hi:
            subtitle += ("    ·    紫色虚线 " if cn else "    ·    Purple dashed line ") + (
                rf"$E_{{\mathrm{{F,DOS}}}}-E_{{\mathrm{{{ref}}}}}$ = {ef:+.3f} eV"
                if c.reference == "vbm" else r"$E_{\mathrm{F,DOS}}$ = 0 eV")
        fig.text(.5, .9, subtitle, size=11, color="#526375", ha="center")
        note = (f"路径 {len(b.x)} 点 · {len(b.energy)} 通道     DOS {len(c.y)} 点 · {d.channels} 通道"
                if cn else f"Path: {len(b.x)} points / {len(b.energy)} channels     DOS: {len(c.y)} points / {d.channels} channels")
        fig.text(.052, .025, note, color=blue, size=11)
        if c.dos_edges:
            fig.text(.967, .025, ("网格带隙" if cn else "Mesh gap") +
                     f"  {c.dos_edges[1]-c.dos_edges[0]:.3f} eV", ha="right", size=11, color=blue)
    return fig
