"""Two-panel comparison on a single energy scale (eV)."""
from collections import Counter
from dataclasses import dataclass, replace
from pathlib import Path
import re
import sys

import matplotlib as mpl
from matplotlib.figure import Figure
import numpy as np

from .band import Bands, read_band
from .band_plot import _bands, _title, available_fonts
from .dos import Dos, _edges, _expand, numbers, read_dos


def _poscar(path):
    with path.open(encoding="utf-8-sig") as f:
        def fields():
            return re.split("[!#]", f.readline())[0].split()

        f.readline()
        scale = np.array(fields(), float)
        raw = np.array([fields()[:3] for _ in range(3)], float)
        if scale.size == 1 and scale[0] < 0:
            scale = np.cbrt(-scale / abs(np.linalg.det(raw)))
        if scale.size not in (1, 3) or np.any(scale <= 0):
            raise ValueError(f"{path} 缩放无效")
        cell = raw * scale
        elements = fields()
        if not elements or elements[0].isdigit():
            raise ValueError(f"{path} 缺元素名，无法核对结构")
        sites = _expand(elements, list(map(int, fields())))
        mode = fields()[0].lower()
        if mode.startswith("s"):
            mode = fields()[0].lower()
        xyz = np.array([fields()[:3] for _ in sites], float)
        if mode.startswith(("c", "k")):
            xyz = xyz * scale @ np.linalg.inv(cell)
        elif not mode.startswith("d"):
            raise ValueError(f"{path} 坐标系无法识别")
        return cell, sites, xyz


def _match(left, right):
    a, labels, x = left
    b, other, y = right
    if b.shape != (3, 3) or not np.allclose(a, b, atol=1e-5, rtol=0):
        raise ValueError("两侧晶格不一致，需同一晶胞和基矢（容差 1e-5 Å）")
    if not labels or Counter(labels) != Counter(other):
        raise ValueError(f"元素或原子数不同：{Counter(labels)} / {Counter(other)}")
    if x.shape != (len(labels), 3) or y.shape != x.shape:
        raise ValueError("结构坐标数与原子数不符")
    # Bucket by species, allowing permutations and periodic images.
    unused = {}
    for i, el in enumerate(other):
        unused.setdefault(el, set()).add(i)
    for el, point in zip(labels, x):
        indices = list(unused[el])
        delta = y[indices] - point
        dist = np.linalg.norm((delta - np.rint(delta)) @ a, axis=1)
        best = dist.argmin()
        if not dist[best] <= 1e-4:
            raise ValueError(f"{el} 周期位点偏差 {dist[best]:g} Å，超过 1e-4 Å")
        unused[el].remove(indices[best])


def _incar(folder):
    path = folder / "INCAR"
    if not path.exists():
        return {}
    lines = path.read_text(encoding="utf-8-sig", errors="replace").splitlines()
    return {k.strip().upper(): v.strip() for line in lines
            for item in re.split("[!#]", line)[0].split(";") if "=" in item
            for k, v in [item.split("=", 1)]}


def _method(b, d):
    def normalize(value):
        result = []
        for token in value.upper().split():
            try:
                result.append(round(float(token.replace("D", "E")), 8))
            except ValueError:
                result.append({"TRUE": "T", "FALSE": "F"}.get(token.strip("."), token))
        return result

    keys = "GGA METAGGA LSORBIT LNONCOLLINEAR LHFCALC AEXX HFSCREEN LDAU LDAUTYPE LDAUL LDAUU LDAUJ LUSE_VDW PARAM1 PARAM2 AGGAC"
    if b and d:
        # Compare switches even when one INCAR relies on the default.
        for key in ("LSORBIT", "LNONCOLLINEAR", "LHFCALC", "LDAU"):
            if key in b or key in d:
                b.setdefault(key, "F")
                d.setdefault(key, "F")
    checked = []
    for key in keys.split():
        if key in b and key in d:
            if normalize(b[key]) != normalize(d[key]):
                raise ValueError(f"计算方法冲突，{key} 为 {b[key]} / {d[key]}，请核对计算目录")
            checked.append(key)
    return ", ".join(checked) or "无共同方法字段"


def _check_inputs(folder, path, band, dos, meta, structure, xml=None, compare_spins=False):
    base = _poscar(folder/"POSCAR")
    if xml:
        ne, ions = xml["nelect"], len(xml["sites"])
    else:
        with (folder/"EIGENVAL").open() as f:
            header = [f.readline() for _ in range(6)]
        ne, ions = float(header[5].split()[0]), int(header[0].split()[0])
    if ions != len(base[1]) or meta.get("ions", len(base[1])) != len(base[1]):
        raise ValueError("EIGENVAL 或 DOSCAR 原子数与能带结构不一致")
    if abs(meta.get("nelect", ne)-ne) > 1e-5:
        raise ValueError(f"电子数不同，能带 {ne}，DOS {meta['nelect']}")
    if band.energy.shape[0] != dos.channels and not compare_spins:
        raise ValueError(f"自旋通道不一致，能带 {band.energy.shape[0]}，DOS {dos.channels}")
    node = meta.get("geometry")
    sites = meta.get("sites")
    if sites and Counter(sites) != Counter(base[1]):
        raise ValueError("XML 元素或数量与能带结构不符")
    origin = "XML 同一步"
    if node is not None:
        def rows(query):
            return np.array([numbers(v.text or "") for v in node.findall(query)])
        cell = rows("crystal/varray[@name='basis']/v")
        coords = rows("varray[@name='positions']/v")
        if sites:
            _match(base, (cell, sites, coords))
    if structure or node is None or not sites:
        pos = Path(structure) if structure else path.with_name("POSCAR")
        if not structure and not pos.exists():
            pos = path.with_name("CONTCAR")
        if not pos.is_file():
            raise ValueError(f"缺 DOS 结构 {pos}，请用 --structure 指定同次计算结构")
        other = _poscar(pos)
        _match(base, other)
        if node is not None and not sites:
            _match(base, (cell, other[1], coords))
        origin = str(pos)
    method = _method(xml["params"] if xml else _incar(folder), meta.get("params") or _incar(path.parent))
    return f"结构一致（{origin}），路径 {band.energy.shape[0]} / DOS {dos.channels} 通道，已比较 {method}。请另核实赝势、磁序及未记录参数。"


@dataclass
class Combo:
    band: Bands
    dos: Dos
    y: np.ndarray
    limits: tuple
    reference: str
    band_edges: tuple | None
    dos_edges: tuple | None
    report: str
    params: dict | None = None
    nelect: float | None = None


def read_combo(band_dir, dos_dir, *, reference="vbm", dos_vbm=None, dos_shift=None,
               window=None, structure=None, quad=False, compare_spins=False):
    folder, path = Path(band_dir), Path(dos_dir)
    if path.is_dir():
        path /= "vasprun.xml" if (path/"vasprun.xml").is_file() else "DOSCAR"
    xml = None
    if quad and not (folder/"EIGENVAL").exists():
        from .quad import xml_band
        b, xml = xml_band(folder)
    else:
        b = read_band(folder, lookup_fermi=False)
    meta = {}
    d = read_dos(path, _meta=meta, combined=quad,
                 structure=structure if quad and path.name == "DOSCAR" else None)
    if quad and (d.density is None or not d.orbitals):
        raise ValueError("四联图需要同次计算的总 DOS 和轨道投影")
    if quad and b.energy.shape[0] != d.channels:
        if not compare_spins:
            raise ValueError("自旋通道不一致，请核实磁矩与占据后用 --compare-spins 分开展示")
        if b.energy.shape[0] == 2 and not np.allclose(b.occupation[0], b.occupation[1]):
            raise ValueError("路径两自旋占据不一致，不能与单通道网格比较")
    try:
        check = _check_inputs(folder, path, b, d, meta, structure, xml, quad and compare_spins)
    except (IndexError, np.linalg.LinAlgError) as exc:
        raise ValueError("请检查结构的晶格、元素和坐标是否完整") from exc
    eig = meta.get("eig")
    if eig is not None:
        groups = eig.findall("array/set/set")
        if groups and len(groups) != d.channels:
            raise ValueError("XML 占据态与总 DOS 通道数不同，不能确定带边")
    edges, reason = _edges(d.energy, d.density, d.fermi, eig, 0,
                           occupations_only=True)
    if reference not in ("vbm", "fermi") or not all(
            np.isfinite(v) for v in (dos_shift, dos_vbm) if v is not None):
        raise ValueError("参考需为 vbm 或 fermi，偏移和带边须有限")
    if dos_vbm is not None and dos_shift is not None:
        raise ValueError("--dos-shift 与 --dos-vbm 不能同时使用")
    if dos_vbm is not None and edges and abs(dos_vbm-edges[0]) > 1e-4:
        raise ValueError(f"--dos-vbm 与 XML 占据态 VBM {edges[0]} 冲突")
    if dos_shift is None:
        if b.vbm is None:
            raise ValueError("路径无可靠 VBM，请用 --dos-shift 提供独立标定偏移并指定 --reference fermi")
        if dos_vbm is None:
            if not edges:
                raise ValueError(f"无法按 VBM 对齐（{reason}），网格估计和两次 EF 不足以标定。"
                                 "即使指定 --reference fermi 也需核实的 --dos-vbm 或 --dos-shift (eV)")
            dos_vbm = edges[0]
        dos_shift = b.vbm - dos_vbm
        mode = f"相对 VBM 对齐，DOS VBM {dos_vbm:g} eV"
    else:
        mode = "外部标定 --dos-shift"
    if reference == "fermi":
        if d.fermi is None:
            raise ValueError("缺 DOS 同步 EF，无法使用 --reference fermi")
        zero = d.fermi + dos_shift
    elif b.vbm is None:
        raise ValueError("路径无可靠 VBM，请指定 --reference fermi")
    else:
        zero = b.vbm
    y = d.energy + dos_shift - zero
    rel = b.energy - zero
    de = tuple(np.array(edges) + dos_shift - zero) if edges else None
    markers = [0.]
    if de:
        markers.extend(de)
    be = (b.vbm-zero, b.cbm-zero) if b.gap is not None else None
    if be:
        markers.extend(be)
    if window is None:
        # Trim empty margins on sparse inputs without truncating either panel.
        lower = min(y[0], rel.min(), *markers)
        upper = max(y[-1], rel.max(), *markers)
        pad = .05 * (upper-lower)
        lo = max(min(-10, min(markers)-1), lower-pad)
        hi = min(max(8, max(markers)+1), upper+pad)
    else:
        lo, hi = window
    if not np.isfinite([lo, hi]).all() or lo >= hi:
        raise ValueError("共享能窗需要两个递增有限数值")
    if y[-1] <= lo or y[0] >= hi or rel.max() < lo or rel.min() > hi:
        raise ValueError(f"能窗与数据无交集，DOS {y[0]:g} 至 {y[-1]:g}，能带 {rel.min():g} 至 {rel.max():g} eV")
    split = b.splitting
    if split is not None:
        visible = ((rel >= lo) & (rel <= hi)).any(axis=0)
        split = abs(rel[0]-rel[1])[visible].max(initial=0.)
    band = replace(b, relative=rel, window=(lo, hi), splitting=split,
                   energy_range=(rel.min(), rel.max()))
    report = [str(folder/("vasprun.xml" if xml else "EIGENVAL")), str(path), check, mode,
              f"DOS 加 {dos_shift:+.8f} eV；两侧再减 {zero:.8f} eV ({reference})",
              f"路径 {len(b.x)} 点，{b.energy.shape[-1]} 条带/通道，DOS {len(y)} 点，{reason}"]
    if be:
        report.append(f"路径 VBM/CBM {b.vbm} / {b.cbm} eV，带隙 {b.gap:.6f} eV")
    if d.fermi is not None:
        report.append(f"DOS EF {d.fermi:.8f} eV")
    if edges:
        report.append(f"DOS VBM/CBM {edges[0]} / {edges[1]} eV，带隙 {edges[1]-edges[0]:.6f} eV")
    if min(markers) < lo or max(markers) > hi:
        report.append("警告：零点或带边在窗口外")
    if lo < y[0] or hi > y[-1]:
        report.append(f"DOS 仅覆盖 {y[0]:g} 至 {y[-1]:g} eV，不外推")
    params = meta.get("params") or _incar(path.parent)
    if quad and b.energy.shape[0] != d.channels:
        if b.energy.shape[0] != 2 or d.channels != 1:
            raise ValueError("不同通道仅支持等占据双自旋路径与单通道 DOS 的比较")
        report.append(f"分开展示通道，路径最大自旋差 {b.spin_max.max():.6g} eV，DOS 不拆分")
    return Combo(band, d, y, (lo, hi), reference, be, de, "\n".join(report),
                 params, meta.get("nelect"))


def figure(c, paper, cn):
    b, d = c.band, c.dos
    lo, hi = c.limits
    width = max(6.7 if paper else 10, len(b.labels)*(.39 if paper else .6))
    fig = Figure(figsize=(width, 3.55 if paper else 5.65))
    grid = fig.add_gridspec(1, 2, width_ratios=(2.25, 1), wspace=.045,
                            top=.89 if paper else .82, left=.095, right=.976, bottom=.15)
    a = fig.add_subplot(grid[0])
    r = fig.add_subplot(grid[1], sharey=a)
    r.tick_params(labelleft=False)
    for ax in (a, r):
        ax.tick_params(direction="in" if paper else "out", labelsize=8 if paper else 10)
        for spine in ax.spines.values():
            spine.set_linewidth(1 if paper else .85)
    _bands(a, b, c.limits, .64 if paper else 1.05, paper=paper)
    if paper:
        gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
        a.imshow(gradient, aspect="auto", extent=(*a.get_xlim(), lo, hi))
    if (lo, hi) == (-10, 8):
        a.set_yticks(range(-10, 9, 2))
    ref = "VBM" if c.reference == "vbm" else "F,DOS"
    a.set_ylabel(r"$E-E_{\mathrm{"+ref+r"}}$ (eV)", size=11 if paper else 13)
    r.set_xlabel("DOS (states/eV)", size=10 if paper else 12)
    mask = (c.y >= lo) & (c.y <= hi)
    peak = 0.
    for i, col in enumerate(d.density.T):
        x = -col if i else col
        color = "#555555" if paper else ("#2563A8", "#D34B40")[i]
        peak = max(peak, abs(x[mask]).max(initial=0), *abs(np.interp([lo, hi], c.y, x)))
        r.plot(x, c.y, color=color, lw=.68 if paper else 1.1)
        r.fill_betweenx(c.y, 0, x, color=color, alpha=.38 if paper else .18)
    limit = (peak or 1)*1.08
    r.set_xlim(-limit if d.channels == 2 or (d.density < 0).any() else 0, limit)
    r.locator_params(axis="x", nbins=4)
    r.axvline(0, color="#666666", lw=.6)
    title = ("能带", "总态密度") if cn else ("Bands", "Total DOS")
    for i, (ax, edges) in enumerate(((a, c.band_edges), (r, c.dos_edges))):
        heading = title[i]
        if edges:
            v, h = edges
            heading += f"   $E_g$ = {h-v:.3g} eV"
            if not paper:
                ax.axhspan(v, h, color="#FFF3B0", zorder=0)
            for edge in edges:
                ax.axhline(edge, color="#B22222" if paper else "#967B32", lw=.8, ls="--")
            if i == 0:
                colors = ["#C52626", "#C52626" if paper else "#21953D"]
                ax.scatter(b.x[[b.iv, b.ic]], edges, c=colors, marker="*",
                           s=38 if paper else 80, zorder=5)
                if lo <= v < h <= hi and (h-v)/(hi-lo) > .085:
                    ax.annotate("", (.5, h), (.5, v), xycoords=("axes fraction", "data"),
                                arrowprops=dict(arrowstyle="<->", lw=1, color="#B22222"))
        if c.reference == "fermi" or edges is None or abs(edges[0]) > 1e-7:
            ax.axhline(0, ls="--", color="#7733AA", lw=1)
        ax.set_ylim(lo, hi)
        ax.set_title(heading, size=9 if paper else 12, pad=7, weight="bold")
    if b.splitting is not None and b.splitting >= 1e-4:
        first = len(b.ticks)-1
        a.legend([a.lines[first], a.lines[first+b.energy.shape[-1]]], ["↑", "↓"],
                 fontsize=8 if paper else 10, ncol=2, loc="upper right", framealpha=.9)
    if not paper:
        heading = _title(b, not cn) if "$" not in b.system else ""
        fig.suptitle(heading or ("能带与总态密度" if cn else "Bands and total DOS"),
                     size=14, y=.966)
    if d.channels == 2:
        for pos, label, color in ((.02, "↓", "#D34B40"), (.98, "↑", "#2563A8")):
            r.text(pos, .98, label, transform=r.transAxes, va="top",
                   ha="left" if pos < .5 else "right", color="black" if paper else color,
                   size=10 if paper else 14, bbox=dict(fc="white", ec="none", pad=.2))
    return fig


def render_combo(pair, output, style, spectrum=None):
    dest = Path(output)
    fmt = dest.suffix[1:].lower()
    if fmt not in ("pdf", "png"):
        raise ValueError("请指定 PNG 或 PDF 输出文件")
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else (cjk or "DejaVu Sans"),
                         "pdf.fonttype": 42, "mathtext.fontset": "stix" if paper else "dejavusans"}):
        if spectrum is None:
            fig = figure(pair, paper, not paper and bool(cjk))
        else:
            from .quad import quad_figure
            fig = quad_figure(pair, spectrum, paper, not paper and bool(cjk))
        with dest.open("xb") as stream:
            fig.savefig(stream, format=fmt, dpi=300, bbox_inches="tight" if spectrum is None else None, pad_inches=.12)
