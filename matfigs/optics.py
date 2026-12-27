"""VASP absorption and reflectance from Cartesian dielectric components."""
from dataclasses import dataclass
import gzip
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

import matplotlib as mpl
from matplotlib.figure import Figure
import numpy as np

from .band_plot import available_fonts

# Exact SI constants converted to eV cm.
HBAR_C = 6.62607015e-34 * 299792458 * 100 / (2*np.pi * 1.602176634e-19)


@dataclass
class Spectrum:
    source: str
    energy: np.ndarray
    epsilon: dict
    alpha: dict

    @property
    def values(self):
        return self.alpha


@dataclass
class Reflectance:
    source: str
    energy: np.ndarray
    epsilon: dict
    values: dict
    conditions: str
    labels: dict


def _table(fields, rows):
    names = [s.strip().lower() for s, _ in fields]
    for name, (_, unit) in zip(names, fields):
        if unit and unit.lower() != ("ev" if name == "energy" else "1"):
            raise ValueError(f"不支持字段单位 {unit}，需要 eV 和相对介电函数")
    if len(set(names)) != len(names) or "energy" not in names:
        raise ValueError(f"介电列缺 energy 或重复：{names}")
    if any(k != "energy" and not re.fullmatch("[xyz]{2}", k) for k in names):
        raise ValueError(f"需要 eV 和无量纲介电张量列：{names}")
    try:
        values = np.array([[float(v) for v in row.upper().replace("D", "E").split()]
                           for row in rows])
    except ValueError as exc:
        raise ValueError(f"介电数据列残缺或数值错误，期望 {names}") from exc
    if values.shape != (len(rows), len(names)) or len(rows) < 2 or not np.isfinite(values).all():
        raise ValueError(f"需要至少两行有限介电数据，实际 {values.shape}，期望 {names}")
    cols = dict(zip(names, values.T))
    energy = cols.pop("energy")
    if energy.min() < 0 or np.any(np.diff(energy) <= 0):
        raise ValueError("光子能量必须为非负递增 eV，请检查重复点、顺序和精度")
    return energy, cols


def _xml(stream):
    inside = False
    for event, node in ET.iterparse(stream, events=("start", "end")):
        if event == "start":
            if node.tag == "dielectricfunction":
                inside = True
            continue
        if node.tag == "dielectricfunction":
            parts = {}
            for key in ("real", "imag"):
                arrays = node.findall(key + "/array")
                if len(arrays) != 1 or len(arrays[0].findall("set")) != 1:
                    continue
                arr = arrays[0]
                fields = [(f.text or "", f.get("unit", "")) for f in arr.findall("field")]
                parts[key] = (fields, [r.text or "" for r in arr.findall("set/r")])
            yield node.get("comment") or "未标名", parts
            inside = False
        if not inside:
            node.clear()


def _outcar(stream):
    parts, labels = {}, []
    lines = iter(stream)
    for raw in lines:
        title = raw.decode(errors="replace").strip().upper()
        match = re.search(r"\b(IMAGINARY|REAL)\b.*DIELECTRIC FUNCTION", title)
        if not match or "INVERSE" in title:
            continue
        key = "imag" if match[1] == "IMAGINARY" else "real"
        if key in parts:
            raise ValueError("OUTCAR 介电实部与虚部未成对，请核对计算段")
        labels.append(title)
        if len(labels) == 2:
            kinds = {v for label in labels for v in ("DENSITY-DENSITY", "CURRENT-CURRENT",
                                                     "VELOCITY-VELOCITY") if v in label}
            if len(kinds) > 1:
                raise ValueError(f"介电实虚部响应类型不匹配：{labels}")
        header = next(lines, b"").decode(errors="replace").lower().split()
        if len(header) > 1 and header[1] in ("(ev)", "[ev]", "ev"):
            header.pop(1)
        rows = []
        for line in lines:
            s = line.strip()
            if not s or not s.strip(b"- "):
                if rows:
                    break
                continue
            rows.append(s.decode(errors="replace"))
        parts[key] = [(h, "") for h in header], rows
        if len(parts) == 2:
            yield " / ".join(labels), parts
            parts, labels = {}, []
    if parts:
        yield labels[0], parts


def _dielectric(source, block):
    path = Path(source)
    if path.is_dir():
        files = [path / (name + ext) for name in ("vasprun.xml", "OUTCAR")
                 for ext in ("", ".gz") if (path / (name + ext)).is_file()]
        if not files:
            raise ValueError("目录缺少 vasprun.xml 或 OUTCAR，请指定动态介电函数文件")
        path = files[0]
    labels, chosen = [], None
    try:
        with path.open("rb") as raw:
            compressed = raw.peek(2).startswith(b"\x1f\x8b")
            with gzip.open(raw) if compressed else raw as stream:
                while stream.peek(1) and not stream.peek(1).strip():
                    stream.read(len(stream.peek(1)))
                xml = stream.peek(1).lstrip(b"\xef\xbb\xbf \r\n\t").startswith(b"<")
                for title, parts in (_xml if xml else _outcar)(stream):
                    labels.append(f"{len(labels)+1} {title}")
                    if len(labels) == (1 if block is None else block):
                        chosen = parts
    except (ET.ParseError, EOFError) as exc:
        raise ValueError(f"{path} 截断或格式错误：{exc}") from exc
    if not labels:
        raise ValueError(f"{path} 无动态介电实部和虚部，请明确指定含光谱的文件")
    if chosen is None or (block is None and len(labels) > 1):
        raise ValueError("请用 --block 指定一组介电响应：" + "；".join(labels))
    if not chosen.get("real") or not chosen.get("imag"):
        raise ValueError("所选响应需要各一组 real 和 imag 动态介电张量")
    energy, real = _table(*chosen["real"])
    grid, imag = _table(*chosen["imag"])
    if not np.array_equal(energy, grid):
        raise ValueError(f"实虚部能量网格不一致（{len(energy)} / {len(grid)} 点），请提供同一网格")
    epsilon = {k: real[k] + 1j*imag[k] for k in real if k in imag}
    available = [k for k in ("xx", "yy", "zz") if k in epsilon]
    if real.keys() != imag.keys():
        print("警告：省略实虚部不齐的分量", sorted(real.keys() ^ imag.keys()), file=sys.stderr)
    return f"{path}  #{labels[(block or 1)-1]}", energy, epsilon, available


def _select(components, available):
    keys = components or available
    if not keys or not set(keys) <= set(available) or len(set(keys)) != len(keys):
        raise ValueError(f"请选不重复且实虚部齐全的对角分量，可用 {available}")
    return keys


def read_optics(source, block=None, components=None):
    name, energy, epsilon, available = _dielectric(source, block)
    keys = _select(components, available)
    alpha = {}
    for k in keys:
        alpha[k] = 2 * energy * np.sqrt(epsilon[k]).imag / HBAR_C
        if not np.isfinite(alpha[k]).all():
            raise ValueError(f"{k} 吸收系数溢出，请检查单位")
        if np.any(alpha[k] < 0):
            print(f"警告：{k} 存在负吸收，请检查虚部符号、响应类型和数值误差", file=sys.stderr)
    return Spectrum(name, energy, epsilon, alpha)


def read_reflectance(source, block=None, components=None, *, normal, n0, angle, plane_axis=None):
    """Single interface, diagonal dielectric model, passive half-space."""
    if normal not in ("x", "y", "z") or n0 is None or not np.isfinite(n0) or n0 <= 0:
        raise ValueError("反射谱需指定 --normal x/y/z 和入射介质有限正折射率 --n0")
    if angle is None or not 0 <= angle < 90:
        raise ValueError("请指定相对法线的 --angle（度），范围 [0, 90)")
    if angle and plane_axis not in set("xyz") - {normal}:
        raise ValueError("斜入射需用 --plane-axis 指定入射面内与法向垂直的切向轴")
    if not angle and plane_axis is not None:
        raise ValueError("正入射请省略 --plane-axis，直接选横向电场分量")
    name, energy, eps, available = _dielectric(source, block)
    nk = normal * 2
    keys = _select(components, [k for k in available if k != nk])
    conditions = f"n0 = {n0:.9g}   θ = {angle:.9g}°   N = {normal}"
    if angle:
        conditions += f"   plane {plane_axis}{normal}"
    coupled = [k for k in eps if k[0] != k[1] and np.any(eps[k])]
    if coupled:
        print("警告：对角近似忽略非零耦合", *coupled, file=sys.stderr)
    values, labels = {}, {}
    theta = np.deg2rad(angle)
    c = np.cos(theta)
    for k in keys:
        p = angle and k[0] == plane_axis
        if p and nk not in available:
            raise ValueError(f"p 偏振还需 {nk} 实虚部，或用 --components 单选可用 s 分量")
        for required in ([k, nk] if p else [k]):
            if np.any(eps[required].imag < 0):
                raise ValueError(f"{required} 虚部为负，无法确认被动介质，请核对响应和符号")
        labels[k] = (f"p ({k}, {nk})" if p else f"s ({k})") if angle else k
        with np.errstate(all="ignore"):
            u2 = np.square(n0 * np.sin(theta))
            if p:
                # Tangential E/H impedance, outgoing branch with positive real part.
                z = np.sqrt((1 - u2 / eps[nk]) / eps[k])
                a, b = n0*z, c
            else:
                a, b = n0*c, np.sqrt(eps[k] - u2)
            r = np.abs((a-b)/(a+b))**2
        if not np.isfinite(r).all() or np.any(r > 1 + 1e-12):
            raise ValueError(f"{k} 反射率非有限或越界，请检查零介电值、入射条件及数值尺度")
        values[k] = np.minimum(r, 1.)
    return Reflectance(name, energy, eps, values, conditions, labels)


def figure(data, paper, cn):
    x = data.energy
    reflection = isinstance(data, Reflectance)
    peak = 0 if reflection else max(abs(y).max() for y in data.values.values())
    power = int(np.floor(np.log10(peak))) if peak and not .01 <= peak < 10000 else 0
    unit = (rf"10^{{{power}}}\," if power else "") + r"\mathrm{cm}^{-1}"
    fig = Figure(figsize=(85/25.4, 2.62) if paper else (11, 6.45))
    ax = fig.add_axes([.2, .2, .75, .66] if paper else [.135, .2, .81, .50])
    colors = ("#0000ff", "#883893", "#007c60") if paper else ("#008475", "#3563AD", "#C46026")
    for i, (key, values) in enumerate(data.values.items()):
        ax.plot(x, values / 10.**power, ("-", "--", "-.")[i], color=colors[i],
                lw=.9 if paper else 2.1, label=data.labels[key] if reflection else key,
                marker="o" if len(x) <= 24 else None, ms=3 if paper else 7, mec="white", mew=.5)
    ax.margins(x=.015, y=.07)
    ink = "black" if paper else "#182F46"
    label = dict(size=9 if paper else 12, color=ink, weight="bold" if paper else "normal")
    ax.set_xlabel("光子能量（eV）" if cn else "Photon energy (eV)", **label)
    if reflection:
        ax.set_ylabel("反射率 R（无量纲）" if cn else "Reflectance R (1)", **label)
        high = max(v.max() for v in data.values.values())
        scale = high or 1
        ax.set_ylim(-.035*scale, 1.06*scale)
        conditions = data.conditions.replace("n0", "$n_0$")
        if paper:
            fig.text(.54, .978, "Diagonal model    " + conditions, ha="center", va="top", size=6.6)
        else:
            fig.text(.945, .825, conditions.replace("plane", "入射面") if cn else conditions, ha="right", color=ink, size=13)
    else:
        ax.set_ylabel(("吸收系数" if cn else "Absorption") + r"  $\alpha$ ($" + unit + "$)", **label)
    ax.locator_params(nbins=5 if paper else 8)
    ax.ticklabel_format(useOffset=False)
    ax.tick_params(labelsize=7 if paper else 11)
    ax.legend(loc="lower center" if paper else "lower right",
              bbox_to_anchor=(.5, 1) if paper else (1, 1.02), ncol=3, frameon=False,
              fontsize=7 if paper else 11, borderaxespad=0, columnspacing=1.3)
    if paper:
        ax.tick_params(direction="in", top=True, right=True, length=3)
        ax.spines[:].set_linewidth(1)
        gradient = np.linspace([255, 255, 246], [255, 245, 138], 256)[:, None, :]/255
        ax.imshow(gradient, aspect="auto", extent=(*ax.get_xlim(), *ax.get_ylim()), zorder=-1)
    else:
        muted = "#506579"
        ax.spines[:].set_visible(False)
        ax.spines["bottom"].set_visible(True)
        ax.spines["bottom"].set_color("#CBD8E2")
        ax.tick_params(length=0, colors=muted, pad=7)
        ax.grid(axis="y", color="#DCE5EA", lw=.7)
        ax.set_axisbelow(True)
        fig.text(.065, .925, "VASP    /    OPTICS", color=colors[0], weight="bold", size=11)
        title = ("光反射谱" if cn else "Optical reflectance") if reflection else (
            "光吸收谱" if cn else "Optical absorption")
        fig.text(.065, .815, title, color=ink, weight="bold", size=22)
        fig.text(.945, .925, f"{len(x):,} " + ("个能量点" if cn else "energy points"),
                 ha="right", color=muted, size=10.5)
        if reflection:
            note = ("单界面 · 介电张量对角近似 · N 表示表面法向，入射角相对法线测量。" if cn else
                    "Single interface, diagonal approximation. N is the surface normal. Angle measured from N.")
        else:
            note = ("按相对介电张量的对角分量分别计算，方向沿笛卡尔坐标轴。" if cn else
                 "Calculated separately from the Cartesian diagonal components of relative permittivity.")
        fig.text(.065, .048, note, size=10.5, color=muted)
    return fig


def render_optics(data, output, style):
    cjk, serif = available_fonts()
    paper = style == "paper"
    if not paper and not cjk:
        print("警告：缺少中文字体，PPT 自动使用英文标注。", file=sys.stderr)
    with mpl.rc_context({"font.family": (serif or "DejaVu Serif") if paper else (cjk or "DejaVu Sans"),
                         "pdf.fonttype": 42, "mathtext.fontset": "stix" if paper else "dejavusans"}):
        fig = figure(data, paper, not paper and bool(cjk))
        with output.open("xb") as stream:
            fig.savefig(stream, format=output.suffix[1:].lower(), dpi=300 if paper else 360)
