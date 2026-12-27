"""Cell total DOS in states/eV. Keep both physical spin channels unsigned."""
from dataclasses import dataclass
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np


@dataclass
class Dos:
    energy: np.ndarray
    density: np.ndarray
    counts: np.ndarray | None
    fermi: float | None
    source: str
    title: str
    method: str
    edges: tuple | None
    criterion: str

    @property
    def zero(self):
        return self.edges[0] if self.edges else (self.fermi or 0.)

    @property
    def gap(self):
        return self.edges[1] - self.zero if self.edges else None

    @property
    def reference(self):
        return "VBM" if self.edges else ("F" if self.fermi is not None else "")


def numbers(line):
    return [float(s) for s in line.upper().replace("D", "E").split()]


def _car(path):
    with path.open(encoding="utf8", errors="replace") as f:
        for _ in range(4):
            f.readline()
        title = f.readline().strip()
        header = f.readline().split()
        if len(header) < 3:
            raise ValueError("DOSCAR 第六行缺少 NEDOS，请核对文件或指定 vasprun.xml")
        n = int(header[2])
        ef = numbers(header[3])[0] if len(header) >= 4 else None
        rows = []
        for i in range(n):
            row = numbers(f.readline())
            if len(row) not in (3, 5) or (rows and len(row) != len(rows[0])):
                raise ValueError(f"DOSCAR 总量第 {i+1}/{n} 行有 {len(row)} 列，需一致的 3 或 5 列")
            rows.append(row)
    if n < 2:
        raise ValueError(f"NEDOS={n}，至少需要两个能量点")
    a = np.array(rows)
    k = (a.shape[1]+1)//2
    return a[:, 0], a[:, 1:k], a[:, k:], ef, title, "", None


def _total(block):
    fields = [(f.text or "").strip().lower() for f in block.findall("total/array/field")]
    if not fields:
        fields = ["energy", "total", "integrated"]
    if not {"energy", "total"} <= set(fields):
        raise ValueError(f"XML 总量字段 {fields} 缺 energy 或 total")
    root = block.find("total/array/set")
    if root is None:
        raise ValueError("XML 缺 dos/total/array/set，请核对总 DOS 或指定 DOSCAR")
    sets = root.findall("set") or [root]
    labels = [s.get("comment", "").lower().replace(" ", "") for s in sets]
    if len(sets) == 2 and any(labels):
        if sorted(labels) != ["spin1", "spin2"]:
            raise ValueError(f"无法确认双通道顺序 {labels}，需 spin 1 和 spin 2")
        sets.sort(key=lambda s: s.get("comment").strip()[-1])
    if len(sets) not in (1, 2):
        raise ValueError(f"XML 总量有 {len(sets)} 组，不能把其他分量解释成两个自旋")
    arrays = [np.array([numbers(r.text or "") for r in s.findall("r")]) for s in sets]
    if any(a.ndim != 2 or a.shape[1] != len(fields) for a in arrays):
        raise ValueError(f"XML 总量为空或列数与 {fields} 不符")
    def column(name):
        return np.column_stack([a[:, fields.index(name)] for a in arrays])
    e = arrays[0][:, fields.index("energy")]
    if any(not np.array_equal(e, a[:, fields.index("energy")]) for a in arrays):
        raise ValueError("XML 自旋能量网格不一致，请核对同一步的 total")
    return e, column("total"), column("integrated") if "integrated" in fields else None


def _hubbard(params, elements):
    if params.get("LDAUTYPE") != "2" or not params.get("LDAU", "").startswith("T"):
        return ""
    try:
        l = list(map(int, params["LDAUL"].split()))
        u, j = numbers(params["LDAUU"]), numbers(params["LDAUJ"])
    except (KeyError, ValueError):
        return ""
    if not len(l) == len(u) == len(j) == len(elements):
        return ""
    return ", ".join(f"{el} {'spdf'[orb]}  Ueff = {a-b:g} eV"
                     for el, orb, a, b in zip(elements, l, u, j) if 0 <= orb <= 3)


def _xml(path):
    # Discard projections and previous steps. Never carry eigenvalues across steps.
    result = eig = None
    title = method = mesh = ""
    params, elements = {}, []
    stack = []
    nedos = None
    try:
        for event, node in ET.iterparse(path, events=("start", "end")):
            tag = node.tag
            if event == "start":
                stack.append(tag)
                if tag == "calculation":
                    eig = None
                    blocks = []
                continue
            name = node.get("name")
            value = (node.text or "").strip()
            if tag == "i" and name == "SYSTEM":
                title = value
            if tag == "i" and name == "NEDOS":
                nedos = int(value)
            if tag == "incar":
                params = {i.get("name"): (i.text or "").strip() for i in node}
                if params.get("GGA") == "PE" and not (
                        params.get("LHFCALC", "").startswith("T") or "METAGGA" in params):
                    method = "PBE" + ("+U" if params.get("LDAU", "").startswith("T") else "")
            if tag == "array" and name == "atomtypes":
                fields = [(f.text or "").strip() for f in node.findall("field")]
                if "element" in fields:
                    index = fields.index("element")
                    elements = [(row[index].text or "").strip() for row in node.findall("set/rc")
                                if len(row) > index]
            if tag == "generation" and "kpoints" in stack:
                grid = node.findtext("v[@name='divisions']", "").split()
                if len(grid) == 3:
                    mesh = "×".join(grid) + " " + node.get("param", "")
            if stack[-2:] == ["calculation", "eigenvalues"]:
                eig = node
            if stack[-2:] == ["calculation", "dos"]:
                blocks.append(node)
            if tag == "calculation" and blocks:
                if len(blocks) > 1:
                    raise ValueError("同一步有多个 dos 块，请明确选用对应 DOSCAR")
                result = blocks[0], eig
            if not ({"incar", "atominfo", "generation", "dos", "eigenvalues"} & set(stack)) or "partial" in stack:
                node.clear()
            stack.pop()
    except ET.ParseError as exc:
        raise ValueError(f"XML 不完整，请核对文件或指定 DOSCAR ({exc})") from exc
    if result is None:
        raise ValueError("XML 没有 calculation/dos，请指定含总 DOS 的文件")
    block, eig = result
    raw = block.findtext("i[@name='efermi']", "").strip()
    e, d, integrated = _total(block)
    if nedos and len(e) != nedos:
        raise ValueError(f"XML 总量有 {len(e)} 点，与 NEDOS={nedos} 不符")
    return e, d, integrated, numbers(raw)[0] if raw else None, title, " · ".join(
        s for s in (method, _hubbard(params, elements), mesh) if s), eig


def _edges(e, d, ef, eig, threshold):
    if ef is None:
        return None, "缺 EF，使用原始能量，未判带边"
    if not e[0] < ef < e[-1]:
        return None, "EF 不在网格内部，未判带边"
    if eig is not None:
        fields = [(f.text or "").strip() for f in eig.findall("array/field")]
        try:
            rows = np.array([numbers(r.text or "") for r in eig.findall(".//r")])
            if fields:
                rows = rows[:, [fields.index("eigene"), fields.index("occ")]]
        except (ValueError, IndexError):
            rows = np.array([])
        if rows.ndim == 2 and rows.shape[1] == 2 and np.isfinite(rows).all():
            energies, occ = rows.T
            full = 2 if occ.max() > 1.01 else 1
            filled = abs(occ-full) <= 1e-4
            empty = abs(occ) <= 1e-4
            if not np.all(filled | empty):
                return None, "存在部分占据，未判正隙"
            offset = 0
            for spin in eig.findall("array/set/set"):
                counts = set()
                for point in spin.findall("set"):
                    end = offset + len(point.findall("r"))
                    counts.add(int(filled[offset:end].sum()))
                    offset = end
                if len(counts) > 1:
                    return None, "同通道各 k 点占据带数变化，未判正隙"
            if filled.any() and empty.any():
                v, c = energies[filled].max(), energies[empty].min()
                if v <= ef <= c and c > v:
                    return (v, c), "同一步 eigenvalues 满占据最高值及空态最低值（容差 1e-4）"
                return None, "占据态重叠或 EF 不在带边之间"
    signal = np.max(abs(d), axis=1)
    rule = f"无可用本征值，网格估计，任一通道 |DOS| > {threshold:g} states/eV 的最近两侧点"
    if np.interp(ef, e, signal) <= threshold:
        left = e[(e < ef) & (signal > threshold)]
        right = e[(e > ef) & (signal > threshold)]
        if left.size and right.size:
            return (left[-1], right[0]), rule
    return None, rule + "，EF 有态或两侧证据不足"


def read_dos(source, threshold=0., fermi=None):
    path = Path(source)
    if path.is_dir():
        path = path / ("vasprun.xml" if (path/"vasprun.xml").is_file() else "DOSCAR")
    with path.open("rb") as f:
        xml = f.read(512).lstrip(b"\xef\xbb\xbf \t\r\n").startswith(b"<")
    e, d, integrated, ef, title, method, eig = (_xml if xml else _car)(path)
    origin = "XML dos/efermi" if xml else "DOSCAR 第六行"
    if fermi is not None:
        ef, origin = fermi, "--fermi"
    if not np.isfinite(threshold) or threshold < 0 or (ef is not None and not np.isfinite(ef)):
        raise ValueError("阈值须非负，EF 与阈值须有限")
    if len(e) < 2 or not np.isfinite(e).all() or not np.isfinite(d).all() or not (np.diff(e)>0).all():
        raise ValueError("总 DOS 需要有限数值和至少两个严格递增的能量点")
    counts = None
    if integrated is not None and ef is not None and e[0] <= ef <= e[-1] and np.isfinite(integrated).all():
        counts = np.array([np.interp(ef, e, col) for col in integrated.T])
    edges, rule = _edges(e, d, ef, eig, threshold)
    title = re.sub(r"\s+TDOS(?: and PDOS)?$", "", title, flags=re.I)
    return Dos(e, d, counts, ef, f"{path.name} ({origin})", title, method, edges, rule)
