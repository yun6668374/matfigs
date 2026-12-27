"""Cell DOS in states/eV. Apply spin display signs only when plotting."""
from dataclasses import dataclass
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np


@dataclass
class Dos:
    energy: np.ndarray
    density: np.ndarray | None
    counts: np.ndarray | None
    fermi: float | None
    source: str
    title: str
    method: str
    edges: tuple | None
    criterion: str
    projected: dict | None = None  # element -> (energy, spin), site and orbital sum
    sites: tuple = ()
    projection_info: str = ""
    orbitals: dict | None = None  # element -> shell -> (energy, spin)

    @property
    def channels(self):
        return (self.density if self.density is not None else next(iter(self.projected.values()))).shape[1]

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


def _expand(labels, counts):
    if len(labels) != len(counts) or any(n < 0 for n in counts):
        raise ValueError("元素名与原子数不匹配，请核对同次计算的结构")
    return tuple(el for el, n in zip(labels, counts) for _ in range(n))


def _structure(path):
    with path.open(encoding="utf8", errors="replace") as f:
        for _ in range(5):
            f.readline()
        labels = f.readline().split("!")[0].split()
        if not labels or labels[0].isdigit():
            raise ValueError("结构缺元素名，请用 --structure 指定同次计算带元素名的结构")
        return _expand(labels, list(map(int, f.readline().split("!")[0].split())))


def _check_grid(a, grid, index, ion):
    if (a.ndim != 2 or a.shape[1] <= index or not np.isfinite(a).all() or
            not np.array_equal(a[:, index], grid)):
        raise ValueError(f"位点 {ion} 数值无效或网格与总 DOS 的 {len(grid)} 点不一致")


def _shells(fields):
    """Map supplied columns to shells, excluding redundant totals."""
    groups, seen = {}, set()
    for i, raw in enumerate(fields):
        if raw in ("energy", "tot", "total", "integrated", "dos"):
            continue
        name = re.sub(r"[\s_^{}()]", "", raw).replace("²", "2").replace("−", "-")
        match = re.fullmatch(r"(\d*)(.*)", name)
        number, label = match.groups()
        if label in ("x2-y2", "x2", "z2", "xy", "yz", "xz"):
            label = "d" + label
        label = {"dx2": "dx2-y2", "dz2-r2": "dz2", "d3z2-r2": "dz2",
                 "dzx": "dxz"}.get(label, label)
        if not re.fullmatch(r"s|p[xyz]?|d(?:xy|yz|xz|z2|x2-y2)?|[fgh][xyzr0-9+-]*", label):
            raise ValueError(f"XML 字段 {raw} 无法确认轨道，请核对 partial")
        key = number + label[0]
        if number + label in seen or any(k[-1] == key[-1] and bool(k[:-1]) != bool(number)
                                         for k in groups):
            raise ValueError(f"XML 轨道重复或主量子数范围重叠 {fields}")
        if key in groups and (key in seen or label == label[0]):
            raise ValueError(f"XML 同时含 {key} 和分轨道，无法确认求和范围")
        seen.add(number + label)
        groups.setdefault(key, []).append(i)
    if not groups:
        totals = [i for i, name in enumerate(fields) if name in ("total", "tot", "dos")]
        if len(totals) != 1:
            raise ValueError("XML partial 缺明确轨道或位点总投影")
        return {"total": totals}
    return dict(sorted(groups.items(), key=lambda item: ("spdfgh".index(item[0][-1]), item[0])))


def _accumulate(curves, el, groups, values):
    target = curves.setdefault(el, {})
    for key, cols in groups.items():
        target[key] = target.get(key, 0) + values[:, cols, :].sum(axis=1)


def _car_projection(f, sites, grid, spins, header, mode):
    curves = {}
    width = None
    for ion, el in enumerate(sites, 1):
        block = f.readline().split()
        if not block:
            raise ValueError(f"DOSCAR 缺位点 {ion} 投影，请指定含投影的文件")
        if numbers(" ".join(block[:4])) != numbers(" ".join(header[:4])):
            raise ValueError(f"DOSCAR 位点 {ion} 块头与总 DOS 不一致，请核对能量和 NEDOS")
        a = np.array([numbers(f.readline()) for _ in grid])
        _check_grid(a, grid, 0, ion)
        n = a.shape[1]-1
        if width is not None and width != n:
            raise ValueError(f"位点 {ion} 投影列数 {n}，预期 {width}")
        width = n
        # VASP writes adjacent components per orbital. 16 values can also
        # mean four noncollinear spdf groups, so require an explicit choice.
        if spins == 1 and n == 16 and mode is None:
            raise ValueError("16 列可能为 16 轨道或 4 组非共线分量，请用 --components 1 或 4 或 XML")
        components = mode or (4 if spins == 1 and n in (12, 36, 64) else spins)
        if (components not in (spins, 4) or (components == 4 and spins != 1)
                or n not in (components*i for i in (1, 2, 3, 4, 9, 16))):
            raise ValueError(f"位点 {ion} 的 {n} 列投影无法匹配 {spins} 个总量通道，请使用 XML")
        values = a[:, 1:].reshape(len(grid), -1, components)[:, :, :spins]
        count = values.shape[1]
        if count <= 4:
            groups = {key: [i] for i, key in enumerate("spdf"[:count])}
        else:
            groups = {key: list(range(i*i, (i+1)**2)) for i, key in enumerate("spdf")
                      if i*i < count}
        _accumulate(curves, el, groups, values)
    if any(line.strip() for line in f):
        raise ValueError("DOSCAR 有多余投影块，请核对结构和位点数")
    return curves, f"{width//components} 轨道 × {components} 分量"


def _car(path, pdos, structure, mode, combined, meta):
    with path.open(encoding="utf-8-sig", errors="replace") as f:
        first = f.readline().split()
        if meta is not None:
            if not first:
                raise ValueError(f"{path} 首行缺少 DOSCAR 原子数，请核对文件")
            meta["ions"] = int(first[1] if len(first) > 1 else first[0])
        for _ in range(3):
            f.readline()
        title = f.readline().strip()
        header = f.readline().split()
        if len(header) < 3:
            raise ValueError("DOSCAR 第六行缺少 NEDOS，请核对文件或指定 vasprun.xml")
        try:
            n = int(header[2])
        except ValueError:
            raise ValueError(f"DOSCAR 第六行 NEDOS 应为整数，收到 {header[2]}") from None
        if n < 2:
            raise ValueError(f"DOSCAR 需要至少两个递增能量点，收到 NEDOS={n}")
        ef = numbers(header[3])[0] if len(header) >= 4 else None
        rows = []
        for i in range(n):
            row = numbers(f.readline())
            if len(row) not in (3, 5) or (rows and len(row) != len(rows[0])):
                raise ValueError(f"DOSCAR 总量第 {i+1}/{n} 行有 {len(row)} 列，需一致的 3 或 5 列")
            rows.append(row)
        projection = None, (), ""
        if combined and not structure and not mode:
            start = f.tell()
            pdos = any(line.strip() for line in f)
            f.seek(start)
        if pdos:
            pos = Path(structure) if structure else path.with_name("POSCAR")
            if not structure and not pos.exists() and path.with_name("CONTCAR").exists():
                pos = path.with_name("CONTCAR")
            if not pos.is_file():
                raise ValueError("DOSCAR 无元素名，请用 --structure 指定同次计算的 POSCAR 或 CONTCAR")
            sites = _structure(pos)
            expected = int(first[1] if len(first) > 1 else first[0])
            if not sites or len(sites) != expected:
                raise ValueError(f"{pos.name} 有 {len(sites)} 个原子，DOSCAR 需 {expected} 个")
            curves, info = _car_projection(f, sites, np.array(rows)[:, 0], (len(rows[0])-1)//2, header, mode)
            projection = curves, sites, f"{pos.name} 顺序（请核实同次计算），{info}"
    if n < 2:
        raise ValueError(f"NEDOS={n}，至少需要两个能量点")
    a = np.array(rows)
    k = (a.shape[1]+1)//2
    return a[:, 0], a[:, 1:k], a[:, k:], ef, title, "", None, projection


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


def _atom_rows(node):
    fields = [(f.text or "").strip().lower() for f in node.findall("field")]
    return [dict(zip(fields, [(c.text or "").strip() for c in r]))
            for r in node.findall("set/rc")]


def _site_labels(atoms, types):
    names = [r.get("element", "") for r in types]
    sites = []
    for row in atoms:
        el = row.get("element")
        if names and "atomtype" in row:
            t = int(row["atomtype"])
            if not 1 <= t <= len(names) or (el and names[t-1] and el != names[t-1]):
                raise ValueError(f"XML 位点 {len(sites)+1} 的元素与 atomtype {t} 不符")
            el = el or names[t-1]
        sites.append(el)
    if types and all("atomspertype" in r for r in types):
        expanded = _expand(names, [int(r["atomspertype"]) for r in types])
        if sites and sorted(sites) != sorted(expanded):
            raise ValueError("XML atoms 和 atomtypes 的元素计数冲突")
        if not sites:
            sites = expanded
    if not sites or not all(sites):
        raise ValueError("XML 缺位点元素映射，请核对 atominfo 或使用 DOSCAR 和结构文件")
    return tuple(sites)


def _index(node, kind, fallback):
    label = node.get("comment", "").strip().lower()
    if not label:
        return fallback
    match = re.fullmatch(kind + r"\s*(\d+)", label)
    if not match:
        raise ValueError(f"无法确认 {kind} 编号 {label}")
    return int(match[1])


class _Partial:
    """Reduce one XML ion at a time, keeping only element curves."""
    def __init__(self, atoms, types):
        self.atoms, self.types = atoms, types
        self.fields, self.seen, self.curves = [], set(), {}
        self.error = self.grid = self.components = None

    def add(self, node):
        if not self.seen:
            self.sites = _site_labels(self.atoms, self.types)
            if self.fields.count("energy") != 1 or len(set(self.fields)) != len(self.fields):
                raise ValueError(f"XML 投影字段缺 energy 或重复 {self.fields}")
            self.energy = self.fields.index("energy")
            self.groups = _shells(self.fields)
        ion = _index(node, "ion", len(self.seen)+1)
        if ion in self.seen or not 1 <= ion <= len(self.sites):
            raise ValueError(f"XML 位点 {ion} 重复或超出 1–{len(self.sites)}")
        self.seen.add(ion)
        el = self.sites[ion-1]
        groups = node.findall("set") or [node]
        parts = {_index(g, "spin", i): g for i, g in enumerate(groups, 1)}
        n = len(groups)
        if (n not in (1, 2, 4) or self.components not in (None, n)
                or set(parts) != set(range(1, n+1))):
            raise ValueError(f"XML 位点 {ion} 自旋分量不一致 {list(parts)}")
        self.components = n
        channels = []
        for i in range(1, n+1):
            a = np.array([numbers(r.text or "") for r in parts[i].findall("r")])
            if a.ndim != 2 or a.shape[1] != len(self.fields):
                raise ValueError(f"XML 位点 {ion} 分量 {i} 需要 {len(self.fields)} 列")
            if self.grid is None:
                self.grid = a[:, self.energy]
            _check_grid(a, self.grid, self.energy, ion)
            if n != 4 or i == 1:
                channels.append(a)
        _accumulate(self.curves, el, self.groups, np.stack(channels, axis=2))

    def finish(self, e, d):
        if self.error:
            raise ValueError(self.error)
        if not self.seen:
            raise ValueError("XML 所选步缺 partial 位点投影，请指定含投影的计算结果")
        if len(self.seen) != len(self.sites):
            raise ValueError(f"XML 有 {len(self.seen)} 组投影，需 {len(self.sites)} 个位点")
        if d is not None and (not np.array_equal(e, self.grid)
                              or (2 if self.components == 2 else 1) != d.shape[1]):
            raise ValueError("XML 投影与总 DOS 的网格或自旋通道不符")
        names = ", ".join(key + "=" + "+".join(self.fields[i] for i in cols)
                          for key, cols in self.groups.items())
        return {el: self.curves[el] for el in self.sites}, self.sites, f"{names} × {self.components} 分量"


def _xml(path, pdos, structure, mode, combined, meta):
    if structure or mode:
        raise ValueError("--structure 和 --components 仅用于 DOSCAR，XML 使用内置映射")
    atoms, types = [], []
    partial = None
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
                    geometry = None
                    eig = None
                    blocks = []
                if pdos and stack[-2:] == ["calculation", "dos"]:
                    partial = _Partial(atoms, types)
                continue
            name = node.get("name")
            value = (node.text or "").strip()
            if meta is not None:
                if tag == "array" and name == "atoms":
                    meta["sites"] = [r.get("element", "") for r in _atom_rows(node)]
                if name == "NELECT" and tag == "i":
                    meta["nelect"] = float(value)
                if stack[-2:] == ["calculation", "structure"]:
                    geometry = node
            if pdos and tag == "array" and name == "atoms":
                atoms = _atom_rows(node)
            if pdos and tag == "array" and name == "atomtypes":
                types = _atom_rows(node)
            if partial and stack[-4:] == ["dos", "partial", "array", "field"]:
                partial.fields.append(value.lower())
            if partial and stack[-5:] == ["dos", "partial", "array", "set", "set"]:
                if not partial.error:
                    try:
                        partial.add(node)
                    except ValueError as exc:
                        partial.error = str(exc)
                node.clear()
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
                result = blocks[0], eig, partial
                if meta is not None:
                    meta.update(geometry=geometry, params=params, eig=eig)
            if (not ({"incar", "atominfo", "generation", "dos", "eigenvalues", "structure"} & set(stack))
                    or ("partial" in stack and not pdos)):
                node.clear()
            stack.pop()
    except ET.ParseError as exc:
        raise ValueError(f"XML 不完整，请核对文件或指定 DOSCAR ({exc})") from exc
    if result is None:
        raise ValueError("XML 没有 calculation/dos，请指定含总 DOS 的文件")
    block, eig, partial = result
    raw = block.findtext("i[@name='efermi']", "").strip()
    if combined and block.find("partial") is None:
        pdos = False
    if pdos and block.find("total") is None:
        e, d, integrated = partial.grid, None, None
        projection = partial.finish(e, d)
    else:
        e, d, integrated = _total(block)
        projection = partial.finish(e, d) if pdos else (None, (), "")
    if nedos and len(e) != nedos:
        raise ValueError(f"XML 总量有 {len(e)} 点，与 NEDOS={nedos} 不符")
    return e, d, integrated, numbers(raw)[0] if raw else None, title, " · ".join(
        s for s in (method, _hubbard(params, elements), mesh) if s), eig, projection


def _edges(e, d, ef, eig, threshold, *, occupations_only=False):
    if ef is None and not occupations_only:
        return None, "缺 EF，使用原始能量，未判带边"
    if not occupations_only and not e[0] < ef < e[-1]:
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
                if (ef is None or v <= ef <= c) and c > v:
                    return (v, c), "同一步 eigenvalues 满占据最高值及空态最低值（容差 1e-4）"
                return None, "占据态重叠或 EF 不在带边之间"
    if occupations_only:
        return None, "缺可用的同一步占据态"
    if d is None:
        return None, "缺总 DOS 和可用本征值，未估算带边"
    signal = np.max(abs(d), axis=1)
    rule = f"无可用本征值，网格估计，任一通道 |DOS| > {threshold:g} states/eV 的最近两侧点"
    if np.interp(ef, e, signal) <= threshold:
        left = e[(e < ef) & (signal > threshold)]
        right = e[(e > ef) & (signal > threshold)]
        if left.size and right.size:
            return (left[-1], right[0]), rule
    return None, rule + "，EF 有态或两侧证据不足"


def read_dos(source, threshold=0., fermi=None, *, pdos=False, orbitals=False, structure=None,
             components=None, combined=False, _meta=None):
    orbitals = orbitals or combined
    pdos = pdos or orbitals
    if not pdos and (structure or components):
        raise ValueError("--structure 和 --components 需同时指定 --pdos、--orbitals 或 --combined")
    path = Path(source)
    if path.is_dir():
        path = path / ("vasprun.xml" if (path/"vasprun.xml").is_file() else "DOSCAR")
    with path.open("rb") as f:
        first = f.read(4096).removeprefix(b"\xef\xbb\xbf").lstrip()
        while not first:
            block = f.read(4096)
            if not block:
                raise ValueError(f"{path} 为空文件，请指定含 DOS 的 XML 或 DOSCAR")
            first = block.lstrip()
        xml = first.startswith(b"<")
    e, d, integrated, ef, title, method, eig, projection = (_xml if xml else _car)(
        path, pdos, structure, components, combined, _meta)
    origin = "XML dos/efermi" if xml else "DOSCAR 第六行"
    if fermi is not None:
        ef, origin = fermi, "--fermi"
    if not np.isfinite(threshold) or threshold < 0 or (ef is not None and not np.isfinite(ef)):
        raise ValueError("阈值须非负，EF 与阈值须有限")
    if (len(e) < 2 or not np.isfinite(e).all() or not (np.diff(e)>0).all()
            or (d is not None and not np.isfinite(d).all())):
        raise ValueError("DOS 需要有限数值和至少两个严格递增的能量点")
    counts = None
    if integrated is not None and ef is not None and e[0] <= ef <= e[-1] and np.isfinite(integrated).all():
        counts = np.array([np.interp(ef, e, col) for col in integrated.T])
    edges, rule = _edges(e, d, ef, eig, threshold)
    title = re.sub(r"\s+TDOS(?: and PDOS)?$", "", title, flags=re.I)
    curves, sites, info = projection
    projected = None
    if curves:
        if orbitals and any("total" in group for group in curves.values()):
            if not combined:
                raise ValueError("partial 只有位点总量，请用 --pdos 或提供含轨道字段的投影")
            orbitals = False
        projected = {el: sum(group.values()) for el, group in curves.items()}
    return Dos(e, d, counts, ef, f"{path.name} ({origin})", title, method, edges, rule,
               projected, sites, info, curves if orbitals else None)
