"""Final VASP lattice volumes, in cubic angstroms."""
from collections import Counter
from dataclasses import dataclass
import math

import numpy as np

from .mag import Run, _file, _float, _incar, _metadata, _open, _outcar, _signature, _xml


def determinant(basis):
    if np.shape(basis) != (3, 3):
        raise ValueError("末步晶格需要三个三维矢量")
    v = abs(np.linalg.det(basis))
    if not math.isfinite(v) or v <= 0:
        raise ValueError(f"末步晶格无效，体积 {v}")
    return float(v)


def vector(line):
    return [_float(t) for t in line.split()[:3]]


def lattice(stream):
    stream.readline()
    scale = [_float(t) for t in stream.readline().split("!")[0].split()]
    basis = np.array([vector(stream.readline()) for _ in range(3)])
    if len(scale) == 1 and scale[0] < 0:
        scale = [(-scale[0] / determinant(basis))**(1/3)]
    if len(scale) not in (1, 3) or min(scale) <= 0:
        raise ValueError(f"CONTCAR 缩放因子无效 {scale}")
    return basis * scale, scale


def contcar(stream):
    return lattice(stream)[0]


class Cell:
    def __init__(self):
        self.basis = self.report = self.final = None
        self.remaining = 0

    def feed(self, line):
        if self.remaining:
            self.basis.append(vector(line))
            self.remaining -= 1
        elif "volume of cell" in line:
            self.report = line.partition(":")[2].split()[0]
            self.basis = None
        elif "direct lattice vectors" in line:
            self.basis = []
            self.remaining = 3

    def xml(self, node):
        if node.tag == "calculation":
            node = node.find("structure")
            if node is None:
                self.basis = self.report = None
                return
        basis = [vector(v.text or "") for v in node.findall("crystal/varray[@name='basis']/v")]
        report = node.findtext("crystal/i[@name='volume']")
        if node.get("name") == "finalpos":
            self.final = basis, report
        else:
            self.basis, self.report = basis, report


@dataclass
class Volume(Run):
    volume: float = 0.
    normalized: bool = False

    @property
    def composition(self):
        counts = Counter()
        for el, n in zip(self.elements, self.counts):
            counts[el] += n
        return counts

    @property
    def units(self):
        return math.gcd(*self.composition.values())

    @property
    def formula(self):
        return {el: n // self.units for el, n in self.composition.items()}

    @property
    def value(self):
        return self.volume / self.units if self.normalized else self.volume


def read_volume(name, path, geometry=None):
    con, out, xml = [_file(path, s) for s in ("CONTCAR", "OUTCAR", "vasprun.xml")]
    if geometry is not None and not (con or out or xml):
        con = _file(path, "POSCAR")
    if not (con or out or xml):
        raise ValueError("缺末步晶格，请提供 CONTCAR、OUTCAR 或 vasprun.xml")
    r = Volume(name, path, con or out or xml, params=_incar(path))
    bases, reports = {}, {}
    if con:
        with _open(con) as stream:
            bases[con.name] = contcar(stream)
        if geometry is not None:
            geometry.structure(con)
    for p, reader in ((out, _outcar), (xml, _xml)):
        if not p:
            continue
        cell = Cell() if geometry is None else geometry.cell(p)
        meta = r if not out or p == out else Volume(name, path, p)
        with _open(p) as stream:
            reader(meta, stream, cell=cell)
        if meta is not r:
            for key in ("counts", "elements"):
                a, b = getattr(r, key), getattr(meta, key)
                if a and b and a != b:
                    raise ValueError(f"OUTCAR 与 XML 组成冲突 {a} / {b}")
                setattr(r, key, a or b)
        if cell.final:
            bases[p.name + "/finalpos"], reports[p.name + "/finalpos"] = cell.final
        if cell.basis is not None:
            bases[p.name] = cell.basis
        reports[p.name] = cell.report
    if not bases:
        raise ValueError("缺末步晶格矢量，不能仅用打印体积或初始 POSCAR")
    first, basis = next(iter(bases.items()))
    r.volume = determinant(basis)
    for source, other in bases.items():
        v = determinant(other)
        if not np.allclose(other, basis, atol=1e-6, rtol=1e-6):
            raise ValueError(f"末步晶格冲突 {first} {r.volume} / {source} {v} Å³")
        r.notes.append(f"{source} |det|={v:.12g}")
    for source, token in reports.items():
        if token:
            reported = _float(token)
            tolerance = .005001 if source.startswith("OUTCAR") else 1e-6
            if reported <= 0 or not math.isclose(reported, r.volume, abs_tol=tolerance, rel_tol=1e-6):
                raise ValueError(f"{source} 打印体积 {reported} 与 {first} {r.volume} Å³ 冲突")
            r.notes.append(f"{source} 打印={reported}")
    if len(bases) == 1 and not any(reports.values()):
        r.notes.append("仅一份晶格，无独立体积交叉核对")
    if not r.elements and not r.potentials and con:
        with _open(con) as stream:
            for _ in range(5):
                stream.readline()
            fields = stream.readline().split()
        if fields and fields[0].isdigit():
            r.counts = list(map(int, " ".join(fields).split("!")[0].split()))
            r.notes.append("旧版 CONTCAR，元素需由同次 POSCAR 或 POTCAR 确认")
    if not out and not xml:
        r.notes.append("仅 POSCAR 输入结构，不能确认末步或收敛" if con.name.startswith("POSCAR")
                       else "仅 CONTCAR，未确认收敛")
    r = _metadata(r, by_site=True)
    if geometry is not None:
        geometry.resolve(r, np.asarray(basis))
    return r


def comparable_structures(runs, reader):
    rows, known, errors = [], {}, []
    for name, path in runs.items():
        try:
            r = reader(name, path)
            fields = _signature(r, allow_missing_u=True)
            if fields.get("LDAU") == ("T",) and "LDAUU" not in fields:
                r.notes.append("缺 LDAUU，请核对 U 设置")
            fields["组成"] = r.formula
            for key, value in fields.items():
                old, label = known.setdefault(key, (value, name))
                if old != value:
                    msg = f"{label} / {name} {key} 不同 {old} / {value}"
                    if key in ("mesh", "KSPACING", "EDIFF", "EDIFFG", "ISIF"):
                        r.notes.append("请复核 " + msg)
                    else:
                        errors.append(msg)
            rows.append(r)
            print(name, path, r.formula, f"× {r.units} ({sum(r.counts)} atoms)",
                  f"{r.volume:.12g} Å³/cell", f"{r.volume/r.units:.12g} Å³/f.u.", *r.notes)
        except (ValueError, IndexError, EOFError, OSError) as exc:
            errors.append(f"{name} {path} {exc}")
    if errors:
        raise ValueError("\n".join(errors) + "\n请核对同次计算末步结构与可比设置")
    for r in rows:
        missing = known.keys() - _signature(r, allow_missing_u=True).keys() - {"组成"}
        if missing:
            print(r.name, "缺少可比字段", *sorted(missing))
    print("首个已知设置", known)
    return rows


def volumes(runs, unit=None, reference=None):
    rows = comparable_structures(runs, read_volume)
    if reference is not None and reference not in runs:
        raise ValueError(f"参考态 {reference} 不存在，可选 {list(runs)}")
    mixed = len({r.units for r in rows}) > 1
    if mixed and unit == "cell":
        raise ValueError("各胞化学式单元数不同，请用 --volume-unit fu 比较")
    for r in rows:
        r.normalized = mixed or unit == "fu"
    print("作图单位", "Å³/f.u." if rows[0].normalized else "Å³/cell",
          "体积差基准", reference or rows[0].name)
    return rows
