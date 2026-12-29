"""Discover independent VASP runs and compare final E0 per reduced formula."""
from dataclasses import dataclass, field
import gzip
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from .combo import _incar

SOURCES = ("OUTCAR", "vasprun.xml", "OSZICAR")
STEPS = {"relax", "static", "scf", "opt", "relaxation", "optimization"}
SKIP = {"output", "outputs", "figs", "figures", "__pycache__"}
KEYS = set(("GGA METAGGA XC LDAU LDAUTYPE LDAUL LDAUU LDAUJ LHFCALC HFSCREEN AEXX "
            "LSORBIT LNONCOLLINEAR ENCUT ISMEAR SIGMA NELECT IVDW LUSE_VDW PARAM1 PARAM2 "
            "AGGAC LASPH ISPIN IBRION NSW NELM ISIF MAGMOM EDIFF EDIFFG KSPACING").split())


def _file(path, name):
    for suffix in ("", ".gz"):
        p = path / (name + suffix)
        if p.is_file():
            return p


def _open(p):
    return (gzip.open if p.suffix == ".gz" else open)(p, "rt", encoding="utf-8-sig", errors="replace")


def _label(path):
    raw = re.sub(r"^\d+[-_. ]+", "", path.name)
    m = re.fullmatch(r"([ACG])[-_ ]?AFM", raw.upper())
    if m:
        return m[1] + "-AFM"
    if raw.upper() in ("FM", "AFM"):
        return raw.upper()
    return None


def _scan(path, recursive, depth=0, parent=None):
    label = _label(path) or parent
    found = any(_file(path, s) for s in SOURCES)
    if found:
        yield label, path
    children = []
    for sub in sorted(path.iterdir(), key=lambda p: p.name.casefold()):
        if (sub.name.startswith(".") or sub.name.lower() in SKIP or sub.is_symlink()
                or sub.is_junction() or not sub.is_dir()):
            continue
        step = sub.name.lower() in STEPS
        if recursive or depth == 0 or (depth == 1 and step):
            children.extend(_scan(sub, recursive, depth+1, label if step else None))
    if not children and not found and (label or any((path / f).exists() for f in ("POSCAR", "INCAR", "CONTCAR"))):
        yield label, path
    yield from children


def discover(root=None, cases=(), recursive=False, *, labels_from_path=False):
    explicit = {}
    for item in cases:
        name, sep, folder = item.partition("=")
        name = name.strip()
        p = Path(folder).resolve()
        if not name or not sep or not folder or not p.is_dir():
            raise ValueError(f"--case 需要 标签=已有目录，收到 {item}")
        if name.casefold() in {k.casefold() for k in explicit} or p in explicit.values():
            raise ValueError(f"重复构型或目录 {item}")
        explicit[name] = p
    runs = dict(explicit)
    selected = {key.casefold() for key in explicit}
    errors = []
    if root is not None:
        if not root.is_dir():
            raise ValueError(f"目录不存在 {root}")
        for name, p in _scan(root.resolve(), recursive):
            if p in explicit.values() or (name and name.casefold() in selected):
                continue
            if not name and labels_from_path:
                name = p.parent.name if p != root.resolve() and p.name.lower() in STEPS else p.name
                if name.casefold() in selected:
                    continue
            if not name:
                errors.append(f"未识别候选 {p}，请用 --case 标签={p}")
            elif name in runs:
                errors.append(f"{name} 重复，{runs[name]} 与 {p}，请用 --case {name}=目录 指定")
            else:
                runs[name] = p
    if errors:
        raise ValueError("\n".join(errors))
    if not runs:
        raise ValueError("未发现计算，请提供根目录、--recursive 或 --case 标签=目录")
    order = ("FM", "AFM", "A-AFM", "C-AFM", "G-AFM")
    if labels_from_path and any(k not in order for k in runs):
        return runs
    return {**explicit, **{key: runs[key] for key in order if key in runs}}


def _float(s):
    x = float(s.upper().replace("D", "E"))
    if not math.isfinite(x):
        raise ValueError(f"非有限数值 {s}")
    return x


def _tokens(s):
    out = []
    for t in s.split():
        n, sep, v = t.partition("*")
        if sep and n.isdigit():
            out.extend([v] * int(n))
        else:
            out.append(t)
    return out


@dataclass
class Run:
    name: str
    path: Path
    source: Path
    energy: float | None = None
    counts: list = field(default_factory=list)
    elements: list = field(default_factory=list)
    potentials: list = field(default_factory=list)
    params: dict = field(default_factory=dict)
    moments: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    relaxed: bool = False
    delta: float = 0.

    @property
    def units(self):
        return math.gcd(*self.counts)

    @property
    def formula(self):
        return {s: n // self.units for s, n in zip(self.elements, self.counts)}

    @property
    def per_unit(self):
        return self.energy / self.units


def _outcar(r, stream, projection=None, *, cell=None, history=None):
    finished = electronic = in_table = False
    iterating = False
    ionic_step = None
    pots = []
    values = {}
    for line in stream:
        if cell is not None:
            cell.feed(line)
        if projection is not None:
            projection.feed(line)
        if "Iteration " in line and re.search(r"Iteration\s+\d+\s*\(", line):
            if history is not None:
                ionic_step = int(re.search(r"Iteration\s+(\d+)", line)[1])
            iterating = True
            electronic = finished = r.relaxed = False
            r.energy = None
            r.moments = []
        if "FREE ENERGIE OF THE ION-ELECTRON SYSTEM" in line:
            if history is not None:
                history.append((ionic_step if ionic_step is not None else len(history)+1, {}))
                ionic_step = None
            iterating = False
            r.energy = None
        if "EDIFF is reached" in line:
            electronic = True
        if "EDIFF was not reached" in line or "EDIFF is not" in line:
            if history is None:
                raise ValueError("电子迭代未收敛")
            r.notes.append("电子迭代未收敛")
        if "reached required accuracy" in line:
            r.relaxed = True
        if "General timing" in line:
            finished = True
            if projection is not None:
                iterating = False
        if projection is None and "magnetization (x)" in line:
            in_table = True
            r.moments = []
        elif in_table:
            cols = line.split()
            if cols and cols[0].isdigit():
                r.moments.append(_float(cols[-1]))
            elif cols and cols[0] == "tot":
                in_table = False
        if "=" not in line:
            if "POTCAR:" in line:
                pots.append(" ".join(line.split("POTCAR:")[1].split()))
            continue
        if history and not iterating and "TOTEN" in line:
            match = re.search(r"free\s+energy\s+TOTEN\s*=\s*(\S+)", line, re.I)
            if match:
                history[-1][1]["F"] = _float(match[1])
        if cell is None and projection is None and "sigma" in line.lower():
            match = re.search(r"energy\s*\(\s*sigma\s*->\s*0\s*\)\s*=\s*(\S+)", line, re.I)
            if match and not iterating:
                r.energy = _float(match[1])
                if history:
                    history[-1][1]["E0"] = r.energy
        if re.match(r"^\s*SYSTEM\s*=", line):
            r.params.setdefault("OUTCAR_SYSTEM", line.split("=", 1)[1].strip())
        if "ions per type" in line:
            r.counts = list(map(int, line.split("=")[1].split()))
        if "TITEL" in line:
            r.potentials.append(" ".join(line.split("=")[1].split()))
        # Boxed VASP warnings quote suggested parameters, not active settings.
        if line.lstrip().startswith("|"):
            continue
        for key, val in re.findall(r"\b([A-Z][A-Z0-9_]*)\s*=\s*([^;!#\n]+)", line):
            if key in KEYS and val.strip():
                values[key] = val.strip() if key in ("LDAUU", "LDAUJ", "LDAUL", "MAGMOM") else val.split()[0]
    for key in values.keys() & r.params.keys() & {"GGA", "LDAU", "LDAUTYPE", "LDAUL", "LDAUU",
                                                   "LDAUJ", "LSORBIT", "LHFCALC", "ENCUT", "ISPIN"}:
        actual = list(map(_canonical, _tokens(values[key])))
        requested = list(map(_canonical, _tokens(r.params[key])))
        if actual != requested:
            raise ValueError(f"{key} 冲突，INCAR {requested} / OUTCAR {actual}")
    r.params.update(values)
    if "LDAUTYPE" in values and "LDAU" not in values:
        r.params["LDAU"] = "T"
    if not r.potentials and r.counts:
        r.potentials = pots[:len(r.counts)]
    if r.potentials:
        r.elements = [v.split()[1].split("_")[0] for v in r.potentials]
    if iterating or (not finished and not r.relaxed and electronic):
        raise ValueError("OUTCAR 未正常结束或被截断")
    if not finished and not r.relaxed:
        r.notes.append("未见 OUTCAR 正常结束标志，请核实完整性")
    if electronic:
        r.notes.append("电子收敛")
    if not electronic:
        r.notes.append("未见末步电子收敛标志")
    if int(r.params.get("NSW", 0)) > 0 and int(r.params.get("IBRION", -1)) in (1, 2, 3) and not r.relaxed:
        if history is None:
            raise ValueError("结构优化未确认收敛，缺 reached required accuracy")
        r.notes.append("结构优化未确认收敛")


def _check_steps(r, cycles):
    limit = int(r.params.get("NSW", 0))
    if limit and cycles >= limit and int(r.params.get("IBRION", -1)) in (1, 2, 3):
        raise ValueError("优化达到 NSW，无法确认收敛，请提供同次 OUTCAR")


def _oszicar(r, stream):
    steps = cycles = 0
    for line in stream:
        m = re.match(r"\s*[A-Za-z][\w.+-]*:\s*(\d+)", line)
        if m:
            r.energy = None
            steps = int(m[1])
        elif re.match(r"\s*\d+\s+(?:F|T|E0)\s*=", line):
            cycles += 1
            match = re.search(r"\bE0\s*=\s*(\S+)", line)
            r.energy = _float(match[1]) if match else None
    if steps and steps >= int(r.params.get("NELM", 60)):
        raise ValueError("电子步达到 NELM，请核实收敛")
    _check_steps(r, cycles)
    r.notes.append("OSZICAR 精度有限，无法独立确认收敛")


def _xml(r, stream, *, cell=None, history=None):
    cycles = 0
    try:
        for _, node in ET.iterparse(stream):
            if cell is not None and (node.tag == "calculation" or
                                     (node.tag == "structure" and node.get("name") == "finalpos")):
                cell.xml(node)
            if node.tag in ("incar", "parameters"):
                for item in node.iter():
                    key = item.get("name")
                    if key == "SYSTEM" and item.text:
                        r.params.setdefault("XML_SYSTEM", item.text.strip())
                    if key in KEYS and item.text:
                        r.params[key] = item.text.strip()
            elif node.tag == "atominfo":
                for row in node.findall(".//array[@name='atomtypes']/set/rc"):
                    r.counts.append(int(row[0].text))
                    r.elements.append(row[1].text.strip())
                    if len(row) >= 5:
                        r.potentials.append(" ".join(row[4].text.split()))
            elif node.tag == "calculation":
                cycles += 1
                steps = node.findall("scstep")
                last = node.findtext("energy/i[@name='e_0_energy']")
                r.energy = _float(last) if last and cell is None else None
                # Some VASP versions store the entropy correction in the ionic E0 field.
                if steps and cell is None:
                    free = node.findtext("energy/i[@name='e_fr_energy']")
                    sc = steps[-1]
                    f = sc.findtext("energy/i[@name='e_fr_energy']")
                    e = sc.findtext("energy/i[@name='e_0_energy']")
                    if free and f and e:
                        r.energy = _float(free) + (_float(e) - _float(f))
                if history is not None:
                    value = node.findtext("energy/i[@name='e_fr_energy']")
                    history.append((cycles, {"E0": r.energy, "F": _float(value) if value else None}))
                n = len(steps)
                node.clear()
    except ET.ParseError as exc:
        raise ValueError(f"XML 不完整 {exc}") from exc
    if history is not None:
        r.notes.append("XML 未直接核实收敛，请核对末步")
        return
    if cycles and n >= int(r.params.get("NELM", 60)):
        raise ValueError("电子步达到 NELM，请核实收敛")
    _check_steps(r, cycles)
    r.notes.append("XML 未直接核实收敛，请核对末步")


def _true(value):
    return value.upper().strip(".") in ("TRUE", "T")


def _composition(r, *, by_site=False):
    if not r.elements and r.potentials:
        r.elements = [v.split()[1].split("_")[0] for v in r.potentials]
    for name in ("CONTCAR", "POSCAR"):
        p = _file(r.path, name)
        if not p:
            continue
        with _open(p) as stream:
            lines = [stream.readline().split("!")[0].split() for _ in range(7)]
        if not lines[5]:
            continue
        old = lines[5][0].isdigit()
        counts = list(map(int, lines[5 if old else 6]))
        elements = r.elements if old else [s.split("_")[0] for s in lines[5]]
        if (r.counts and r.counts != counts) or (r.elements and r.elements != elements):
            raise ValueError(f"{name} 组成冲突 {elements} {counts} / {r.elements} {r.counts}")
        r.counts, r.elements = counts, elements
    if not r.counts or min(r.counts) < 1 or len(r.elements) != len(r.counts):
        raise ValueError("缺元素或原子数，请核对 ions per type、TITEL 或同次 POSCAR/CONTCAR")
    if not by_site and len(set(r.elements)) != len(r.elements):
        raise ValueError("同一元素分为多类，请核对势与位点对应")


def _read(name, path):
    for s, reader in zip(SOURCES, (_outcar, _xml, _oszicar)):
        p = _file(path, s)
        if p:
            break
    else:
        raise ValueError("缺 OUTCAR、vasprun.xml 或 OSZICAR")
    r = Run(name, path, p, params=_incar(path))
    with _open(p) as stream:
        reader(r, stream)
    if r.energy is None:
        raise ValueError(f"{p.name} 缺末步 E0 或已截断")
    return _metadata(r)


def _metadata(r, *, by_site=False):
    path = r.path
    k = _file(path, "KPOINTS")
    if k:
        with _open(k) as stream:
            lines = [line.split() for line in stream]
        if len(lines) >= 4 and lines[1] == ["0"]:
            r.params["mesh"] = " ".join(lines[2][:1] + lines[3][:3] +
                                        (lines[4][:3] if len(lines) > 4 and lines[4] else ["0"]*3))
        else:
            r.notes.append("非自动网格，请核对 k 点")
    elif "KSPACING" not in r.params:
        r.notes.append("缺 k 网格")
    if not r.potentials:
        pot = _file(path, "POTCAR")
        if pot:
            with _open(pot) as stream:
                r.potentials = [" ".join(line.partition("=")[2].split()) for line in stream if "TITEL" in line]
    _composition(r, by_site=by_site)
    if r.potentials:
        if [v.split()[1].split("_")[0] for v in r.potentials] != r.elements:
            raise ValueError(f"赝势与元素不匹配 {r.potentials} / {r.elements}")
    else:
        r.notes.append("缺赝势 TITEL")
    if not any(key in r.params for key in ("XC", "GGA", "METAGGA")):
        r.notes.append("缺交换关联方法")
    if "ENCUT" not in r.params:
        r.notes.append("缺 ENCUT")
    if not any(key in r.params for key in ("LDAU", "LDAUTYPE", "LDAUU")):
        r.notes.append("未见 U 设置")
    if int(r.params.get("IBRION", -1)) == 0 and int(r.params.get("NSW", 0)) > 0:
        r.notes.append("分子动力学末步快照，不能据此判断稳定性")
    if r.relaxed:
        r.notes.append("结构收敛")
    if _true(r.params.get("LNONCOLLINEAR", "F")) or _true(r.params.get("LSORBIT", "F")):
        r.notes.append("非共线或 SOC，不按单轴核验磁序")
    elif len(r.moments) == sum(r.counts):
        init = _tokens(r.params.get("MAGMOM", ""))
        if len(init) != len(r.moments):
            r.notes.append("初始 MAGMOM 不完整，无法核对末步符号")
        else:
            pairs = [(i+1, x, y) for i, (x, y) in enumerate(zip(map(_float, init), r.moments)) if x]
            signs = "".join("+" if y > 0 else "-" if y < 0 else "0" for _, _, y in pairs)
            if pairs:
                r.notes.append(f"初始非零位点末步符号 {signs}")
                if not (all(x*y > 0 for _, x, y in pairs) or all(x*y < 0 for _, x, y in pairs)):
                    r.notes.append("警告：末步磁序与初始符号不符")
    else:
        r.notes.append("缺完整末步磁矩，标签仅按用户指定")
    return r


def _canonical(token):
    try:
        return round(_float(token), 9)
    except ValueError:
        return {"FALSE": "F", "TRUE": "T"}.get(token.upper().strip("."), token.upper())


def _signature(r, *, allow_missing_u=False):
    fields = {}
    for key, value in r.params.items():
        if key not in KEYS | {"mesh"} or key in ("MAGMOM", "NSW", "NELM", "IBRION", "ISPIN"):
            continue
        if key.startswith("LDAU") and key != "LDAU" and not _true(r.params.get("LDAU", "T")):
            continue
        vals = tuple(map(_canonical, _tokens(value)))
        if key in ("LDAUL", "LDAUU", "LDAUJ"):
            if len(vals) != len(r.elements):
                raise ValueError(f"{key} 数量与元素不符 {value}")
            vals = dict(zip(r.elements, vals))
        if key == "NELECT":
            vals = round(_float(value) / r.units, 8)
        if key == "METAGGA" and vals in (("F",), ("NONE",), ("--",)):
            continue
        fields[key] = vals
    if "mesh" in fields:
        fields.pop("KSPACING", None)
    if r.potentials:
        fields["TITEL"] = dict(zip(r.elements, r.potentials))
    if (r.path / "INCAR").is_file() or r.source.name.startswith(("OUTCAR", "vasprun")):
        for key in ("LHFCALC", "LDAU", "LSORBIT", "LNONCOLLINEAR", "LUSE_VDW"):
            fields.setdefault(key, ("F",))
        fields.setdefault("IVDW", (0,))
        fields.setdefault("METAGGA", ("NONE",))
    if _true(r.params.get("LDAU", "F")):
        fields.setdefault("LDAUTYPE", (2,))
        if "LDAUU" not in fields and not allow_missing_u:
            raise ValueError("启用 LDAU 但缺 LDAUU")
    return fields


def compare(runs, reference=None):
    rows, errors, known = [], [], {}
    for name, path in runs.items():
        try:
            r = _read(name, path)
            fields = _signature(r)
            fields["组成"] = r.formula
            for key, value in fields.items():
                prev, other = known.setdefault(key, (value, r))
                if prev != value:
                    msg = f"{other.name} / {name} {key} 不同 {prev} / {value}"
                    if key in ("EDIFF", "EDIFFG", "ISIF") or (key == "mesh" and other.units != r.units):
                        r.notes.append("请复核 " + msg)
                    else:
                        errors.append(msg)
            rows.append(r)
            print(f"{name}  {r.source}  E0={r.energy:.12g} eV  {r.formula} × {r.units}"
                  f"  {r.per_unit:.12g} eV/f.u.", *r.notes, sep="  ")
        except (ValueError, IndexError, EOFError, OSError) as exc:
            errors.append(f"{name} {path}  {exc}")
    if errors:
        raise ValueError("\n".join(errors) + "\n请核对同次计算文件与可比设置")
    for r in rows:
        missing = known.keys() - _signature(r).keys() - {"组成"}
        if missing:
            print(r.name, "缺少可比字段", *sorted(missing))
    if len({r.params.get("ISPIN") for r in rows}) > 1:
        print("警告：ISPIN 不一致或缺失，请核实自旋设置")
    if len({r.relaxed for r in rows}) > 1:
        print("警告：仅部分构型确认弛豫，请复查计算步骤")
    ref = min(rows, key=lambda r: r.per_unit) if reference is None else next(
        (r for r in rows if r.name == reference), None)
    if not ref:
        raise ValueError(f"参考态 {reference} 不存在，可选 {list(runs)}")
    print("参考态", ref.name, "，按最简化学式归一化。各字段首个已知值",
          {k: v for k, (v, _) in known.items() if k != "组成"})
    for r in rows:
        r.delta = (r.per_unit - ref.per_unit) * 1000
        print(f"{r.name}  ΔE={r.delta:.10g} meV/f.u.")
    return rows
