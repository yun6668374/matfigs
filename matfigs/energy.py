"""Energy tables. The declared formula defines one formula unit."""
import csv
from decimal import Decimal, InvalidOperation
from dataclasses import dataclass
from fractions import Fraction
import math
import re
import shlex
import sys

SCALE = {"eV": 1, "meV": Fraction(1, 1000), "Ha": Fraction("27.211386246"), "Ry": Fraction("13.605693123")}
BASES = ("cell", "atom", "fu")


@dataclass
class Bar:
    name: str
    formula: str
    counts: dict
    fu: Fraction | None
    delta: Fraction | float
    method: str
    kind: str = "total"
    unit: str = ""
    ref: str = ""


def number(text):
    try:
        value = Decimal(text.replace("D", "E").replace("d", "e").replace("−", "-"))
    except InvalidOperation as exc:
        raise ValueError(f"无效数值 {text!r}") from exc
    if not value.is_finite() or abs(value.adjusted()) > 308:
        raise ValueError(f"数值超出范围 {text}")
    return Fraction(value)


def composition(formula):
    counts = {}
    pos = 0
    while pos < len(formula):
        match = re.compile(r"([A-Z][a-z]?)(\d+(?:\.\d+)?|\.\d+)?").match(formula, pos)
        if not match or Fraction(match[2] or "1") <= 0:
            raise ValueError(f"请用展开的化学式和正计量数，收到 {formula}")
        el = match[1]
        counts[el] = counts.get(el, 0) + Fraction(match[2] or "1")
        pos = match.end()
    return counts


def records(path, columns):
    lines = [s.strip(" \r\n") for s in path.read_text(encoding="utf-8-sig").splitlines()
             if s.strip() and not s.lstrip().startswith("#")]
    if len(lines) < 2:
        raise ValueError("需要表头和至少一条能量记录")
    sep = next((c for c in "\t,;" if c in lines[0]), None)
    reader = csv.reader(lines, delimiter=sep, skipinitialspace=True) if sep else map(shlex.split, lines)
    header = [s.strip() for s in next(reader)]
    if len(set(header)) != len(header):
        raise ValueError(f"重复列名 {header}")
    aliases = {"name": "label", "标签": "label", "化学式": "formula", "能量": "energy",
               "单位": "unit", "方法": "method", "composition": "formula", "z": "fu"}
    names = [aliases.get(s.lower(), s.lower()) for s in header]
    for spec in columns:
        key, _, col = spec.partition("=")
        if key not in ("label", "energy", "formula", "unit", "fu", "method") or col not in header:
            raise ValueError(f"无法映射 {spec}，表头 {header}")
        names[header.index(col)] = key
    embedded = None
    for j, field in enumerate(header):
        match = re.fullmatch(r"(?:[Ee]nergy|能量)\s*[\[(]([^)\]]+)[)\]]", field)
        if match:
            names[j] = "energy"
            embedded = match[1]
    if "energy" not in names or len(set(names)) != len(names):
        raise ValueError(f"需要唯一 energy 列且字段不能重复，收到 {names}，可用 --column energy=列名")
    for i, fields in enumerate(reader, 1):
        if len(fields) != len(names):
            raise ValueError(f"记录 {i} 有 {len(fields)} 列，期望 {len(names)}")
        row = dict(zip(names, (s.strip() for s in fields)))
        if embedded:
            if row.get("unit") and row["unit"] != embedded:
                raise ValueError("表头与行内单位冲突")
            row["unit"] = embedded
        yield row


def analyze(path, *, unit=None, norm=None, output_unit="eV", reference=None, mu=(), columns=()):
    refs = {}
    for item in mu:
        el, _, value = item.partition("=")
        if not re.fullmatch("[A-Z][a-z]?", el) or el in refs:
            raise ValueError(f"请给出唯一元素参考能 元素=eV/atom，收到 {item}")
        refs[el] = number(value)
    target = norm
    rows = []
    try:
        for row in records(path, columns):
            formula = row.get("formula", "")
            counts = composition(formula)
            name = row.get("label") or formula
            if not name:
                raise ValueError("需要 label 或 formula")
            raw = row.get("unit") or unit
            if not raw or (unit and raw != unit):
                raise ValueError(f"单位缺失或冲突 {raw}，请核对 unit 或 --unit，如 eV/cell")
            u, _, base = raw.replace("f.u.", "fu").partition("/")
            if u not in SCALE or base not in BASES:
                raise ValueError(f"收到 {raw}，需要 {list(SCALE)} 之一及 /cell、/atom 或 /fu")
            z = number(row["fu"]) if row.get("fu") else None
            if z is not None and z <= 0:
                raise ValueError("fu 必须为正")
            if target is None:
                target = base
            elif norm is None and target != base:
                raise ValueError("分母不一致，请用 --norm 指定目标")
            factors = {"fu": Fraction(1), "cell": z, "atom": 1/sum(counts.values()) if counts else None}
            energy = number(row["energy"]) * SCALE[u]
            if base != target:
                if not factors[base] or not factors[target]:
                    raise ValueError("换算涉及 cell 需 fu，涉及 atom 需 formula")
                energy = energy / factors[base] * factors[target]
            rows.append(Bar(name, formula, counts, z, energy, row.get("method", "")))
    except (csv.Error, ValueError) as exc:
        raise ValueError(f"{path} 记录 {len(rows)+1}：{exc}") from exc

    methods = {r.method for r in rows}
    if len(methods) > 1:
        raise ValueError(f"method 不一致 {methods}，请按方法分表")
    print("方法", rows[0].method or "未注明", "请核实计算设置、能量定义及参考的可比性", file=sys.stderr)
    kind, ref = "total", ""
    elements = set().union(*(r.counts for r in rows))
    if reference is not None:
        matches = [r for r in rows if r.name == reference]
        if len(matches) != 1 or refs:
            raise ValueError("请指定唯一参考行，不能同时使用元素参考")
        a = matches[0]

        def amounts(r):
            if not r.counts or (target == "cell" and not r.fu):
                raise ValueError("相对能需 formula，按胞比较还需 fu")
            factor = {"fu": 1, "atom": 1/sum(r.counts.values()),
                      "cell": r.fu}[target]
            return {k: v*factor for k, v in r.counts.items()}

        if any(amounts(r) != amounts(a) for r in rows):
            raise ValueError("归一化后组成不同，不能直接相减")
        kind, ref = "relative", reference
        zero = a.delta
        for r in rows:
            r.delta -= zero
    elif refs:
        missing = elements - refs.keys()
        if missing or any(not r.counts or (target == "cell" and not r.fu) for r in rows):
            print(f"缺少元素参考 {sorted(missing)} 或 formula、每胞 fu，仅画总能", file=sys.stderr)
        else:
            kind = "formation"
            ref = ", ".join(f"{k}={float(refs[k])}" for k in sorted(elements)) + " eV/atom"
            for r in rows:
                basis = sum(n*refs[k] for k, n in r.counts.items())
                if target == "atom":
                    basis /= sum(r.counts.values())
                elif target == "cell":
                    basis *= r.fu
                r.delta -= basis
    for r in rows:
        r.kind, r.ref = kind, ref
        r.unit = output_unit + "/" + ("f.u." if target == "fu" else target)
        r.delta = float(r.delta / SCALE[output_unit])
        if not math.isfinite(r.delta):
            raise ValueError(f"{r.name} 换算溢出")
    return rows
