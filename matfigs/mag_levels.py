"""Align internally comparable magnetic differences to one reaction product."""
from dataclasses import dataclass
import re

from .mag import _signature, compare, discover


@dataclass(frozen=True)
class Level:
    name: str
    energy: float     # eV per declared product unit
    delta: float | None   # meV for magnetic states only
    formula: str = ""


@dataclass(frozen=True)
class Overlay:
    reference: str
    levels: tuple[Level, ...]


def reference_name(names, requested, product):
    # Match whole magnetic labels only. In particular, AFM must not match G-AFM.
    system = product.params.get("SYSTEM", "") if product else ""
    recorded = product.params.get("OUTCAR_SYSTEM", "") if product else ""
    sources = [system, recorded, product.params.get("XML_SYSTEM", "") if product else ""]
    matches = []
    for name in names:
        pattern = re.escape(name)
        if re.fullmatch("[ACG]-AFM", name):
            pattern = name[0] + "[-_ ]?AFM"
        if any(re.search(r"(?<![\w-])" + pattern + r"(?![\w-])", value, re.I) for value in sources):
            matches.append(name)
    system = " / ".join(dict.fromkeys(filter(None, sources)))
    if requested is not None:
        if requested not in names:
            raise ValueError(f"磁基准 {requested} 不存在，可选 {list(names)}")
        if len(matches) == 1 and requested != matches[0]:
            raise ValueError(f"产物 SYSTEM 匹配 {matches[0]}，与 --mag-reference {requested} 冲突")
        return requested
    if len(matches) != 1:
        raise ValueError(f"产物 SYSTEM {system!r} 无法唯一匹配磁构型，请用 --mag-reference 指定 {list(names)}")
    print("按产物 SYSTEM 对齐", system, "→", matches[0])
    return matches[0]


def check_settings(product, rows):
    # The static anchor may have different sampling and relaxation settings.
    # Within the magnetic series compare() enforces the stricter energy checks.
    if product is None:
        print("表格未提供计算参数，需自行核实产物与磁构型的相、方法和能量定义一致")
        return
    baseline = _signature(product)
    separate = {"mesh", "KSPACING", "ISMEAR", "SIGMA", "EDIFF", "EDIFFG", "ISIF"}
    differences = set()
    for row in rows:
        fields = _signature(row)
        for key in fields.keys() & baseline.keys():
            if fields[key] != baseline[key]:
                detail = f"{key} {baseline[key]} / {fields[key]}"
                if key not in separate:
                    raise ValueError(f"产物与磁构型 {row.name} 设置冲突 {detail}")
                differences.add(detail)
        for key in ("GGA", "ENCUT", "TITEL", "LDAU"):
            if key not in fields or key not in baseline:
                differences.add(f"{key} 信息不全")
        if row.params.get("ISPIN") != product.params.get("ISPIN"):
            differences.add("ISPIN 不一致或缺失")
    if differences:
        print("请复核产物与磁构型的差异，仅转移组内能差：", *sorted(differences))


def align(result, directory, requested, product):
    runs = discover(directory, labels_from_path=True)
    if len(runs) < 2:
        raise ValueError("--mag-dir 需要至少两个构型才能比较，单个产物请省略 --mag-dir")
    reference = reference_name(runs, requested, product)
    rows = compare(runs, reference)
    base = next(row for row in rows if row.name == reference)
    counts = result.product.counts
    formula = base.formula
    if counts.keys() != formula.keys() or len({counts[k]/formula[k] for k in counts}) != 1:
        raise ValueError(f"产物 {result.product.formula} 与磁构型组成 {formula} 不符")
    factor = float(sum(counts.values()) / sum(formula.values()))
    check_settings(product, rows)
    shift = result.product.delta - base.per_unit * factor
    print(f"磁基准 {reference}，磁目录每最简式 × {factor:g}，"
          f"产物 − 磁基准 = {shift*1000:+.9g} meV/产物式单元")
    levels = []
    for row in rows:
        delta = row.delta * factor
        value = result.change + delta / 1000
        print(f"{row.name}  对齐后 {value:.12g} eV/f.u.  ΔE={delta:+.10g} meV/f.u.")
        levels.append(Level(row.name, value, delta))
    return Overlay(reference, tuple(levels))
