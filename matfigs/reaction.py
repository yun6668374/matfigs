"""One declared product unit, with an exact elemental balance."""
from dataclasses import dataclass
from fractions import Fraction
import math
import re

from .mag_levels import Level, Overlay, align
from .energy import Bar, analyze, composition
from .mag import _open, _read, _signature, _file, SOURCES


@dataclass
class Reaction:
    product: Bar
    reactants: list
    coeff: list
    method: str
    name: str = ""
    overlay: Overlay | None = None

    @property
    def formation(self):
        return len(self.product.counts) > 1 and all(len(r.counts) == 1 for r in self.reactants)

    @property
    def parts(self):
        return [float(c * Fraction(str(r.delta))) for r, c in zip(self.reactants, self.coeff)]

    @property
    def total(self):
        return math.fsum(self.parts)

    @property
    def change(self):
        value = self.product.delta - self.total
        return 0. if abs(value) <= 2 * math.ulp(max(abs(self.product.delta), abs(self.total))) else value

    @property
    def per_atom(self):
        return self.change / float(sum(self.product.counts.values()))


def balance(left, right):
    """Gauss-Jordan elimination, with the right coefficient fixed to one."""
    elements = set(right).union(*left)
    n = len(left)
    a = [[Fraction(d.get(k, 0)) for d in [*left, right]] for k in sorted(elements)]
    rank = 0
    for j in range(n):
        pivot = next((i for i in range(rank, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[pivot], a[rank] = a[rank], a[pivot]
        a[rank] = [x / a[rank][j] for x in a[rank]]
        for i, row in enumerate(a):
            if i != rank:
                a[i] = [x - row[j]*y for x, y in zip(row, a[rank])]
        rank += 1
    if any(row[-1] for row in a[rank:]):
        raise ValueError("反应无法守恒，请检查缺失元素和化学式 " + ", ".join(sorted(elements)))
    if rank < n:
        raise ValueError("配平不唯一，请用 --reactant 选择独立的反应物")
    coeff = [row[-1] for row in a[:n]]
    if not coeff or any(c <= 0 for c in coeff):
        raise ValueError("所选反应物不能以正系数组成产物")
    return coeff


def select(rows, key):
    matches = ([r for r in rows if key == r.name] or [r for r in rows if key == r.formula]
               or [r for r in rows if key == r.formula.split("(")[0]])
    if len(matches) != 1:
        raise ValueError(f"{key} 无唯一匹配，请从 {[r.name for r in rows]} 选择")
    return matches[0]


def solve(rows, product=None, reactants=()):
    if product:
        target = select(rows, product)
    else:
        compounds = [r for r in rows if len(r.counts) > 1]
        if len(compounds) != 1:
            raise ValueError(f"无法唯一确定产物，请用 --product 指定 {[r.name for r in rows]}")
        target = compounds[0]
    if reactants:
        left = [select(rows, k) for k in reactants]
    else:
        left = [r for r in rows if r is not target and len(r.counts) == 1
                and r.counts.keys() <= target.counts.keys()]
        if not left:
            left = [r for r in rows if r is not target]
    if target in left or not target.counts or any(not r.counts for r in left):
        raise ValueError("请指定不同的反应物和产物，均需 formula")
    if any(r.kind != "total" or r.unit != "eV/f.u." for r in [target, *left]):
        raise ValueError("反应配平需要各物种的每式单元总能")
    coeff = balance([r.counts for r in left], target.counts)
    return Reaction(target, left, coeff, target.method)


def add_products(result, rows, keys):
    """Balance each compound independently, sharing the elemental reference pool."""
    if not result.formation:
        raise ValueError("跨产物比较需要以组成单质为参考的形成能")
    main = result.product
    current = result.overlay or Overlay(main.name, (Level(main.name, result.change, None, main.formula),))
    levels = list(current.levels)
    used = [*result.reactants, main]
    pool = {next(iter(r.counts)): r for r in result.reactants}
    for key in keys:
        target = select(rows, key)
        if target is main or any(v.name == target.name and v.formula for v in levels):
            raise ValueError(f"重复产物 {key}")
        if len(target.counts) < 2:
            raise ValueError(f"{key} 需要化合物及完整组成")
        refs = []
        for element in target.counts:
            if element not in pool:
                options = [r for r in rows if set(r.counts) == {element}]
                if len(options) != 1:
                    raise ValueError(f"{key} 的 {element} 单质参考缺失或不唯一")
                pool[element] = options[0]
                used.append(options[0])
            refs.append(pool[element])
        other = Reaction(target, refs, balance([r.counts for r in refs], target.counts), target.method)
        used.append(target)
        levels.append(Level(target.name, other.change, None, target.formula))
        terms = " + ".join(f"{c} {r.formula}" for c, r in zip(other.coeff, refs))
        print(f"{terms} → {target.formula}  {other.change:.12g} eV/f.u.  {other.per_atom:.12g} eV/atom")
    result.overlay = Overlay(current.reference, tuple(levels))
    print("各产物按自身式单元计，不能据横线高低判断不同组成的相稳定性")
    return used


def verify(runs):
    known = {}
    u = []
    for r in runs:
        sig = _signature(r)

        def check(key, value):
            if known.setdefault(key, value) != value:
                raise ValueError(f"{r.name} 的 {key} 不一致 {known[key]} / {value}")

        for k in ("XC", "GGA", "METAGGA", "LHFCALC", "HFSCREEN", "AEXX", "LSORBIT",
                  "ENCUT", "IVDW", "LUSE_VDW", "LASPH"):
            if k in sig:
                check(k, sig[k])
        for el in r.elements:
            if el in sig.get("TITEL", {}):
                check("POTCAR " + el, sig["TITEL"][el])
            channel = sig.get("LDAUL", {}).get(el, -1)
            params = None
            if channel >= 0:
                params = (sig.get("LDAUTYPE"), channel, sig["LDAUU"][el], sig["LDAUJ"][el])
                if params[0] == (2,):
                    u.append(f"{el} Ueff = {params[2]-params[3]:g} eV")
            check("U " + el, params)
        print(r.name, r.source, "E0", r.energy, "eV/cell", "ISMEAR", r.params.get("ISMEAR", "?"), *r.notes)
    for key in ("GGA", "ENCUT", "TITEL"):
        if any(key not in _signature(r) for r in runs):
            print("请核实未完整提供的计算设置", key)
    method = known.get("XC", known.get("GGA", ("",)))[0]
    if method == "PE":
        method = "PBE"
    if known.get("METAGGA", ("NONE",))[0] != "NONE":
        method = known["METAGGA"][0]
    if known.get("LHFCALC") == ("T",):
        method = "Hybrid"
    if u and method:
        method += "+U"
    info = [str(method), *dict.fromkeys(u)]
    if "ENCUT" in known:
        info.append(f"{known['ENCUT'][0]:g} eV")
    return "    /    ".join(filter(None, info))


def read_reaction(args):
    path = args.source
    runs = {}
    hints = {}
    magnetic = getattr(args, "mag_dir", None)
    if path.is_dir():
        exclude = magnetic.resolve() if magnetic and magnetic.resolve().is_relative_to(path.resolve()) else None
        if exclude == path.resolve():
            raise ValueError("请分别指定反应物种目录与磁构型目录")
        if args.unit or args.column:
            raise ValueError("目录自动读取 E0，--unit 和 --column 仅用于表格")
        rows = []
        for folder in sorted([path, *(p for p in path.rglob("*") if p.is_dir())]):
            if exclude and folder.resolve().is_relative_to(exclude):
                continue
            if not any(_file(folder, s) for s in SOURCES):
                continue
            key = folder.relative_to(path).as_posix()
            try:
                run = runs[key] = _read(key, folder)
            except (ValueError, EOFError) as exc:
                raise ValueError(f"{folder}：{exc}") from exc
            formula = "".join(k + (str(n) if n != 1 else "") for k, n in run.formula.items())
            # Use molecular notation only when explicitly identified in metadata
            # and the molecule accounts for the whole cell.
            incar = _file(folder, "INCAR")
            if incar and run.units > 1:
                with _open(incar) as stream:
                    for line in stream:
                        if not re.match(r"^\s*SYSTEM\s*=", line, re.I):
                            continue
                        if not re.search(r"\b(isolated|molecule|molecular)\b", line, re.I):
                            continue
                        full = "".join(k + (str(n) if n != 1 else "")
                                       for k, n in zip(run.elements, run.counts))
                        if re.search(r"\b"+re.escape(full)+r"\b", line):
                            hints[key] = full
            rows.append(Bar(key, formula, composition(formula), run.units, run.per_unit, "", unit="eV/f.u."))
    else:
        rows = analyze(path, unit=args.unit, norm="fu", columns=args.column)
    if not rows:
        raise ValueError(f"{path} 未找到可用计算，需 OUTCAR、vasprun.xml 或 OSZICAR 和组成")
    assigned = set()
    for spec in args.species:
        name, _, formula = spec.partition("=")
        matches = [r for r in rows if r.name == name] or [r for r in rows if r.formula == name]
        if len(matches) != 1 or id(matches[0]) in assigned:
            raise ValueError(f"--species 需要唯一 标签=化学式，候选 {[r.name for r in rows]}")
        assigned.add(id(matches[0]))
        r = matches[0]
        counts = composition(re.sub(r"\((s|g|l|aq)\)$", "", formula))
        if not counts or counts.keys() != r.counts.keys():
            raise ValueError(f"{name} 元素与 {formula} 不符")
        ratios = {counts[k]/v for k, v in r.counts.items()}
        if len(ratios) != 1:
            raise ValueError(f"{formula} 与实际组成不符")
        ratio = ratios.pop()
        r.delta *= float(ratio)
        r.formula, r.counts = formula, counts
    for row in rows:
        if row.name in hints and id(row) not in assigned:
            row.formula = hints[row.name]
            row.counts = composition(row.formula)
            row.delta = runs[row.name].energy
            print(row.name, "按 SYSTEM 分子标记与实际胞组成采用", row.formula)
    result = solve(rows, args.product, args.reactant)
    result.name = args.product_name
    if runs:
        result.method = verify([runs[r.name] for r in [*result.reactants, result.product]])
    for c, r, part in zip(result.coeff, result.reactants, result.parts):
        print(c, r.formula, "×", r.delta, "=", part, "eV")
    print("反应物", f"{result.total:.12g}", "产物", result.product.formula, result.product.delta,
          "形成能" if result.formation else "反应能", f"{result.change:.12g} eV/f.u.",
          f"{result.per_atom:.12g} eV/atom")
    if magnetic:
        result.overlay = align(result, magnetic, args.mag_reference, runs.get(result.product.name))
    if getattr(args, "compare_product", None):
        selected = add_products(result, rows, args.compare_product)
        if runs:
            result.method = verify([runs[r.name] for r in selected])
    return result
