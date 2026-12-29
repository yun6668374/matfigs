"""Match valence-density ACF populations to CHGCAR sites."""
import re
import sys

import numpy as np

from .mag import _open


def nearby(folder, name):
    return next((p for p in (folder/name, folder/(name+".gz")) if p.is_file()), None)


def number(value):
    result = float(value.replace("D", "E").replace("d", "e"))
    if not np.isfinite(result):
        raise ValueError(f"非有限数值 {value}")
    return result


def potentials(path, counts):
    species, individual, combined = [], [], []
    with _open(path) as stream:
        for line in stream:
            match = re.search(r"VRHFIN\s*=\s*([^:\s]+)", line)
            if match:
                species.append(match[1])
            if "ions per type" in line and "=" in line:
                if list(map(int, line.split("=")[-1].split())) != counts:
                    raise ValueError("OUTCAR 原子分组与 CHGCAR 不符")
            if "ZVAL" in line and "=" in line:
                fields = line.split("ZVAL")[-1].partition("=")[2].split()
                if "POMASS" in line and fields:
                    individual.append(number(fields[0]))
                elif len(fields) == len(counts):
                    combined = list(map(number, fields))
            if "Iteration " in line:
                break
    if combined and individual and not np.allclose(combined, individual, atol=.0001):
        raise ValueError("OUTCAR 的 ZVAL 记录冲突")
    return species, combined or individual


def populations(path, positions, lattice, electrons):
    inverse = np.linalg.inv(lattice)
    values = np.full(len(positions), np.nan)
    header = False
    total = vacuum = None
    with _open(path) as stream:
        for line in stream:
            fields = line.upper().split()
            if not fields or line.strip().startswith("---"):
                continue
            if fields[0] == "#":
                header = fields[1:5] == ["X", "Y", "Z", "CHARGE"]
            elif fields[0].isdigit():
                if not header or len(fields) < 5:
                    raise ValueError("需要 ACF 表头 # X Y Z CHARGE 和完整数据行")
                xyz = np.array(list(map(number, fields[1:4])))
                delta = positions - xyz @ inverse
                residual = (delta - np.rint(delta)) @ lattice
                hits = np.flatnonzero(np.linalg.norm(residual, axis=1) <= .002)
                if len(hits) != 1 or np.isfinite(values[hits[0]]):
                    raise ValueError(f"ACF 行 {fields[0]} 无法唯一匹配 CHGCAR 位点（0.002 Å）")
                values[hits[0]] = number(fields[4])
            elif "VACUUM CHARGE" in line.upper():
                vacuum = number(fields[-1])
            elif "NUMBER OF ELECTRONS" in line.upper():
                total = number(fields[-1])
    if not np.isfinite(values).all():
        raise ValueError(f"ACF 仅匹配 {np.isfinite(values).sum()}/{len(values)} 个位点")
    # Standard ACF rows are rounded to four decimal places.
    tolerance = .002 + len(values)*.00005
    summed = values.sum() + (vacuum or 0.)
    if abs(summed-electrons) > tolerance or total is not None and abs(total-electrons) > tolerance:
        raise ValueError(f"ACF 电子数不符（位点加真空 {summed:g}，表尾 {total}，"
                         f"CHGCAR {electrons:g}），请核对同次价电子密度积分")
    return values


def annotate(args, a, atoms, counts, electrons):
    folder = args.source if args.source.is_dir() else args.source.parent
    if args.no_bader:
        if args.zval:
            raise ValueError("--no-bader 与 --zval 不能同时使用")
        return atoms, None
    path = args.acf or nearby(folder, "ACF.dat")
    if path is None:
        print("未找到 ACF.dat，跳过净电荷标注", file=sys.stderr)
        return atoms, None
    try:
        names = [name for name, _ in atoms]
        manual = {}
        for item in args.zval or []:
            key, sep, value = item.partition("=")
            if not sep or key in manual or key not in names:
                raise ValueError(f"--zval 应逐元素唯一指定，收到 {item}")
            manual[key] = number(value)
        if manual:
            missing = set(names) - manual.keys()
            if missing:
                raise ValueError(f"--zval 缺少 {sorted(missing)}")
            z = np.array([manual[name] for name in names])
            source = "--zval"
        else:
            source = nearby(folder, "OUTCAR")
            if not source:
                raise ValueError("缺 OUTCAR，请用 --zval 逐元素指定价电子数")
            species, vals = potentials(source, counts)
            if len(vals) != len(counts):
                raise ValueError("OUTCAR 缺完整 ZVAL，请用 --zval 指定")
            if species:
                if len(species) != len(counts):
                    raise ValueError("OUTCAR 元素组数不匹配")
                inferred = list(np.repeat(species, counts))
                if any(name and name.split("_")[0] != symbol for name,symbol in zip(names,inferred)):
                    raise ValueError("OUTCAR 元素顺序与 CHGCAR 不符")
                if not any(names):
                    names = inferred
                    atoms = list(zip(names, [p for _,p in atoms]))
            z = np.repeat(vals, counts)
        if not all(names) or np.any(z <= 0):
            raise ValueError("需要元素名和正的 ZVAL")
        positions = np.array([p for _,p in atoms])
        q = z - populations(path, positions, a, electrons)
        print(f"Bader {path}  ZVAL={source}  Q(e)={q.tolist()}")
        return atoms, q
    except (ValueError, OSError, EOFError) as exc:
        if args.acf or args.zval:
            raise ValueError(f"{path} 不能标注净电荷，{exc}") from exc
        print(f"跳过 Bader 标注，{exc}", file=sys.stderr)
        return atoms, None
