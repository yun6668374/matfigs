"""Shared command line for installed and portable entry points."""
import argparse
import os
from pathlib import Path
import sys
import platform
from importlib import import_module

from matfigs import __version__


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(2, f"参数错误：{message}\n用 {self.prog} --help 查看用法。\n")


def doctor():
    print(f"Python {platform.python_version()}  {sys.executable}")
    ok = sys.version_info >= (3, 12)
    if not ok:
        print("请使用 Python 3.12 或更高版本。")
    for name, minimum in (("numpy", "1.26.4"), ("matplotlib", "3.8.4")):
        try:
            version = import_module(name).__version__
            print(f"{name} {version}")
            from numpy.lib import NumpyVersion
            if NumpyVersion(version) < minimum:
                print(f"请将 {name} 升级至 {minimum} 或更高版本。")
                ok = False
        except Exception as exc:
            print(f"{name} 不可用，请加载相应 Python 环境（{exc}）")
            ok = False
    if ok:
        try:
            from matfigs.band_plot import available_fonts
            cjk, serif = available_fonts()
            print("PPT 中文字体：", cjk or "缺失，自动使用英文标注 (DejaVu Sans)")
            print("paper 字体：", serif or "缺失")
            ok = bool(serif)
        except Exception as exc:
            print(f"字体检测失败：{exc}")
            ok = False
    else:
        print("请先准备符合版本要求的环境，再运行 doctor 检查字体。")
    return 0 if ok else 1


def main():
    # Windows pipes can use a legacy code page even when the console uses UTF-8.
    if os.name == "nt" and (sys.flags.ignore_environment or not os.getenv("PYTHONIOENCODING")):
        for stream in (sys.stdout, sys.stderr):
            if hasattr(stream, "reconfigure") and not stream.isatty():
                stream.reconfigure(encoding="utf-8", errors="backslashreplace")
    prog = {"matfigs.py": "python matfigs.py", "__main__.py": "python -m matfigs"}.get(
        Path(sys.argv[0]).name, "matfigs")
    parser = Parser(prog=prog, description="离线绘制 VASP 能带、态密度、两联图、收敛曲线、磁构型相对能量与光谱",
                    epilog="每次输出一个新 PNG 或 PDF。默认 ppt，可指定一次 --style paper。"
                           "用 %(prog)s 子命令 --help 查看示例。", allow_abbrev=False)
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(required=True, dest="command")
    commands.add_parser("doctor", help="检查 Python、绘图依赖和字体")
    band = commands.add_parser("band", help="普通或全部能带（eV）", allow_abbrev=False,
                               description="读取同一目录的 EIGENVAL、路径 KPOINTS 和 POSCAR。"
                                           "默认普通能带，金属不标带隙。",
                               epilog="示例：%(prog)s ./band --style paper -o band.pdf")
    band.add_argument("source", type=Path, help="计算目录或该目录中的 EIGENVAL")
    band.add_argument("--full", action="store_true", help="显示全部能带和所有可用通道，包含深能级")
    band.add_argument("--fermi", type=float, help="金属的费米能级，使用 EIGENVAL 原始能量标尺（eV）")
    band.add_argument("--style", action="append", choices=("ppt", "paper"), help="只选一次，默认 ppt")
    band.add_argument("-o", "--output", required=True, type=Path, help="新文件路径（PNG 或 PDF）")
    dos = commands.add_parser("dos", help="总态、元素、轨道或组合 DOS（states/eV）",
                              description="默认总态密度。投影需要位点与投影数据，不能从总态反推。",
                              epilog="示例：%(prog)s ./dos --orbitals -o orbitals.png", allow_abbrev=False)
    projection = dos.add_mutually_exclusive_group()
    projection.add_argument("--pdos", action="store_true", help="按元素汇总位点和全部投影轨道")
    projection.add_argument("--combined", action="store_true", help="组合总态与轨道分波态密度")
    projection.add_argument("--orbitals", action="store_true", help="按元素分面显示轨道投影和")
    dos.add_argument("--structure", type=Path, help="DOSCAR 的同次计算结构，默认 POSCAR 或 CONTCAR")
    dos.add_argument("--components", type=int, choices=(1, 2, 4), help="DOSCAR 每轨道分量数，4 只取电荷")
    dos.add_argument("source", type=Path, help="DOSCAR、vasprun.xml 或目录（优先 XML）")
    dos.add_argument("--fermi", type=float, help="同次计算原始能量标尺的 EF (eV)")
    dos.add_argument("--threshold", type=float, default=0., help="无占据数据时的 DOS 阈值 (states/eV)")
    dos.add_argument("--window", type=float, nargs=2, help="相对绘图零点的能量窗口 (eV)")
    dos.add_argument("--style", action="append", choices=("ppt", "paper"), help="默认 ppt")
    dos.add_argument("-o", "--output", required=True, type=Path, help="新 PNG 或 PDF")
    combo = commands.add_parser("combo", help="共享能量轴的能带和总 DOS",
                                description="默认按 VBM 对齐。金属需指定 --reference fermi 和已核实的 --dos-shift。",
                                epilog="示例：%(prog)s --band-dir ./bands --dos-dir ./static -o combo.png",
                                allow_abbrev=False)
    combo.add_argument("--layout", choices=("pair", "quad"), default="pair")
    combo.add_argument("--optics", type=Path, help="四联吸收谱，默认使用 DOS 同一 XML")
    combo.add_argument("--block", type=int, help="动态介电响应序号，从 1 起")
    combo.add_argument("--components", nargs="+", choices=("xx", "yy", "zz"))
    combo.add_argument("--compare-spins", action="store_true", help="已核实磁态，允许不同通道数分开展示")
    combo.add_argument("--band-dir", type=Path, required=True, help="含 POSCAR、KPOINTS 和 EIGENVAL，四联也支持 vasprun.xml")
    combo.add_argument("--dos-dir", type=Path, required=True, help="DOS 目录或 XML、DOSCAR 文件")
    combo.add_argument("--structure", type=Path, help="DOS 同次计算结构")
    combo.add_argument("--reference", choices=("vbm", "fermi"), default="vbm",
                       help="按 VBM 对齐，或在对齐后以 DOS 的 EF 为零")
    combo.add_argument("--dos-vbm", type=float, help="独立核实的 DOS 侧 VBM（原始 eV）")
    combo.add_argument("--dos-shift", type=float, help="将 DOS 转为能带能标所加的已知偏移（eV）")
    combo.add_argument("--window", type=float, nargs=2, help="相对零点的共享能窗（eV）")
    combo.add_argument("--style", action="append", choices=("ppt", "paper"), help="默认 ppt")
    combo.add_argument("-o", "--output", required=True, type=Path, help="新 PNG 或 PDF")
    conv = commands.add_parser("conv", help="OSZICAR 单次计算能量变化",
                               description="默认自动选步。相对末值，电子步用 eV/胞，离子步用 meV/胞。不能判定力收敛。",
                               epilog="示例：%(prog)s ./relax --steps ionic --style paper -o ionic.pdf",
                               allow_abbrev=False)
    conv.add_argument("source", type=Path, help="目录或 OSZICAR 文件")
    conv.add_argument("--steps", choices=("auto", "electronic", "ionic"), default="auto",
                      help="自动选择，或指定电子步、离子步")
    conv.add_argument("--field", choices=("E", "E0", "F"), help="电子 E 或离子 E0、F")
    conv.add_argument("--segment", type=int, help="从 1 起的电子循环或离子段，默认最后一段")
    conv.add_argument("--style", action="append", choices=("ppt", "paper"), help="默认 ppt")
    conv.add_argument("-o", "--output", required=True, type=Path, help="新 PNG 或 PDF")
    optics = commands.add_parser("optics", help="动态介电函数 → 吸收谱（cm⁻¹）或反射谱（无量纲）", allow_abbrev=False,
                                 epilog="示例：%(prog)s ./optical --reflectance --normal z --n0 1 --angle 0 -o R.png")
    optics.add_argument("source", type=Path, help="目录或 vasprun.xml、OUTCAR，支持 gzip")
    optics.add_argument("--block", type=int, help="介电响应序号，从 1 起，多组必选")
    optics.add_argument("--components", nargs="+", choices=("xx", "yy", "zz"), help="默认全部可用对角分量，反射仅取横向")
    optics.add_argument("--reflectance", action="store_true", help="单界面反射率，明确采用介电张量对角近似")
    optics.add_argument("--normal", choices=list("xyz"), help="表面法向，反射必选")
    optics.add_argument("--n0", type=float, help="入射介质实折射率，反射必选")
    optics.add_argument("--angle", type=float, help="相对法线的角度，反射必选，正入射填 0")
    optics.add_argument("--plane-axis", choices=list("xyz"), help="斜入射面内切向轴，该轴对应 p，另一横轴对应 s")
    optics.add_argument("--style", action="append", choices=("ppt", "paper"), help="默认 ppt")
    optics.add_argument("-o", "--output", required=True, type=Path, help="新 PNG 或 PDF")
    mag = commands.add_parser("mag", help="磁构型相对能量、局域磁矩、体积、键长键角或优化收敛", allow_abbrev=False,
                              epilog="示例：%(prog)s ./mag --check 或 %(prog)s --case x=./a --case y=./b -o compare.png")
    mag.add_argument("source", nargs="?", type=Path, help="计算根目录")
    mag.add_argument("--recursive", action="store_true", help="递归查找")
    mag.add_argument("--case", action="append", default=[], help="标签=计算目录，可重复")
    mag.add_argument("--reference", help="能量零点或体积差基准，分别默认最低能量或首项")
    mag.add_argument("--plots", choices=["energy", "moments", "volume", "bonds", "relax"], default="energy")
    mag.add_argument("--field", choices=["E0", "F"], help="relax 离子能量，默认优先 E0")
    mag.add_argument("--energy-source", choices=["OUTCAR", "vasprun.xml", "OSZICAR"],
                     help="relax 指定各目录中的能量来源")
    mag.add_argument("--center", help="键角中心元素或全局编号，逗号分隔")
    mag.add_argument("--neighbor", help="近邻元素或全局编号，逗号分隔，默认全部")
    shell = mag.add_mutually_exclusive_group()
    shell.add_argument("--nearest", type=int, help="每个中心取最近 N 个周期像")
    shell.add_argument("--cutoff", type=float, help="纳入半径内全部近邻 (Å)")
    mag.add_argument("--volume-unit", choices=["cell", "fu"], help="同大小默认整胞，不同大小默认每化学式单元")
    select = mag.add_mutually_exclusive_group()
    select.add_argument("--elements", help="磁矩元素，如 Ni,O")
    select.add_argument("--sites", help="磁矩全局原子编号，如 5-8,2")
    mag.add_argument("--component", choices=["x", "y", "z"], help="磁矩分量，默认全部")
    mag.add_argument("--style", action="append", choices=("ppt", "paper"), help="默认 ppt")
    mag.add_argument("--page", help="PPT 页码，如 01 / 06")
    action = mag.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true", help="只检查，不写图")
    action.add_argument("-o", "--output", type=Path, help="新 PNG 或 PDF")
    args = parser.parse_args()
    os.environ["MPLBACKEND"] = "Agg"
    if args.command == "doctor":
        parser.exit(doctor())
    if args.style and len(args.style) != 1:
        commands.choices[args.command].error("--style 只能指定一次")
    style = args.style[0] if args.style else "ppt"
    source = getattr(args, "source", None)
    command = commands.choices[args.command]
    if args.output and args.output.suffix.lower() not in (".png", ".pdf"):
        command.error(f"请用 -o 指定 .png 或 .pdf 新文件，收到 {args.output}")
    if args.command == "band":
        if source.is_file() and source.name == "EIGENVAL":
            source = source.parent
        elif not source.is_dir():
            band.error(f"请提供已有目录或 EIGENVAL 文件，收到 {source}")
    try:
        if args.command == "mag":
            from matfigs.mag import compare, discover
            runs = discover(source, args.case, args.recursive, labels_from_path=args.plots == "relax")
            if args.volume_unit and args.plots != "volume":
                raise ValueError("--volume-unit 需要 --plots volume")
            if args.plots != "bonds" and any(v is not None for v in
                    (args.center, args.neighbor, args.nearest, args.cutoff)):
                raise ValueError("中心与近邻参数需要 --plots bonds")
            if args.plots != "relax" and (args.field or args.energy_source):
                raise ValueError("--field 和 --energy-source 需要 --plots relax")
            if args.plots == "moments":
                from matfigs.moments import read_moments, moment_figure
                if args.reference is not None:
                    raise ValueError("--reference 仅用于 energy")
                matrix = read_moments(runs, args.elements, args.sites, args.component)
                if not args.check:
                    from matfigs.mag_plot import render_mag
                    render_mag(matrix, args.output, style, page=args.page, draw=moment_figure)
                    print(f"{style} → {args.output}")
                return
            if any(v is not None for v in (args.elements, args.sites, args.component)):
                raise ValueError("位点和分量筛选需要 --plots moments")
            if args.plots == "relax":
                from matfigs.relax import traces, figure
                if args.reference is not None:
                    raise ValueError("relax 逐构型末步归零，不使用 --reference")
                result = traces(runs, args.field, args.energy_source)
                if not args.check:
                    from matfigs.mag_plot import render_mag
                    render_mag(result, args.output, style, page=args.page, draw=figure)
                    print(f"{style} → {args.output}")
                return
            if args.plots == "bonds":
                from matfigs.bonds import bonds, figure
                if args.reference is not None:
                    raise ValueError("键长和键角不使用 --reference")
                result = bonds(runs, args.center, args.neighbor, args.nearest, args.cutoff)
                if not args.check:
                    from matfigs.mag_plot import render_mag
                    render_mag(result, args.output, style, page=args.page, draw=figure)
                    print(f"{style} → {args.output}")
                return
            if args.plots == "volume":
                from matfigs.volume import volumes
                rows = volumes(runs, args.volume_unit, args.reference)
            else:
                rows = compare(runs, args.reference)
            if not args.check:
                from matfigs.mag_plot import render_mag
                render_mag(rows, args.output, style, args.reference, args.page)
                print(f"{style} → {args.output}")
            return
        if args.command == "optics":
            from matfigs.optics import read_optics, render_optics
            if args.reflectance:
                from matfigs.optics import read_reflectance
                spectrum = read_reflectance(source, args.block, args.components, normal=args.normal,
                                            angle=args.angle, n0=args.n0, plane_axis=args.plane_axis)
                print("单界面对角近似，N 为法向，入射面由切向轴和法向确定", spectrum.conditions)
            else:
                if any(v is not None for v in (args.normal, args.angle, args.n0, args.plane_axis)):
                    raise ValueError("入射参数需配合 --reflectance")
                spectrum = read_optics(source, args.block, args.components)
            x = spectrum.energy
            print(spectrum.source, len(x), f"点 {x[0]:g} 至 {x[-1]:.10g} eV", *spectrum.epsilon)
            for key, y in spectrum.values.items():
                j = y.argmax()
                if args.reflectance:
                    print(spectrum.labels[key], f"R（无量纲）{y.min():.10g} 至 {y[j]:.10g}，峰位 {x[j]:.10g} eV")
                    continue
                print(key, f"最大值 {y[j]:.10g} cm⁻¹ @ {x[j]:.10g} eV，ε = {spectrum.epsilon[key][j]}")
            render_optics(spectrum, args.output, style)
            print(f"{style} → {args.output}")
            return
        if args.command == "conv":
            from matfigs.conv import read_conv, render_conv
            curve = read_conv(source, args.steps, args.field, args.segment)
            for note in curve.notes:
                print(note, file=sys.stderr)
            kind = "电子步" if curve.field == "E" else "离子步"
            print(curve.source, kind, len(curve.steps), f"第 {curve.steps[-1]} 步",
                  f"{curve.field} = {curve.energy[-1]:.12g} eV")
            for key, value in curve.summary.items():
                if value is not None:
                    print(f"所选段对应汇总 {key} = {value:.12g} eV")
            render_conv(curve, args.output, style)
            print(f"{style} → {args.output}")
            return
        if args.command == "combo":
            from matfigs.combo import read_combo, render_combo
            quad = args.layout == "quad"
            if not quad and any(v is not None for v in (args.optics, args.block, args.components, args.compare_spins or None)):
                raise ValueError("光学参数和 --compare-spins 仅用于 --layout quad")
            pair = read_combo(args.band_dir, args.dos_dir, reference=args.reference,
                              dos_vbm=args.dos_vbm, dos_shift=args.dos_shift,
                              window=args.window, structure=args.structure,
                              quad=quad, compare_spins=args.compare_spins)
            print(pair.report)
            spectrum = None
            if quad:
                from matfigs.quad import absorption
                spectrum = absorption(pair, args.band_dir, args.dos_dir, args.optics, args.block, args.components)
                print(spectrum.source, len(spectrum.energy), "点，光子能量 eV，吸收系数 cm⁻¹")
                print(pair.dos.projection_info, "元素投影和不等同于总 DOS")
                for key, values in spectrum.alpha.items():
                    print(key, "峰值", values.max(), "位于", spectrum.energy[values.argmax()], "eV")
            render_combo(pair, args.output, style, spectrum)
            print(f"{style} → {args.output}")
            return
        if args.command == "dos":
            from matfigs.dos import read_dos
            from matfigs.dos_plot import render_dos
            data = read_dos(source, args.threshold, args.fermi, pdos=args.pdos,
                            orbitals=args.orbitals, combined=args.combined,
                            structure=args.structure, components=args.components)
            if args.combined and not data.orbitals and data.density is not None:
                print("没有轨道分量，仅绘制" + ("总态和元素投影。" if data.projected else "总态。"))
            if data.projected:
                print("元素投影和不等同于总 DOS。", data.projection_info)
                if data.density is None:
                    print("未提供总 DOS，省略总量和积分。")
                if data.projection_info.endswith("× 4 分量"):
                    print("非共线投影仅使用电荷，排除三个磁化分量。")
                for el in data.projected:
                    print(el, "位点", ", ".join(str(i) for i, s in enumerate(data.sites, 1) if s == el))
                    if data.orbitals:
                        print("  已提供分量之和，未标明的主量子数省略：",
                              ", ".join(k if v.any() else k+"（全零，省略）"
                                        for k, v in data.orbitals[el].items()))
            print(data.source, len(data.energy), "点", data.channels, "通道", data.criterion)
            if data.fermi is not None:
                print(f"EF {data.fermi:.8f} eV")
            if data.edges:
                print(f"VBM {data.zero:.6f} eV，CBM {data.edges[1]:.6f} eV，"
                      f"DOS 带隙 {data.gap:.6f} eV，EF − VBM {data.fermi-data.zero:+.4f} eV")
            print("零点", data.reference or "原始能量", "EF 积分电子数",
                  data.counts if data.counts is not None else "不可用")
            render_dos(data, args.output, style, args.window, combined=args.combined)
            print(f"{style} → {args.output}")
            return
        from matfigs.band import read_band
        from matfigs.band_plot import render
        data = read_band(source, fermi=args.fermi)
        render(data, args.output, style, full=args.full)
    except ImportError as exc:
        parser.exit(1, f"请检查 NumPy 和 Matplotlib 环境：{exc}\n")
    except FileExistsError:
        parser.exit(1, f"输出已存在，请更换文件名：{args.output}\n")
    except FileNotFoundError as exc:
        parser.exit(1, f"找不到文件或目录，请核对路径：{exc.filename}\n")
    except PermissionError as exc:
        parser.exit(1, f"请检查输入读取权限和输出目录写入权限：{exc.filename or args.output}\n")
    except (ValueError, OSError, IndexError, OverflowError) as exc:
        parser.exit(1, f"请检查计算文件和输出路径：{exc}\n")
    if data.gap is not None:
        kind = "直接" if data.direct else "间接"
        print(f"VBM {data.vbm:.6f} eV，CBM {data.cbm:.6f} eV，路径{kind}带隙 {data.gap:.6f} eV")
        if args.fermi is not None:
            print("提示：绝缘体保持 VBM 零点，未使用 --fermi。", file=sys.stderr)
    elif data.fermi is not None:
        print(f"金属模式，费米能级 {data.fermi:.6f} eV（{data.fermi_source}）")
    else:
        print("警告：金属模式未找到费米能级，按原始能量出图。请提供同次计算的 OUTCAR、"
              "vasprun.xml 或 --fermi 数值（eV）。", file=sys.stderr)
    if args.full:
        low, high = data.energy_range
        scale = f"相对 {data.reference}" if data.reference else "原始能量"
        prefix = "每自旋" if data.spin_max is not None else "单通道"
        print(f"{prefix} {data.energy.shape[-1]} 条带，范围 {low:.6f} 至 {high:.6f} eV（{scale}）")
        if data.spin_max is not None:
            peak = data.spin_max.argmax()
            print(f"同一 k 点同带序号的最大自旋能量差 {data.spin_max[peak]:.6f} eV（第 {peak+1} 带）")
    print(f"{style} → {args.output}")


if __name__ == "__main__":
    main()
