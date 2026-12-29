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


def _mag(args, style):
    from functools import cache
    from .mag import compare, discover
    from .mag_plot import render_mag, figure
    from .moments import read_moments, moment_figure, _read_projection
    from .bonds import bonds, read_structure, figure as bond_plot
    from .volume import volumes
    from .relax import traces, figure as relax_plot
    from .spins import scenes, figure as spin_plot

    kinds = ["energy", "moments", "volume", "bonds", "relax", "spins"]
    plots = kinds if args.all else [s.strip() for s in
                                    ("energy" if args.plots is None else args.plots).split(",")]
    if set(plots) - set(kinds) or len(set(plots)) != len(plots):
        raise ValueError(f"--plots 请指定不重复的图种 {kinds}")
    if args.output and len(plots) > 1:
        raise ValueError("多图请用 --outdir")
    if (args.output or args.check) and (args.format or args.overwrite):
        raise ValueError("--format 和 --overwrite 仅用于目录输出")
    if len(plots) == 1 and not (args.output or args.check or args.outdir):
        raise ValueError("单图请指定 -o、--outdir 或 --check")
    options = [
        (["volume"], args.volume_unit), (["energy", "volume"], args.reference),
        (["moments", "spins"], args.elements or args.sites), (["moments"], args.component),
        (["spins"], args.spin_radius), (["relax"], args.field or args.energy_source),
        (["bonds"], next((v for v in (args.center,args.neighbor,args.nearest,args.cutoff)
                          if v is not None), None))]
    for targets, value in options:
        if value is not None and not set(targets).intersection(plots):
            raise ValueError(f"选项 {value} 需要 --plots {','.join(targets)}")
    runs = discover(args.source, args.case, args.recursive,
                    labels_from_path=len(plots) > 1 or plots[0] in ("relax", "spins"))
    structure, projection = cache(read_structure), cache(_read_projection)
    errors = []
    for kind in plots:
        try:
            draw, ref = figure, None
            if kind == "energy":
                ref = args.reference
                result = compare(runs, ref)
            elif kind == "volume":
                ref = args.reference
                result = volumes(runs, args.volume_unit, ref)
            elif kind == "moments":
                draw = moment_figure
                result = read_moments(runs, args.elements, args.sites, args.component, projection)
            elif kind == "bonds":
                draw = bond_plot
                auto = len(plots) > 1 and all(v is None for v in
                                        (args.center, args.neighbor, args.nearest, args.cutoff))
                if auto:
                    print("bonds 自动统计所有中心，范围为各自最近距离的 1.15 倍，请核对配位")
                result = bonds(runs, args.center, args.neighbor, args.nearest, args.cutoff, structure, auto)
            elif kind == "relax":
                draw = relax_plot
                result = traces(runs, args.field, args.energy_source)
            else:
                draw = spin_plot
                result = scenes(runs, args.elements, args.sites, args.spin_radius, structure, projection)
            if args.check:
                print(kind, "检查通过")
                continue
            folder = args.outdir or Path.cwd()
            formats = ["png", "pdf"] if args.format == "both" else [args.format or "png"]
            paths = [args.output] if args.output else [folder / f"{kind}-{style}.{ext}" for ext in formats]
            if not args.output:
                folder.mkdir(parents=True, exist_ok=True)
            for path in paths:
                if path.exists() and not args.overwrite:
                    raise ValueError(f"文件已存在 {path}")
            for path in paths:
                render_mag(result, path, style, ref, args.page, draw, overwrite=args.overwrite)
                print(kind, style, "→", path)
        except (ValueError, OSError, IndexError, EOFError, OverflowError) as exc:
            errors.append(f"{kind} 失败 {exc}")
    if errors:
        raise ValueError("\n".join(errors))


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
    mag = commands.add_parser("mag", help="磁构型相对能量、局域磁矩、体积、键长键角、优化收敛和自旋排列", allow_abbrev=False,
                              epilog="示例：%(prog)s ./mag --check 或 %(prog)s --case x=./a --case y=./b -o compare.png")
    mag.add_argument("source", nargs="?", type=Path, help="计算根目录")
    mag.add_argument("--recursive", action="store_true", help="递归查找")
    mag.add_argument("--case", action="append", default=[], help="标签=计算目录，可重复")
    mag.add_argument("--reference", help="能量零点或体积差基准，分别默认最低能量或首项")
    group = mag.add_mutually_exclusive_group()
    group.add_argument("--plots", help="逗号分隔 energy,moments,volume,bonds,relax,spins，默认 energy")
    group.add_argument("--all", action="store_true", help="全部六种磁性图")
    mag.add_argument("--spin-radius", type=float, help="反向统计的周期近邻半径 (Å)")
    mag.add_argument("--format", choices=["png", "pdf", "both"], help="目录输出格式，默认 png")
    mag.add_argument("--overwrite", action="store_true", help="允许覆盖目录输出中的同名图")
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
    action = mag.add_mutually_exclusive_group()
    action.add_argument("--outdir", type=Path, help="批量输出目录，默认当前目录")
    action.add_argument("--check", action="store_true", help="只检查，不写图")
    action.add_argument("-o", "--output", type=Path, help="新 PNG 或 PDF")
    energy = commands.add_parser("energy", help="反应配平、形成能级图、总能对比与表格柱图", allow_abbrev=False,
                                 epilog="示例：%(prog)s ./runs --plot balance -o energy.png",
                                 description="递归读取 VASP 目录或 UTF-8 表头 label,formula,fu,energy,unit,method。formula 表示一个式单元，fu 为每胞式单元数。")
    energy.add_argument("source", type=Path)
    energy.add_argument("--plot", choices=["levels", "balance", "bars"],
                        help="能级差、反应两侧总能、普通表格柱图。目录默认 levels，表格默认 bars")
    energy.add_argument("--compare-product", action="append", default=[],
                        help="levels 叠加同一输入中的其他产物，按各自化学式配平，可重复")
    energy.add_argument("--mag-dir", type=Path, help="levels 叠加磁构型目录内的相对能级")
    energy.add_argument("--mag-reference", help="产物对应的磁构型标签，默认匹配产物 SYSTEM")
    energy.add_argument("--product-name", default="", help="中文形成能标题中的产物名称")
    energy.add_argument("--product", help="产物标签、相对目录或唯一化学式")
    energy.add_argument("--reactant", action="append", default=[], help="反应物标签，可重复指定")
    energy.add_argument("--species", action="append", default=[], help="标签=化学式，可附 (s)、(l)、(g)、(aq)")
    energy.add_argument("--column", action="append", default=[], help="字段=原列名，可重复")
    energy.add_argument("--unit", help="补充输入单位，如 eV/cell、meV/atom、Ry/fu")
    energy.add_argument("--norm", choices=["atom", "fu", "cell"], help="默认沿用输入分母")
    energy.add_argument("--output-unit", choices=["eV", "meV", "Ha", "Ry"], default="eV")
    basis = energy.add_mutually_exclusive_group()
    basis.add_argument("--reference", help="同组成的参考行标签")
    basis.add_argument("--mu", action="append", default=[], help="形成能所用元素参考，如 Li=-2，单位 eV/atom，可重复")
    energy.add_argument("--style", action="append", choices=["ppt", "paper"], help="默认 ppt")
    dest = energy.add_mutually_exclusive_group(required=True)
    dest.add_argument("-o", "--output", type=Path, help="新 PNG 或 PDF")
    dest.add_argument("--check", action="store_true", help="只核对数值")
    polar = commands.add_parser("polar", help="畸变路径上的相对极化", allow_abbrev=False)
    polar.add_argument("source", type=Path)
    polar.add_argument("--axis", nargs=3, type=int, help="晶轴 u v w")
    polar.add_argument("--reference", type=float, default=0., help="参考畸变百分数，默认 0")
    polar.add_argument("--point", action="append", nargs=2, metavar=("PERCENT", "PATH"),
                       help="逐点指定畸变百分数和目录或输出文件")
    polar.add_argument("--expect", type=float, nargs="+", help="检查应有的畸变百分数")
    polar.add_argument("--plots", help="逗号分隔 polarization,energy,gap")
    polar.add_argument("--all", action="store_true")
    polar.add_argument("--plot", choices=["polarization", "energy", "gap"])
    polar.add_argument("--energy-kind", choices=["sigma", "free", "without"])
    polar.add_argument("--energy-reference", type=float, help="能量零点畸变百分数，默认采样最低能")
    polar.add_argument("--formula-units", type=int, help="每胞化学式单元数，默认按离子数最大公约数")
    polar.add_argument("--label", help="PPT 页眉")
    polar.add_argument("--style", action="append", choices=["ppt", "paper"])
    dest = polar.add_mutually_exclusive_group(required=True)
    dest.add_argument("-o", "--output", type=Path)
    dest.add_argument("--outdir", type=Path)
    dest.add_argument("--check", action="store_true", help="仅打印所选分析")
    charge = commands.add_parser("charge", help="CHGCAR 电荷密度切片", allow_abbrev=False,
                                 description="示例 matfigs charge CHGCAR --hkl 1 -1 0 -o map.png")
    charge.add_argument("source", type=Path)
    charge.add_argument("--hkl", nargs=3, type=int, required=True, help="晶面指数")
    charge.add_argument("--center", nargs=3, type=float, default=[0,0,0], help="中心分数坐标")
    charge.add_argument("--u", nargs=3, type=int, help="面内横向晶格方向")
    charge.add_argument("--v", nargs=3, type=int, help="面内纵向晶格方向")
    charge.add_argument("--repeat", nargs=2, type=float, default=[1,1], help="两方向周期数")
    charge.add_argument("--tol", type=float, default=.15, help="原子距平面上限 Å")
    charge.add_argument("--range", nargs=2, type=float, help="密度色限 e/Å³")
    bader = charge.add_mutually_exclusive_group()
    bader.add_argument("--acf", type=Path, help="价电子积分表，默认同目录 ACF.dat")
    bader.add_argument("--no-bader", action="store_true", help="只标元素")
    charge.add_argument("--with-bars", action="store_true", help="右侧加全胞元素平均净电荷柱图，需 ACF 和 ZVAL")
    charge.add_argument("--zval", nargs="+", action="extend", help="逐元素指定，如 Na=1 Cl=7")
    charge.add_argument("--style", action="append", choices=["ppt","paper"])
    dest = charge.add_mutually_exclusive_group(required=True)
    dest.add_argument("-o", "--output", type=Path, help="新 PNG 或 PDF")
    dest.add_argument("--check", action="store_true")
    bars = commands.add_parser("bader", help="按元素绘制每原子平均净电荷", allow_abbrev=False)
    bars.add_argument("source", type=Path, help="计算目录或 CHGCAR")
    bars.add_argument("--structure", action="store_true", help="输入为对应分区的结构文件，跳过密度积分")
    bars.add_argument("--acf", type=Path, help="价电子积分表，默认同目录 ACF.dat")
    bars.add_argument("--zval", nargs="+", action="extend", help="逐元素指定，如 Na=1 Cl=7")
    bars.add_argument("--style", action="append", choices=["ppt", "paper"])
    bars.set_defaults(no_bader=False)
    dest = bars.add_mutually_exclusive_group(required=True)
    dest.add_argument("-o", "--output", type=Path, help="新 PNG 或 PDF")
    dest.add_argument("--check", action="store_true")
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
        if args.command == "bader":
            from .bader import run
            return run(args, style)
        if args.command == "charge":
            from .charge import run
            return run(args, style)
        if args.command == "polar":
            from .polar import analyze, report
            from .polar import gap_path
            choices = ["polarization", "energy", "gap"]
            batch = args.all or args.plots is not None
            plots = choices if args.all else (args.plots.split(",") if batch else [args.plot or "polarization"])
            if (args.all and args.plots is not None or len(set(plots)) != len(plots)
                    or not set(plots) <= set(choices) or batch and args.plot is not None):
                raise ValueError("请选择 --plot、--plots 或 --all，图种必须有效且唯一")
            if not args.check and batch != bool(args.outdir):
                raise ValueError("批量用 --outdir，单图用 -o")
            inputs = args.reference, args.point, args.expect
            path = gap = energy = None
            if "gap" in plots:
                gap = gap_path(source, *inputs)
            if set(plots) - {"gap"}:
                if not args.axis:
                    raise ValueError("极化与能量关系图需要 --axis")
                path = analyze(source, args.axis, *inputs)
                if gap is not None and not all(gap.y > 0):
                    print("警告：存在无隙或带隙未定点，不能据此确认 Berry 极化分支有效", file=sys.stderr)
                report(path)
            if "energy" in plots:
                from .polar import energy_path
                energy = energy_path(path, args.energy_kind, args.formula_units, args.energy_reference)
            elif any(v is not None for v in (args.energy_kind, args.formula_units, args.energy_reference)):
                raise ValueError("能量参数仅用于 polar --plot energy")
            if not args.check:
                from .polar_plot import render
                outputs = [args.output or args.outdir / f"{name}.png" for name in plots]
                for output in outputs:
                    if output.exists():
                        raise ValueError(f"文件已存在 {output}")
                    output.parent.mkdir(parents=True, exist_ok=True)
                for name, output in zip(plots, outputs):
                    render(gap if name == "gap" else path, output, style, args.label,
                           energy if name == "energy" else None)
                    print(f"{style} → {output}")
            return
        if args.command == "energy":
            if args.mag_reference is not None and not args.mag_dir:
                raise ValueError("--mag-reference 需同时指定 --mag-dir")
            if (args.mag_dir or args.compare_product) and args.plot not in (None, "levels"):
                raise ValueError("--mag-dir 和 --compare-product 仅适用于 --plot levels")
            reaction = (args.mag_dir or args.compare_product or args.product_name or
                        args.product or args.reactant or args.species or source.is_dir())
            plot = args.plot or ("levels" if reaction else "bars")
            if plot != "bars":
                if args.reference or args.mu or args.norm or args.output_unit != "eV":
                    raise ValueError("反应图使用每产物式单元 eV，参考来自配平的反应物")
                from .reaction import read_reaction
                result = read_reaction(args)
                if args.output:
                    from .mag_plot import render_mag
                    from .reaction_plot import figure
                    from functools import partial
                    render_mag(result, args.output, style, draw=partial(figure, plot=plot))
                    print(f"{style} → {args.output}")
                return
            if reaction:
                raise ValueError("反应参数和目录需搭配 levels 或 balance")
            from .energy import analyze
            rows = analyze(source, unit=args.unit, norm=args.norm, output_unit=args.output_unit,
                           reference=args.reference, mu=args.mu, columns=args.column)
            print(source, rows[0].kind, rows[0].unit, "参考", rows[0].ref or "无")
            for row in rows:
                print(row.name, row.formula or "组成未注明", "fu/cell", row.fu or "?", f"{row.delta:.12g}")
            if args.output:
                from .mag_plot import render_mag
                render_mag(rows, args.output, style)
                print(f"{style} → {args.output}")
            return
        if args.command == "mag":
            _mag(args, style)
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
    except (ValueError, OSError, IndexError, EOFError, OverflowError) as exc:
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
