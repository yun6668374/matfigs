"""Portable launcher. Run with Python from any working directory."""
import argparse
import os
from pathlib import Path
import sys

from matfigs import __version__


class Parser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(2, f"参数错误，请检查输入路径、-o 和单一风格 ppt 或 paper。{message}\n")


def main():
    parser = Parser(prog="matfigs.py", description="离线绘制 VASP 能带", allow_abbrev=False)
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(required=True)
    band = commands.add_parser("band", help="普通或全部能带（相对 VBM，eV）", allow_abbrev=False,
                               description="读取同一目录的 EIGENVAL、KPOINTS 和 POSCAR",
                               epilog="示例：python matfigs.py band ./band --style paper -o band.pdf")
    band.add_argument("source", type=Path, help="计算目录或该目录中的 EIGENVAL")
    band.add_argument("--full", action="store_true", help="显示全部能带和两个自旋通道，包含深能级")
    band.add_argument("--style", action="append", choices=("ppt", "paper"), help="只选一次，默认 ppt")
    band.add_argument("-o", "--output", required=True, type=Path, help="新文件路径（PNG 或 PDF）")
    args = parser.parse_args()
    if args.style and len(args.style) != 1:
        band.error("--style 只能指定一次")
    style = args.style[0] if args.style else "ppt"
    source = args.source
    if source.is_file() and source.name == "EIGENVAL":
        source = source.parent
    elif not source.is_dir():
        band.error("请提供已有目录或 EIGENVAL 文件")
    os.environ["MPLBACKEND"] = "Agg"
    try:
        from matfigs.band import read_band
        from matfigs.band_plot import render
        data = read_band(source)
        render(data, args.output, style, full=args.full)
    except ImportError as exc:
        parser.exit(1, f"请检查 NumPy 和 Matplotlib 环境：{exc}\n")
    except FileExistsError:
        parser.exit(1, "输出已存在，请更换文件名。\n")
    except FileNotFoundError as exc:
        parser.exit(1, f"找不到文件或目录，请核对路径：{exc.filename}\n")
    except PermissionError:
        parser.exit(1, "请检查输入读取权限和输出目录写入权限。\n")
    except (ValueError, OSError, IndexError, OverflowError) as exc:
        parser.exit(1, f"请检查计算文件和输出路径：{exc}\n")
    kind = "直接" if data.direct else "间接"
    print(f"VBM {data.vbm:.6f} eV，CBM {data.cbm:.6f} eV，路径{kind}带隙 {data.gap:.6f} eV")
    if args.full:
        low, high = data.energy_range
        peak = data.spin_max.argmax()
        print(f"每自旋 {len(data.spin_max)} 条带，范围 {low:.6f} 至 {high:.6f} eV（相对 VBM）")
        print(f"同一 k 点同带序号的最大自旋能量差 {data.spin_max[peak]:.6f} eV（第 {peak+1} 带）")
    print(f"{style} → {args.output}")


if __name__ == "__main__":
    main()
