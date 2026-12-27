# matfigs

## 环境要求与自检

运行基线为 Python 3.12、NumPy 1.26.4、Matplotlib 3.8.4。程序从 VASP 计算目录生成 PNG 或 PDF，运行时无需联网、图形桌面、Git 或 pip。请使用 UTF-8 环境和可写的 Matplotlib 缓存目录。

```sh
python3 matfigs.py doctor
```

自检报告 Python 路径与版本、NumPy、Matplotlib 和字体。缺少绘图库时可先运行自检，再加载集群提供的 Python 环境或按 requirements.txt 准备离线依赖。自检不会下载或安装软件。

PPT 优先使用微软雅黑、Noto Sans CJK SC/JP 或 Source Han Sans SC。找不到时会警告并使用 Matplotlib 自带的 DejaVu Sans 输出英文标注，省略含非 ASCII 字符的计算标题。paper 使用 Times New Roman、STIXGeneral 或 DejaVu Serif。

## 离线运行

从 [v0.4.0 发行页](https://github.com/yun6668374/matfigs/releases/tag/v0.4.0) 获取 portable ZIP 和同名 .sha256 文件。包内含程序、使用说明和 MIT 许可证，Python 与绘图库需由运行环境提供。

```sh
sha256sum -c matfigs-v0.4.0-portable.zip.sha256
unzip matfigs-v0.4.0-portable.zip
cd matfigs-v0.4.0-portable
python3 matfigs.py doctor
python3 matfigs.py --help
python3 matfigs.py band --help
```

云端 Linux 测试不代表特定超算已实测。

## 普通能带

将下例中的 ../band 换成同一次计算的目录。输出相对于调用目录，父目录须存在，不覆盖已有文件。每次选择一种风格，省略 --style 时只画 PPT。

```sh
python3 matfigs.py band ../band -o band.png
python3 matfigs.py band ../band/EIGENVAL --style paper -o paper.pdf
```

## 全部能带

```sh
python3 matfigs.py band ../band --full --style ppt -o full.png
python3 matfigs.py band ../band --full --style paper -o full-paper.pdf
```

两种风格均用单面板显示路径上的全部能带，纵轴自动覆盖深能级与高能导带。单通道只画一组实线。双通道实线为自旋向上，虚线为自旋向下。即使两者重合，也会绘制两个通道。最大自旋能量差按同一 k 点、同一带序号的两通道能量差绝对值统计，解释高能态差异前需核对数值收敛性。

## 金属及部分占据

路径上出现部分占据、已占据态数量随 k 点变化或能带重叠时，按金属模式绘图，省略带隙与带边标记。展宽也可能产生部分占据，请结合计算设置判断金属性。

费米能级按以下优先级选取。请确保目录中的文件来自同一次计算。

1. 用 `--fermi` 指定 EIGENVAL 原始能量标尺下的数值，单位 eV。
2. 同目录 OUTCAR 的最后一条 E-fermi。
3. 同目录 vasprun.xml 的最后一项 efermi。

例如，同次计算的费米能级为 1.5 eV 时可运行 `python3 matfigs.py band ../band --fermi 1.5 -o metal.png`。红色水平虚线表示费米零点。找不到费米能级时程序告警并显示原始本征值的全范围，不推测零点。绝缘体仍以 VBM 为零。

## 输入和限制

- EIGENVAL 支持共线 ISPIN=1（带序号、能量、占据数，满占据 2）和 ISPIN=2（带序号、两列能量、两列占据数，每通道满占据 1）。单通道若使用 0/1 归一化占据，按电子总数核对。XML 仅用于读取费米能级。PPT 标题沿用计算的 SYSTEM，分享图片前请检查标题。
- 同目录 POSCAR 支持单个正缩放值、负的目标体积（Å³）或三个正的分量缩放值。路径长度按实际倒晶格计算。
- 绝缘体仅在路径上确定价带顶和导带底。普通能带主窗口默认 −10 至 8 eV，PPT 放大窗口默认 −1 至 3 eV，宽带隙时自动提高上限以显示 CBM，带隙小于 1 eV 时缩小放大窗口。仅普通模式在窗口内两自旋对应能级差小于 0.0001 eV 时合画。
- 请核对三份文件确实来自同一结构。路径上的带隙不能替代整个布里渊区的搜索结果。

## KPOINTS 路径

可直接使用 Line-mode 文件。以下示例每段 101 点，共 303 点。按实际计算填写端点，无需展开或在标题里再写路径。

```text
Band path
101
Line-mode
Reciprocal
0   0   0 ! Γ
0.5 0   0 ! X

0.5 0   0 ! X
0.5 0.5 0 ! M

0.5 0.5 0 ! M
0   0   0 ! Γ
```

- 两行端点定义一段，含两端。支持 Reciprocal、Fractional 和 Cartesian。读取 `!` 后或坐标后三列之外的名称，按输入顺序绘制。相邻段不相接时在同一刻度显示两个端点，不跨段连线。缺少名称时显示倒晶格分数坐标。
- 显式点列表可在端点标注 `! 名称`，也可沿用首行末尾的路径简写。简写中 G 代表 Γ，`G-X-M-G` 有三段，`G-X|M-G` 只有两段。点列表可包含重复端点或共用拐点。网格和零权重路径混合时仅选零权重点。显式坐标无法唯一确定跳段时，请提供清晰的断点信息。
- 必须有按路径顺序计算的本征值。单独的自动网格不能确定目标路径，程序不会替用户生成高对称点或插值补造能量。
- 带隙达到 8 eV 时，PPT 上图保留连续能轴，下图以断轴分别放大价带顶和导带底。小于 1 eV 时在放大图标星，主图上方显示带隙，避免标注覆盖密集能带。
