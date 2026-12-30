# matfigs

从 VASP 计算结果或能量表生成科研图，支持中文 PPT 和英文论文风格，可在无图形桌面的服务器上运行。

[安装](#安装与自检) · [画第一张图](#快速开始) · [通用选项](#通用选项) · [常见问题](#常见问题) · [超算部署](#超算部署实录无管理员权限)

| 中文演示风格（`--style ppt`） | 英文论文风格（`--style paper`） |
|:---:|:---:|
| [![PPT 风格的 NaCl 形成能级图，白底、中文标注](docs/examples/levels-ppt.png)](docs/examples/levels-ppt.png) | [![Paper 风格的 NaCl 形成能级图，淡黄色背景、英文标注](docs/examples/levels-paper.png)](docs/examples/levels-paper.png) |

两图均由[快速开始](#快速开始)中的 NaCl 合成数据生成。点击图片查看原图。

## 功能总览

点击图名查看完整命令。表中列出主要输入，组合图和跨计算比较还需核对结构、方法和能量参考。

| 想画什么 | 命令 | 准备什么 |
|---|---|---|
| [普通能带、全部能带](#能带) | `band` | EIGENVAL、路径 KPOINTS、POSCAR |
| [总态、元素、轨道、组合 DOS](#态密度) | `dos` | vasprun.xml 或 DOSCAR，分波图需投影数据 |
| [能带与 DOS 两联图](#能带与态密度) | `combo` | 能带目录和可对齐的 DOS |
| [吸收谱、反射谱](#吸收谱与反射谱) | `optics` | 含动态介电函数的 vasprun.xml 或 OUTCAR |
| [吸收谱、能带与 DOS 四联图](#光学与电子结构四联图) | `combo --layout quad` | 两联图输入、轨道投影和动态介电函数 |
| [单次计算收敛曲线](#单次计算收敛) | `conv` | OSZICAR |
| [形成能级、反应总能、能量柱图](#反应与能量表) | `energy` | 物种计算目录或 UTF-8 能量表 |
| [相对能量、磁矩、体积、键长键角、优化收敛、自旋排列](#磁性与结构) | `mag` | 各构型计算目录，按图种读取末步结果或优化过程 |
| [极化、相对能量、带隙随畸变的变化](#极化与畸变) | `polar` | 各畸变点的 OUTCAR 或带隙所需的 EIGENVAL |
| [密度切片、净电荷标注、组合图](#电荷密度切片) | `charge` | CHGCAR 和晶面指数，净电荷另需 Bader 数据 |
| [元素平均净电荷](#平均净电荷柱图) | `bader` | CHGCAR 或对应结构、ACF.dat 和价电子数 |

## 安装与自检

需要 Python ≥ 3.12、NumPy ≥ 1.26.4、Matplotlib ≥ 3.8.4。任选一种方式。

**从源码安装**　建议在虚拟环境中进入含 `pyproject.toml` 的项目根目录。项目尚未发布到 PyPI。

~~~bash
python -m pip install .
matfigs --version
matfigs doctor
~~~

**离线运行**　从 [GitHub Releases](https://github.com/yun6668374/matfigs/releases) 下载同版 portable ZIP 和校验文件。包内不含 Python 和绘图库。以下为 Linux 示例，文件名按实际版本替换。

~~~bash
sha256sum -c matfigs-v0.28.0-portable.zip.sha256
unzip matfigs-v0.28.0-portable.zip
cd matfigs-v0.28.0-portable
python3 matfigs.py doctor
~~~

下文统一用 `matfigs`。未安装命令时，在解压目录或源码根目录把它换成 `python3 matfigs.py`。已安装也可用 `python -m matfigs`。

## 快速开始

**已有 VASP 结果**　把 `./dos` 换成含总态密度的计算目录，运行下面任一条命令。

~~~bash
matfigs dos ./dos -o dos.png
matfigs dos ./dos --style paper -o dos-paper.pdf
~~~

**手边没有计算文件**　将以下合成数据保存为 `species.csv`，后面的反应示例也用这张表。

~~~csv
label,formula,energy,unit
metal,Na,-2,eV/atom
gas,Cl2,-4,eV/fu
salt,NaCl,-5,eV/fu
~~~

~~~bash
matfigs energy species.csv --plot levels --check
matfigs energy species.csv --plot levels --style ppt -o levels.png
matfigs energy species.csv --plot levels --style paper -o levels-paper.png
~~~

第一条命令检查配平和能量。生成 1 个 NaCl 需要 1 个 Na 和 ½ 个 Cl₂，能量差为 −5 − (−2 − 2) = **−1 eV/f.u.**。后两条分别生成中文演示图 `levels.png` 和英文论文图 `levels-paper.png`。

## 通用选项

| 用法 | 说明 |
|---|---|
| `matfigs --help`、`matfigs dos -h` | 查看命令列表或某个子命令的全部参数 |
| `--style ppt`、`--style paper` | 默认中文 PPT，可选英文论文风格。每次只选一种，批量也一样 |
| `-o 图名.png`、`--output 图名.pdf` | 单图按扩展名选格式。父目录须存在，文件须为新文件 |
| `--check` | 仅 `energy`、`mag`、`polar`、`charge`、`bader` 支持。只检查，不写图，与输出选项互斥 |
| `--outdir 目录` | 仅 `mag`、`polar` 支持，不能与 `-o` 同用 |

路径相对于运行命令时所在的目录。含空格时加引号。示例中的目录、元素、构型名和数值请按实际计算替换。

## 电子结构

### 能带

同一目录放置 EIGENVAL、KPOINTS 和 POSCAR。可传目录或 EIGENVAL 路径。

~~~bash
matfigs band ./band -o band.png
matfigs band ./band/EIGENVAL --full --style paper -o full.pdf
matfigs band ./band --fermi 1.5 -o metal.png
~~~

- 默认聚焦带边，绝缘体以路径价带顶（VBM）为零。`--full` 显示全部能带及可用自旋通道。
- 出现部分占据、占据带数变化或带重叠时省略带隙。费米能级依次取 `--fermi`（原始能标，eV）、OUTCAR、vasprun.xml。缺失时保留原始能标。展宽也可能造成部分占据。

<details>
<summary>KPOINTS 路径和自旋要求</summary>

支持单通道和共线双通道。按 POSCAR 倒晶格计算路径长度，沿输入顺序保留断点。路径带隙只反映已采样的点。

Line-mode 每两行端点定义一段，支持 Reciprocal、Fractional 和 Cartesian。例如下列两段各含 51 点。

~~~text
Band path
51
Line-mode
Reciprocal
0   0   0 ! Γ
0.5 0   0 ! X

0.5 0   0 ! X
0.5 0.5 0 ! M
~~~

显式点列表可在端点写 `! 名称`，或使用首行末尾的路径简写，如 `G-X|M-G` 表示 Γ–X 和 M–Γ 两段。EIGENVAL 必须含对应路径的本征值，仅有自动网格无法画出指定路径。

</details>

### 态密度

目录优先读 vasprun.xml，缺文件才读 DOSCAR。要改用另一份结果，请直接指定文件。以下依次画总态、元素分波、轨道分波、总态与轨道组合。

~~~bash
matfigs dos ./dos --window -6 6 -o total.png
matfigs dos ./dos --pdos -o elements.png
matfigs dos ./dos/DOSCAR --structure ./dos/POSCAR --orbitals -o orbitals.png
matfigs dos ./dos/vasprun.xml --combined --style paper -o combined.pdf
~~~

投影按同元素的位点求和，单位为每计算胞 states/eV。投影和可能不同于总态。PPT 组合图筛选强峰，查看弱轨道请用 `--orbitals`。

<details>
<summary>DOS 参数、投影和能量零点</summary>

| 参数 | 说明 |
|---|---|
| `--pdos`、`--orbitals`、`--combined` | 三者互斥。前两项需要相应投影，组合模式缺投影时可只画总态 |
| `--structure 文件` | DOSCAR 投影对应的结构，默认依次找 POSCAR、CONTCAR。请核对位点顺序 |
| `--components N` | DOSCAR 每轨道分量数有歧义时指定 1、2 或 4，四分量只取电荷 |
| `--fermi EF` | 覆盖同次计算的费米能级，使用原始能标（eV） |
| `--threshold T` | 无可用本征值时估计带边的 DOS 阈值，默认 0 states/eV |
| `--window 下限 上限` | 相对绘图零点的能窗（eV），默认聚焦 −10 至 8，按带隙和数据范围调整 |

优先用同一步本征值和占据数判断带边。确认费米能级位于正带隙内时以 VBM 为零。缺本征值时可从 DOS 网格估算，受展宽和采样影响。无法确认带隙时用费米能级，缺费米能级时保留原始能量。具体判据见终端输出。

</details>

### 能带与态密度

~~~bash
matfigs combo --band-dir ./band --dos-dir ./dos -o pair.png
~~~

默认两联图（`--layout pair`）。`--band-dir` 指向能带目录，`--dos-dir` 接受目录、XML 或 DOSCAR。请核对两次计算的结构、赝势、磁态和方法。**金属必须指定 `--reference fermi` 和有独立依据的 `--dos-shift`。**

<details>
<summary>两联和四联共用的能量对齐参数</summary>

| 参数 | 说明 |
|---|---|
| `--reference vbm` | 默认各自按 VBM 对齐，适合比较谱形，不能据此测量绝对带阶 |
| `--dos-vbm E` | DOS 侧缺可靠占据数时提供已核实的原始 VBM（eV），网格估隙不用于自动对齐 |
| `--dos-shift D` | 给 DOS 加上 D（eV），取同一独立参考在能带侧与 DOS 侧的读数之差。与 `--dos-vbm` 互斥 |
| `--reference fermi` | 对齐后以转换到能带能标的 DOS 费米能级为零。不能直接用两次计算的费米能级差标定 |
| `--structure 文件` | 指定 DOS 同次计算的结构 |
| `--window 下限 上限` | 共享电子能窗（eV），不影响光子能量 |

</details>

## 光学性质

### 吸收谱与反射谱

输入目录依次查找 vasprun.xml、OUTCAR（均支持 gzip），也可指定文件。动态介电函数实部和虚部须共用递增的光子能量网格。默认画吸收系数（cm⁻¹）。

~~~bash
matfigs optics ./optics -o absorption.png
matfigs optics ./optics/vasprun.xml.gz --block 1 --components xx zz -o axes.png
matfigs optics ./optics --reflectance --normal z --n0 1 --angle 0 -o normal.png
matfigs optics ./optics --reflectance --normal y --n0 1.5 --angle 45 --plane-axis x --components xx zz -o oblique.png
~~~

<details>
<summary>光学参数和入射条件</summary>

| 参数 | 说明 |
|---|---|
| `--block N` | 响应序号从 1 开始，多组响应必选 |
| `--components xx yy zz` | 空格分隔，可选一项或多项。默认所有可用对角分量，反射只选横向 |
| `--reflectance` | 单界面反射率，须同时给出以下三个入射条件 |
| `--normal x` | 表面法向，可选 x、y、z |
| `--n0 1` | 透明入射介质的正实折射率 |
| `--angle 0` | 相对法线的角度（度），0 为正入射，须小于 90 且非负 |
| `--plane-axis x` | 斜入射必填，选与法向不同的 x、y、z 轴。该切向轴对应 p，另一横轴对应 s |

按介电张量对角近似计算，p 偏振还需要法向分量。显著非对角耦合、薄膜干涉和有损入射介质超出此模型范围。

</details>

### 光学与电子结构四联图

~~~bash
matfigs combo --layout quad --band-dir ./band --dos-dir ./dos --components xx -o quad.png
matfigs combo --layout quad --band-dir ./band --dos-dir ./dos --optics ./optics/vasprun.xml --block 1 --style paper -o quad.pdf
~~~

沿用[两联图的对齐规则](#能带与态密度)。DOS 需同时提供总态和轨道投影。四联图缺 EIGENVAL 时也可从能带目录的 vasprun.xml 读取路径本征值。

- 默认从 DOS 同一步 XML 读取吸收谱。`--optics` 可指定含结构的 XML 或附同次静态 POSCAR 的 OUTCAR。`--block` 和 `--components` 同吸收谱。
- 仅在核实磁态、磁矩和本征值差异后，用 `--compare-spins` 并列展示占据相同的双通道路径和单通道 DOS。

## 能量与收敛

### 单次计算收敛

输入计算目录或 OSZICAR 格式的文件。每条曲线减去本段最后一个有效值。比较多个构型的优化过程请用 [mag](#磁性与结构)。

~~~bash
matfigs conv ./static -o convergence.png
matfigs conv ./relax/OSZICAR --steps ionic --field E0 -o ionic.png
matfigs conv ./run.log --steps electronic --segment 2 -o electronic.png
~~~

| 参数 | 说明 |
|---|---|
| `--steps auto` | 默认自动选步。可指定 `electronic`（电子步，eV/胞）或 `ionic`（离子步，meV/胞） |
| `--field E` | 电子步用 `E`，离子步可选 `E0`（零展宽外推）或 `F`（自由能） |
| `--segment N` | 电子循环或离子段的编号，从 1 开始，默认最后一段 |

重启前后步号连续时可能无法区分两段。能量变化曲线不能证明力已收敛。

### 反应与能量表

**反应能级与总能对比**　将每个物种的计算放在 `./runs` 下的独立目录，或使用[快速开始](#快速开始)中的物种表。先检查物种和配平结果，再出图。

~~~bash
matfigs energy ./runs --check
matfigs energy ./runs --plot levels -o reaction.png
matfigs energy species.csv --plot balance --product salt --reactant metal --reactant gas --species "gas=Cl2(g)" -o balance.png
~~~

目录默认画 `levels`，递归读取各物种的末步 E0，依次查找 OUTCAR、vasprun.xml、OSZICAR，并核对组成。按生成一个产物化学式单元配平。`levels` 以反应物总能为零，`balance` 展示配平前提下两侧的总能。能量差均为产物减反应物，单位 eV/f.u.。

**能量表柱图**　表格默认画 `bars`。下面是另一组演示数据，保存为 `energies.csv`。示例中的化学势仅用于演示计算。

~~~csv
label,formula,fu,energy,unit,method
alpha,Li2O,2,-28,eV/cell,example
beta,OLi,1,-4000,meV/atom,example
gamma,LiO2,1,-11.5,eV/fu,example
~~~

~~~bash
matfigs energy energies.csv --norm atom --check
matfigs energy energies.csv --plot bars --norm atom --mu Li=-3 --mu O=-5 -o formation.png
~~~

<details>
<summary>表格格式、单位和参考态</summary>

UTF-8 文本可用逗号、制表符、分号或空白分列。首个非空、非注释行为表头。列顺序不限。直接处理文本表格，Excel 工作簿请先导出为 CSV。

| 字段或参数 | 说明 |
|---|---|
| `label`、`formula` | 行标签和一个式单元的化学式。化学式按所写计量数计算，涉及每原子换算时需提供 |
| `fu`、`method` | 每胞式单元数和计算方法。涉及每胞换算时需提供 fu，不同方法分表 |
| `energy`、`unit` | 总能和单位。可在表头写 `energy (eV/atom)`，或用 `--unit eV/cell` 补充单位 |
| `--column energy=E0` | 将原列名 E0 映射到 energy，可重复指定其他列 |
| `--norm atom` | 柱图按 `atom`、`fu` 或 `cell` 归一化，默认沿用输入分母。混用分母时请显式选择 |
| `--output-unit meV` | 柱图能量单位可选 eV（默认）、meV、Ha、Ry |
| `--reference alpha` | 柱图减去指定行的归一化能量，要求目标分母下元素数一致 |
| `--mu Li=-3` | 柱图计算形成能，逐元素给出参考能（eV/atom），与 `--reference` 互斥 |

不选参考态时显示总能。不同组成的总能高低不能直接判定稳定性。请核实各行的赝势、计算设置和参考态是否可比。

</details>

<details>
<summary>指定反应物、比较多个产物、叠加磁构型</summary>

~~~bash
matfigs energy ./runs --plot levels --product NaKO --compare-product K2O -o phases.png
matfigs energy ./runs --plot levels --mag-dir ./mag --mag-reference stripe -o magnetic-levels.png
~~~

| 参数 | 说明 |
|---|---|
| `--product NaKO` | 默认尝试识别唯一多元素产物。有歧义时指定标签、相对目录或唯一化学式 |
| `--reactant metal` | 逐个指定反应物，可重复，顺序决定分段顺序 |
| `--species "gas=Cl2(g)"` | 按标签指定化学式，可附 (s)、(l)、(g)、(aq)，可重复 |
| `--product-name 氯化钠` | 中文形成能标题中的产物名 |
| `--compare-product K2O` | 仅 levels。同一输入中追加产物，可重复。各产物分别配平，按各自式单元计量 |
| `--mag-dir ./mag` | 仅 levels。提供至少两个可比构型，将组内相对能差加到产物能级上 |
| `--mag-reference stripe` | 指定与产物对应的基准构型，默认按产物 SYSTEM 匹配。表格输入需明确指定 |

叠加的磁能级是转移组内能差得到的估计。请核实基准构型与产物的物相、磁态和方法一致。

</details>

## 磁性与结构

每个构型放在 `./mag` 下的独立子目录，或用多个 `--case 标签=目录` 指定名称和顺序。先用 `--check` 核对选中的计算和数值。

| `--plots` 取值 | 图种 | 主要输入和基准 |
|---|---|---|
| `energy`（默认） | 相对能量 | OUTCAR、vasprun.xml 或 OSZICAR 的末步 E0 和组成，默认最低能为零 |
| `moments` | 局域磁矩 | OUTCAR 末步逐离子 magnetization 表的 tot 列（μB）和元素顺序 |
| `volume` | 晶胞体积 | CONTCAR、OUTCAR 或 vasprun.xml 的末步晶格，默认相对首项比较 |
| `bonds` | 键长与键角 | 末步晶格和原子坐标，按周期边界查找近邻 |
| `relax` | 优化收敛 | 各构型离子步能量相对自身末步的变化（meV/f.u.） |
| `spins` | 周期自旋排列 | 末步结构及同次 OUTCAR 的逐离子磁矩 |

~~~bash
matfigs mag ./mag --check
matfigs mag --case stripe=./run1 --case spiral=./run2 --reference stripe -o relative.png
matfigs mag ./mag --plots moments --elements Ni,O -o moments.png
matfigs mag ./mag --plots volume --volume-unit fu -o volume.png
matfigs mag ./mag --plots bonds --center O --neighbor Fe --nearest 2 -o bonds.png
matfigs mag ./mag --plots relax --energy-source OSZICAR --field F -o relax.png
matfigs mag ./mag --plots spins --sites 2-6 --spin-radius 3.4 -o spins.png
~~~

**批量绘图**　`--plots` 用逗号连接图种，或用 `--all` 选择全部六种。多图默认写入当前目录。某项失败时会报告错误，其他成功的图会保留。

~~~bash
matfigs mag ./mag --plots energy,moments,volume --outdir figures
matfigs mag ./mag --all --check
matfigs mag ./mag --all --center O --neighbor Fe --nearest 2 --elements Fe --style paper --format both --outdir paper
~~~

<details>
<summary>构型发现、筛选、近邻和输出参数</summary>

| 参数 | 适用范围与用法 |
|---|---|
| `--recursive` | 递归查找。默认查根目录、一级子目录和常见计算步骤目录 |
| `--reference 标签` | energy 的能量零点或 volume 的体积差基准 |
| `--volume-unit cell` | 同式单元数默认整胞 cell，数量不同时默认每最简式单元 fu |
| `--elements Ni,O`、`--sites 3-5,1` | moments 和 spins 按元素或全局编号筛选，二选一，编号从 1 开始 |
| `--component x` | moments 可选 x、y、z，默认全部。共线 x 表示相对自旋方向，非共线分量按 SAXIS 基底解释 |
| `--spin-radius 3.4` | spins 统计反向近邻的半径（Å），默认各位点最近距离的 1.15 倍 |
| `--center O`、`--neighbor Fe` | bonds 的中心和候选近邻，可按元素或编号用逗号列出。默认近邻不限元素 |
| `--nearest 2`、`--cutoff 2.4` | bonds 按最近周期像个数或半径（Å）选邻居。单画时须指定中心并二选一 |
| `--energy-source OUTCAR` | relax 可选 OUTCAR、vasprun.xml、OSZICAR，默认按此顺序查找 |
| `--field E0` | relax 优先 E0，也可选自由能 F，各构型须使用同一字段 |
| `--page "01 / 06"` | PPT 页码 |
| `--format png`、`--overwrite` | 仅目录输出。可选 png（默认）、pdf、both。both 生成同一风格的两种格式。覆盖同名图须显式指定 `--overwrite` |

比较磁矩前请确认各构型原子编号一致。自旋图自动筛选可能遗漏弱磁位点，建议显式选择磁性子晶格。批量包含 bonds 且未给键参数时，以所有原子为中心，取各中心最近距离 1.15 倍以内的近邻。

</details>

## 极化与畸变

每个畸变点一个子目录，用 `-30`、`zero`、`p015` 等名称标出百分数，或用 `--point` 显式指定。默认参考点为 0%，必须实际采样。

~~~bash
matfigs polar ./runs --axis 0 0 1 --expect -30 0 15 70 --check
matfigs polar ./runs --axis 0 0 1 -o polarization.png
matfigs polar ./runs --plot energy --axis 0 0 1 -o energy-vs-polar.png
matfigs polar ./runs --plot gap -o gap.png
~~~

- **极化与畸变、相对能量与极化**需要固定晶格的绝缘路径、晶向和各点 OUTCAR 中成对的离子与电子偶极。能量图还需对应步的能量。请确认相邻点各约化分量的真实变化小于半个极化量子，防止分支误判。
- **带隙与畸变**优先读取 EIGENVAL，缺失时查找 OUTCAR 的本征值和占据数。单画带隙无需偶极或晶向。结果仅覆盖输入的 k 点。

**批量绘图**　用 `--plots` 或 `--all` 配合 `--outdir`，每种图写一个 PNG。

~~~bash
matfigs polar ./runs --axis 0 0 1 --plots polarization,gap --outdir selected
matfigs polar ./runs --axis 0 0 1 --all --style paper --outdir polar-paper
~~~

<details>
<summary>路径、参考点与能量参数</summary>

| 参数 | 说明 |
|---|---|
| `--plot polarization` | 单图可选 polarization（默认）、energy、gap。与 `--plots`、`--all` 三选一 |
| `--point -5 "run A"` | 百分数和目录或输出文件，可重复，仍保留根目录参数 |
| `--expect -30 0 15 70` | 核对预期畸变点，数值不带百分号 |
| `--axis U V W` | 极化及能量图必填，沿晶格方向 u a + v b + w c |
| `--reference 10` | 将参考畸变改为 10% |
| `--energy-kind sigma` | 能量图按全路径共有字段依次选 sigma（零展宽）、without（无熵）、free（自由能） |
| `--energy-reference 0` | 指定能量零点对应的畸变百分数，默认取采样最低能 |
| `--formula-units N` | 能量图每胞式单元数，默认取分组计数的最大公约数 |
| `--label 文本` | 自定义 PPT 页眉 |

</details>

## 电荷分析

### 电荷密度切片

传入 CHGCAR、CHGCAR.gz 或所在目录。程序读取第一块总电子密度。请确认输入是电荷密度，其他同格式网格也可能被读入。

~~~bash
matfigs charge ./calc --hkl 0 0 1 --no-bader -o slice.png
matfigs charge ./calc --hkl 0 0 1 --acf ./analysis/ACF.dat -o net.png
matfigs charge ./calc --hkl 1 1 0 --with-bars --check
matfigs charge ./calc --hkl 1 1 0 --with-bars --style paper -o charge-pair.pdf
~~~

默认在密度文件旁查找 ACF.dat 和 OUTCAR，没有积分表时只标元素。`--with-bars` 需要有效的 Bader 数据。左侧按切面显示周期像，右侧按全胞每个原子一次求平均，包含切面外原子。

<details>
<summary>切面位置、视野、色限和标注参数</summary>

~~~bash
matfigs charge CHGCAR --hkl 0 0 1 --center 0 0 0.5 --u 1 0 0 --v 0 1 0 --repeat 2 2 --tol 0.2 --range 0 0.6 -o plane.png
~~~

| 参数 | 说明 |
|---|---|
| `--hkl H K L` | 必填，晶面指数不能全为零 |
| `--center X Y Z` | 中心分数坐标，默认 0 0 0 |
| `--u U V W`、`--v U V W` | 默认自动选取。手动时同时给出两个线性无关的面内晶向，各自满足 hU + kV + lW = 0 |
| `--repeat M N` | 两方向的周期数，默认 1 1，支持正小数 |
| `--tol D` | 标注距切面不超过 D Å 的原子，默认 0.15 Å |
| `--range 下限 上限` | 密度色限（e/Å³），默认根据切片确定。过窄会使峰值颜色饱和 |
| `--no-bader` | 仅标元素，不能与 `--acf`、`--zval` 或 `--with-bars` 同用 |

</details>

### 平均净电荷柱图

~~~bash
matfigs bader ./calc --check
matfigs bader ./calc --acf ./analysis/ACF.dat -o bars.png
matfigs bader POSCAR --structure --acf ACF.dat --zval Na=1 Cl=7 -o nacl.png
~~~

`charge` 和 `bader` 读取已有的 Bader 分区结果，逐位点计算 **Q/e = ZVAL − CHARGE**，正值表示失电子。请使用同次计算的价电子积分表，避免混用全电子或自旋差分数据。

| 参数 | 说明 |
|---|---|
| `--acf 文件` | 指定 ACF.dat，坐标单位为 Å。默认查找输入旁的积分表，柱图必需 |
| `--zval Na=1 Cl=7` | 默认从 OUTCAR 读取 ZVAL。手动指定时按实际赝势列全元素。同元素有不同价电子配置时用分组完整的 OUTCAR |
| `--structure` | 仅 bader。将输入文件按对应分区的结构读取，可核对位点，但无法独立核对密度积分 |

## 常见问题

**找不到命令或中文字体？** 先运行 `python -m matfigs doctor`，离线包用 `python3 matfigs.py doctor`。检查 Python 路径、依赖和字体。缺中文字体时 PPT 会告警并回退到英文，可安装 Noto Sans CJK SC 等中文字体。

**明明有 DOSCAR，为什么提示缺投影？** 目录优先读取 XML。直接指定 DOSCAR，并用 `--structure` 提供同次计算的结构。只有总态时无法反推元素或轨道投影。

**为什么没有带隙标记？** 查看终端的占据数、费米能级和带边判据。部分占据、展宽或采样不足都可能影响判断。先核实物理依据，再设置参考能量。

**为什么第二次运行提示文件已存在？** 单图请换新文件名。批量绘图可换输出目录，只有 `mag` 的目录输出支持 `--overwrite`。

## 超算部署实录（无管理员权限）

以下保留已有的集群部署经验，具体节点、网络、字体包和路径依站点而异。请按集群规定选择运行节点。本节使用离线 ZIP，已安装 pip 版时无需设置同名别名。

### 1. 下载

登录节点能连 GitHub 时直接下载 portable ZIP；连不上时在本地下载后用 SFTP/Xftp 上传到自己目录（例如 `~/tools`），解压：

```bash
mkdir -p ~/tools && cd ~/tools
unzip matfigs-vX.Y.Z-portable.zip
```

### 2. 建专用 Python 环境

先自检：

```bash
python3 ~/tools/matfigs-vX.Y.Z-portable/matfigs.py doctor
```

`doctor` 报告缺 NumPy/Matplotlib 时，不要改系统 Python，在自己目录建专用环境。若集群提供 conda：

```bash
conda create -p ~/tools/matfigs-env -c conda-forge --override-channels python=3.12 numpy matplotlib -y
```

注意：conda 默认频道（`pkgs/main`）要求接受 Anaconda 服务条款，未接受会报 `CondaToSNonInteractiveError`。上面的命令改用 conda-forge 频道并 `--override-channels`，避开该问题。系统 Python 的 venv 若报缺 `ensurepip`，同样改用 conda 方案。

### 3. 补中文字体（PPT 风格需要）

集群没有中文字体时，PPT 风格会自动降级为英文标注。补装 Noto Sans CJK SC（与环境同走 conda-forge，不依赖 GitHub）：

```bash
conda install -p ~/tools/matfigs-env -c conda-forge --override-channels font-ttf-noto-cjk -y
```

装好后把字体文件复制到环境内 Matplotlib 的字体目录，并删除旧字体缓存，下次运行自动重建：

```bash
cp ~/tools/matfigs-env/fonts/NotoSansCJKsc*.ttf ~/tools/matfigs-env/lib/python3.12/site-packages/matplotlib/mpl-data/fonts/ttf/
```

若出图警告找不到字重（可变字体问题），用 fontTools 把可变字体拆成 Regular/Bold 固定字重再复制：

```bash
~/tools/matfigs-env/bin/python -m fontTools.varLib.instancer ~/tools/matfigs-env/fonts/NotoSansCJKsc-VF.ttf wght=400 -o ~/tools/fonts/NotoSansCJKsc-Regular.ttf
~/tools/matfigs-env/bin/python -m fontTools.varLib.instancer ~/tools/matfigs-env/fonts/NotoSansCJKsc-VF.ttf wght=700 -o ~/tools/fonts/NotoSansCJKsc-Bold.ttf
```

### 4. 设别名，一次配好

把下面一行追加到 `~/.bashrc`（路径换成自己的实际路径），以后任意目录敲 `matfigs` 即可：

```bash
alias matfigs='MPLCONFIGDIR=$HOME/tools/.mplconfig $HOME/tools/matfigs-env/bin/python3 $HOME/tools/matfigs-vX.Y.Z-portable/matfigs.py'
```

`source ~/.bashrc` 后验证：

```bash
matfigs doctor
```

`doctor` 应报告 Python、NumPy、Matplotlib 版本和 PPT 中文字体可用。

### 5. 更新版本

新版 ZIP 下载（或上传）到同一目录解压，环境和字体不用重做，只改 `.bashrc` 别名里的版本号目录名，`source ~/.bashrc` 后 `matfigs doctor` 验证即可。


本工具为独立开发的开源项目，与 VASP Software GmbH 无关；VASP 是其商标。本工具不包含 VASP 代码或赝势文件（POTCAR），仅读取用户自己的计算输出。
