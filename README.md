# matfigs

在无显示环境中读取 VASP 输出或用户能量表，生成 PNG 或 PDF。每次只渲染一种风格，mag 和 polar 可批量写图，默认中文 PPT，`--style paper` 选英文论文风。相对路径以调用目录为准，含空格的路径请加引号。

## 从源码安装

本项目尚未发布到 PyPI，pip install matfigs 暂不可用；请从源码或离线 ZIP 安装。在含 pyproject.toml 的源码根目录中，使用 Python 3.12 或更高版本，建议先激活独立虚拟环境。

```sh
python -m pip install .
matfigs --version
matfigs doctor
python -m matfigs --help
```

pip 需要能取得构建依赖 setuptools 和运行依赖 NumPy、Matplotlib。安装后可在任意目录把下文的 `python matfigs.py` 或 `python3 matfigs.py` 换成 `matfigs` 或 `python -m matfigs`。离线 ZIP 使用随附脚本，直接跳到[离线运行](#离线运行)。软件采用 [MIT 许可](LICENSE)，不附带字体或第三方库。

|命令|可绘内容|输入与边界|
|---|---|---|
|`band`、`band --full`|普通、全部能带|EIGENVAL、路径 KPOINTS 和 POSCAR。支持单通道和共线双通道|
|`dos`|总 DOS|vasprun.xml 或 DOSCAR。缺可靠带边时省略带隙|
|`dos --pdos`、`--orbitals`、`--combined`|元素、轨道、总态与分波组合|投影需位点映射和相应分量。四分量投影仅取电荷|
|`combo`|普通能带与总 DOS|核对结构与通道，还需可比的能量参考|
|`energy`|形成能级、反应总能对比、一般能量柱图|VASP 物种目录或含单位的总能表。形成能需完整单质参考|
|`conv`|电子或离子能量变化|OSZICAR，不能据此判定力收敛|
|`mag`|磁构型相对能量、局域磁矩、体积、键长与键角、优化收敛和自旋排列|按图选择能量、投影、晶格或完整结构|
|`optics`|光吸收谱、反射谱|含动态介电函数的 vasprun.xml 或 OUTCAR|
|[`polar`](#极化与畸变)|极化与畸变、相对能量与极化、带隙与畸变|按畸变点读取 OUTCAR。带隙也可读取 EIGENVAL，支持批量出图|
|[`charge`](#周期电荷密度切片)|任意晶面总电子密度切片，可叠加净电荷或并排绘制元素均值柱图|CHGCAR 和晶面指数。标注净电荷或组合需 ACF.dat 与价电子数|
|[`bader`](#bader-平均净电荷柱图)|各元素每原子平均净电荷|CHGCAR 或对应结构、ACF.dat，以及 OUTCAR 中的 ZVAL 或手动指定值|

各命令均支持 `-h` 或 `--help`，例如 `matfigs polar --help`、`matfigs charge --help` 和 `matfigs bader --help`。示例中的目录和文件名请换为自己的输入。未指定输入文件时，各命令按下文约定在目录中查找。读取失败时检查文件是否完整，输出重名时换一个文件名。

## 形成能级与反应总能对比

将同一反应各物种的计算放在一个目录树中，或提供每行一个物种的总能表。以生成一个产物化学式单元为基准，程序按元素守恒求唯一正系数。先用 `--check` 核对物种、能量和配平结果。

```sh
python matfigs.py energy ./runs --check
python matfigs.py energy ./runs --plot levels --style ppt -o levels.png
python matfigs.py energy ./runs --plot balance --style paper -o balance.pdf
```

- 目录递归查找各计算的末步 E0，优先 OUTCAR，其次 vasprun.xml、OSZICAR，另需可核实元素和原子数的信息。忽略只有输入文件的子目录。目录默认 levels。表格格式见下节，表格需显式选择 levels 或 balance，必须提供 formula。各物种先换算为 eV/f.u.。
- 自动选择唯一多元素产物和对应单质。目录按最简式计量，INCAR 的 SYSTEM 明确标注 isolated、molecule 或 molecular 且分子式与整胞一致时保留分子式。不能从原子数确定相态。用 `--species "标签=O2(g)"` 指定分子式、产物式或相态，实际元素比例须相符。可用 `--product-name` 指定中文标题中的产物名称。
- 候选不唯一时，用 `--product` 和多个 `--reactant` 指定表格标签、相对目录（用 / 分隔）或唯一化学式。反应物顺序决定分段顺序。若有多种可行路径，程序不判定哪一条实际发生。只支持单一产物、物种确定后有唯一正配平解的反应。缺能量或无法守恒时停止反应图，可用下节表格柱图展示已有总能。
- levels 将反应物之和置零，标出产物能量差及每原子值。balance 展示按系数加权的反应物分段总能、产物总能和差值。差值为产物总能减去反应物总能。全为单质参考且产物为化合物时称形成能，化合物前驱体对应反应能。程序不另加经验修正，不判定标准态或热力学稳定性。
- 目录检查已知泛函、截断能、同元素赝势与 U 等设置。仍需核实收敛、物相、磁态和方法可比性。表格不含计算细节时由使用者确认。

以下合成表用一个分子作参考。保存为 `species.csv`，计算得到每产物式单元 −1 eV。

```csv
label,formula,energy,unit
metal,Na,-2,eV/atom
gas,Cl2,-4,eV/fu
salt,NaCl,-5,eV/fu
```

```sh
python matfigs.py energy species.csv --plot levels --check
python matfigs.py energy species.csv --plot balance --product salt --reactant metal --reactant gas --species "gas=Cl2(g)" -o totals.png
```

### 叠加磁构型能级

在 `energy --plot levels` 后加 `--mag-dir`。原图反应物零点和产物能量保持不变。在原图同一纵轴上按对齐后的能量（eV/f.u.）绘制水平线。当磁构型能级都在零点同一侧，且最近能级到零点的距离至少是非零能级跨度的三倍时，自动压缩中间空白区。纵轴和箭头的双斜线标明断口。构型区仍使用线性刻度，线间距与能差成正比。仍然密集的标签用同色引导线错开，同能构型在相同高度分段着色。相对能差（meV/f.u.）见终端输出。省略参数时沿用原图。

```sh
python matfigs.py energy ./runs --mag-dir ./mag --check
python matfigs.py energy ./runs --plot levels --mag-dir ./mag --style ppt -o levels-mag.png
python matfigs.py energy ./runs --plot levels --mag-dir ./mag --style paper -o levels-mag.pdf
```

1. 磁目录下每个构型一个子目录，至少两个有可比末步 E0 的构型。支持常见磁序名、自定义目录名及其下的 static、relax 等计算目录。每个标签应对应一个计算。磁目录在反应目录内时，扫描物种会跳过它。
2. 按产物 SYSTEM 唯一匹配构型标签。若无法判定或使用物种表，先确认基准与产物的物相、磁态一致，再指定 `--mag-reference stripe` 等实际标签。不会默认选最低能。标签不能证明实际收敛到该磁序。
3. 各构型 E0 按胞内式单元数换算到产物的化学式。取磁目录内各构型相对基准的能量差，加到原形成能或反应能上。例如形成能为 −2 eV/f.u.，某构型比基准低 50 meV/f.u.，对齐后为 −2.05 eV/f.u.。
4. 对齐结果是组内能差的转移估计。组成或已知泛函、U、赝势等冲突会阻止绘制。静态产物和磁目录间的网格、展宽或弛豫设置差异在终端提示。需核实这些差异对相对能量的影响。表格输入还需自行确认计算方法。仅适用于 levels。

### 同图比较其他化合物

用 `--product` 指定主产物，再用 `--compare-product` 选择同一物种表或计算目录中的其他产物，可重复。以下合成数据保存为 `products.csv`。

```csv
formula,energy,unit,method
Na,-1,eV/atom,synthetic
O2,-4,eV/fu,synthetic
K,-2,eV/atom,synthetic
NaKO,-8,eV/fu,synthetic
K2O,-8,eV/fu,synthetic
```

```sh
python matfigs.py energy products.csv --product NaKO --compare-product K2O --plot levels -o phases.png
```

图中反应式和箭头对应主产物。每种化合物分别配平，使用各自单质组合为零点，相同元素复用相同参考。示例中两条线分别为 −3 和 −2 eV/f.u.。每条数值均按该产物自己的化学式计量，不能按横线高低判断不同组成的相稳定性。新增元素必须有唯一的单质参考。可与 `--mag-dir` 合用，磁构型只对应主产物。

## 能量表柱图

将下面的合成数据保存为 `energies.csv`。每行是一个体系，`energy` 填该行注明单位的总能。示例参考值只用于演示算式。

```csv
label,formula,fu,energy,unit,method
alpha,Li2O,2,-28,eV/cell,example
beta,OLi,1,-4000,meV/atom,example
gamma,LiO2,1,-11.5,eV/fu,example
```

```sh
python matfigs.py energy energies.csv --norm atom --check
python matfigs.py energy energies.csv --norm atom --mu Li=-3 --mu O=-5 --style ppt -o formation.png
python matfigs.py energy energies.csv --norm atom --mu Li=-3 --mu O=-5 --style paper -o formation.pdf
```

- UTF-8 文本支持逗号、制表符、分号或空白分列。首个非空、非 # 注释行是表头。列顺序不限。可重复用 `--column energy=E0 --column label=Phase` 映射原列名。至少给出 label 或 formula。保留行序，额外列不参与运算。
- 单位用 unit 列、表头 `energy (eV/atom)` 或统一的 `--unit eV/cell` 指定。支持 eV、meV、Ha、Ry 和 /cell、/atom、/fu（或 /f.u.）。1 Ha = 2 Ry ≈ 27.211386246 eV。默认输出 eV，`--output-unit meV` 可改单位。分母混用时必须指定 `--norm atom|fu|cell`，否则默认保留原分母。
- formula 定义一个化学式单元，按元素符号和正计量数展开，允许小数，不自动约简。fu 是每胞式单元数。涉及每胞换算需 fu，涉及每原子换算需 formula。每式单元总能等于每胞总能除以 fu，再除以式中原子总数得到每原子总能。
- 无参考时画总能。同组成表可用 `--reference alpha` 减去唯一指定行的归一化能量，各行按目标分母折算后的元素数必须一致。不同组成的总能高低不能直接判定稳定性。
- 形成能用每式单元总能减去各元素计量数乘以对应 `--mu` 的总和，再按目标分母换算。每个元素指定一次参考态能量，固定为 eV/atom。示例为 −1、0、+0.5 eV/atom。参考不全时提示并统一画总能。不能与 `--reference` 并用。
- 每张表应使用可比的能量定义、计算设置和参考态。可用 method 标注方法，不同标注需分表。软件无法从标量核实赝势、修正项或参考态来源。仅处理总能表，不直接读取 Excel、含括号的化学式或带电缺陷修正。

## 周期自旋排列

```sh
python matfigs.py mag ./mag --plots spins --check
python matfigs.py mag ./mag --plots spins --elements Mn --style ppt -o spins.png
python matfigs.py mag --case spiral=./run --plots spins --sites 2-6 --spin-radius 3.4 --style paper -o spin-map.pdf
```

每个面板独立读取同次计算末步的结构和 OUTCAR 逐离子 magnetization 表（支持 .gz）。按全局编号取 tot，单位 μB。晶格和坐标来自 CONTCAR、OUTCAR 或 vasprun.xml，多份末步数据交叉核对。请保留同次计算的元素、顺序与设置。只有初始 MAGMOM、总磁矩或 POSCAR 时无法确定末步排列。同元素重排若缺独立末步坐标，仍需人工核实。构型名沿用目录或 --case，不推断磁序。

建议用 --elements 或 --sites 明确磁性子晶格。自动选择包含至少一个磁矩模长达到该构型最大值 10% 的元素，纳入该元素全部位点。弱磁位点可能漏选，各面板的自动选择可能不同，请查看日志。共线正负用红色向上、蓝色向下的等长箭头表示，零值无箭头。非共线和 SOC 需要完整 x/y/z 表，按 [VASP SAXIS](https://www.vasp.at/wiki/index.php/SAXIS) 旋转后正投影单位向量。视线方向的分量在图上不可见，接近视线时请查看日志中的笛卡尔三分量。

对每个选定位点枚举选中子晶格的周期像，默认半径为本位点最近距离的 1.15 倍。--spin-radius 以 Å 改写统计范围。分母为两端均非零的有向近邻数，分子为共线异号或单位向量点积小于 −10⁻¹² 的对数。各位点计数相同时显示每位点的计数，否则合计，分母为零标 N/A。此几何范围不等同于交换作用范围。

图中优先截取覆盖全部选中编号的局部配位多面体，否则显示晶胞与首个选定位点的近邻。灰线连接几何近邻，边中点附近有实际桥接原子时经该原子连线。图示截取独立于统计半径，日志列出周期平移。各面板共享晶格相对视角和比例尺，密集结构可能遮挡，建议按位点分组查看。

## 磁性批量出图

```sh
python matfigs.py mag ./mag --plots energy,moments,volume --outdir figs
python matfigs.py mag ./mag --all --check
python matfigs.py mag ./mag --all --center O --neighbor Mn --nearest 2 --elements Mn --style paper --format both --outdir figs
```

--plots 按逗号列表依次处理，--all 依次选择 energy、moments、volume、bonds、relax、spins。多图默认当前目录，文件名如 spins-ppt.png。--format 可选 png（默认）、pdf 或 both（同风格两种格式）。重名报错，目录输出可显式 --overwrite。单文件 -o 始终拒绝覆盖。各图独立检查，失败会报告并返回非零状态，其他可绘图保留。

多图未给任何键参数时，bonds 取所有原子为中心，纳入各中心最近原子距离 1.15 倍以内的邻居。请根据研究对象指定中心和配位。--elements 或 --sites 同时作用于 moments 与 spins，--component 仅筛选 moments。--reference 仅作用于能量和体积。一次只选一种风格。

## 磁构型相对能量

```sh
python matfigs.py mag ./mag --check
python matfigs.py mag ./mag --plots energy --style ppt -o relative.png
python matfigs.py mag --case stripe=./run1 --case spiral=./run2 --reference stripe --style paper -o relative.pdf
```

`--check` 与绘图共用检查，只打印来源、末步 E₀、组成、化学式单元数、设置和能差。可直接出图。默认查根目录、一级子目录和其中的 relax、static、scf、opt 等步骤。`--recursive` 扩展层级。扫描跳过隐藏、常用输出目录和目录链接。完整标签按 FM、AFM、A-AFM、C-AFM、G-AFM 排列，支持数字前缀、A_AFM、GAFM 等。未知候选或同名多份结果请用 `--case 标签=计算目录` 指明。只给映射时仅比较列出的目录，保留输入顺序和自定义名称。与根目录同用时映射优先，再追加其他识别项。长标签换行，多构型分行共用纵轴范围。PPT 可用 `--page "01 / 06"` 添加页码。

每个目录按 OUTCAR、vasprun.xml、OSZICAR 的顺序选首个存在的文件，支持 .gz。分别读末步 energy(sigma→0)、XML 能量和 E0。XML 有完整末次电子步时用离子自由能加该步 E₀ 与自由能之差。OSZICAR 舍入可能影响近简并排序。首选结果损坏时请核对同次输出。需能从结果或配套 POSCAR、CONTCAR、势标题确定元素及原子数。每个元素限一类，按各元素计数的最大公约数 Z 归一化，单质按原子计。ΔE = 1000 × (E₀/Z − E₀,ref/Zref)，单位 meV/f.u.。默认取归一化后最低项为零，并列时首项作参考。`--reference` 使用显示标签，可产生负值。

请保留同次 INCAR、KPOINTS 等记录。组成、已知泛函、U、赝势标题、截断能、每式电子数、SOC 等关键设置冲突或发现未收敛时停止。缺少可选信息时报告缺项，仍能绘图。请人工确认未记录的设置、不同超胞的采样密度、结构约束和收敛精度。标题一致不能证明势文件逐字节一致。标签表示指定构型。共线 OUTCAR 可按初始非零 MAGMOM 位点核对末步投影符号，不自动判定磁序。缺投影、非共线或 SOC 时不据单轴判断磁序。

## 局域磁矩

```sh
python matfigs.py mag ./mag --plots moments --check
python matfigs.py mag ./mag --plots moments --elements Ni,O --style ppt -o sites.png
python matfigs.py mag --case spiral=./run1 --plots moments --sites 3-5,1 --component z --style paper -o spin.pdf
```

构型发现与上节相同。需要同次 OUTCAR 或 OUTCAR.gz 的末步逐离子 magnetization 表、元素与计数（可由配套结构补充）。按 ion 编号取 tot 列，单位 μB，不要求能量。默认所有位点和分量。`--elements` 按原子顺序筛选，或用 `--sites` 指定从 1 起的全局编号及顺序。多位点分行。红色上箭头为正，蓝色下箭头为负，零值无箭头。小于 0.0005 的非零值保留有效数字。

共线计算的 (x) 表示相对自旋方向。非共线或 SOC 读取完整 x、y、z，按 [SAXIS 自旋基底](https://www.vasp.at/wiki/index.php/SAXIS) 分行，可用 `--component` 单选。箭头表示分量符号，不代表实空间矢量。投影取决于 LORBIT 和投影区域，不含轨道磁矩，不用总磁矩或初始 MAGMOM 填补。请先用 `--check` 核对来源、数值、收敛、初始方向和投影设置。

跨构型要求相同的原子编号与元素序列。程序检查已知方法、投影方式、势和方向基底冲突，并用 POSCAR Direct 坐标检查明显换序。缺坐标或坐标改变时须人工复核对应关系。不会自动匹配重排、旋转或不同超胞。请核实缺失的计算设置、球半径与采样。

## 末步晶胞体积

~~~sh
python matfigs.py mag ./mag --plots volume --check
python matfigs.py mag ./mag --plots volume --style ppt -o volume.png
python matfigs.py mag ./mag --plots volume --style paper -o volume.pdf
python matfigs.py mag --case stripe=./run1 --case spiral=./run2 --plots volume --volume-unit fu -o normalized.png
~~~

按 CONTCAR、OUTCAR 末组 direct lattice vectors、vasprun.xml 的 finalpos 或末步 calculation 顺序取晶格，支持 .gz。按三个晶格矢量的行列式绝对值计算 Å³，核对同目录可用末步晶格和打印体积。CONTCAR 支持单倍率、负目标体积和三个正的分量倍率。POSCAR 仅辅助确认组成。仅有初始晶格或打印体积无法作图。请将同一次计算的结果放在一起，等体积但基矢不同也会报冲突。

--check 同时列出整胞和最简化学式单元体积。按元素合计原子数后取最大公约数作为单元数，单质按每原子计。不同最简组成不能直接比较。单元数相同时默认画整胞（--volume-unit cell），不同时自动按每化学式单元（--volume-unit fu）比较并拒绝强制整胞。构型顺序遵循 mag，PPT 默认比较末项相对首项的百分变化，--reference 指定分母，基准为末项时改用首项与之比较。标签过长时省略差值脚注。

仅 CONTCAR 可绘制末步快照，不能证明弛豫收敛。请核实计算方法、赝势、U、采样、固定晶格约束和收敛状态。构型名取自目录或 --case。缺陷、分子晶体等请先核实最简式是否符合所需归一化定义。

## 周期结构的键长与键角

```sh
python matfigs.py mag ./mag --plots bonds --center O --neighbor Fe --nearest 2 --check
python matfigs.py mag ./mag --plots bonds --center O --neighbor Fe --nearest 2 --style ppt -o bonds.png
python matfigs.py mag ./mag --plots bonds --center O --neighbor Fe --nearest 2 --style paper -o bonds.pdf
python matfigs.py mag --case sample=./run --plots bonds --center 1,3 --neighbor N,F --cutoff 2.4 -o local.png
```

需要同一结构的晶格（Å）、元素、原子数和坐标。优先用 CONTCAR，其次用 vasprun.xml 的 finalpos 或末步结构、OUTCAR 的末步 POSITION 表。支持 .gz。多源核对晶格、组成和按原子顺序的周期等价坐标。缺少以上三种文件时可单独读取 POSCAR 输入快照，不与末步混合。沿用体积图的计算设置和组成检查。请核实不同构型间原子编号的对应关系。

--center 选择角顶点，--neighbor 过滤候选近邻，默认全部。均可用元素或从 1 开始的全局原子编号，逗号分隔。--nearest N 取每个中心最近的 N 个周期像，--cutoff R 取距离不超过 R Å 的全部周期像。二者必选一个。排除中心自身的零平移，保留同一原子的不同像。最近 N 个切开等距壳层时请改用完整配位数或半径。按三维周期处理，表面体系须检查真空层及跨层近邻。距离筛选不能证明化学成键。

所有中心都为二配位时，逐中心按距离排序，分别统计短键、长键和夹角。其余情况汇总每个中心到近邻的距离及近邻两两组成的夹角，每条有向键和每个无序近邻对分别等权。多元素筛选会合并统计，分物种分析请分别运行。零配位不计入均值。某构型没有键时报告错误，没有角时显示横线，所有构型均无角时只画键长。圆点为均值，线段为最小值至最大值。--check 列出各中心的配位、近邻原子及晶格平移、距离、按近邻列表两两组合的角度（°）和统计量。大半径会增加周期像数量，角度数量随配位数平方增长。

## 多构型优化收敛

```sh
python matfigs.py mag ./mag --plots relax --check
python matfigs.py mag ./mag --plots relax --style ppt -o relax.png
python matfigs.py mag ./mag --plots relax --style paper -o relax.pdf
python matfigs.py mag --plots relax --case alpha=./a --case beta=./b --energy-source OSZICAR --field F -o free.png
```

每个构型独立绘制离子步能量，按 (本步能量 − 本构型末步能量) × 1000 / 每胞最简式数换算为 meV/f.u.。每胞最简式数取各元素原子总数的最大公约数，同元素分类型先合并，单质按原子。缺陷、分子或非最简化学式请先核对这个定义。各面板纵轴独立，保留负值。不能据此比较构型稳定性或证明力已收敛。仅有一步时只画一个零点。

沿用 mag 扫描，其他构型以目录名标注，用 --case 指定名称和顺序。逐目录优先 OUTCAR 离子汇总，其次 vasprun.xml、OSZICAR，支持 .gz。可用 --energy-source 固定来源，已选文件异常时不会静默换源。组成取自计算输出或同次 POSCAR / CONTCAR，只有 OSZICAR 时需配套结构。--check 列出来源、能量字段、步号、有效点数、末步整胞 eV 和逐点相对值。

默认优先 E0（零展宽外推能量），XML 有完整末电子步修正时用离子自由能加末电子步 E0 与自由能之差。无可用 E0 时可用自由能 F，--field 可显式选择，各构型须使用同一字段。OSZICAR 精度有限，细微变化建议核对 OUTCAR。离子步号重置只取末段，缺步断线，XML 按 calculation 顺序编号。缺末步、组成冲突或选定构型无法读取时会报错，可用 --case 单选有效目录。请核对输入是同类优化计算，方法、采样和收敛条件需自行确认。

## 光吸收谱

```sh
python matfigs.py optics ./optical -o absorption.png
python matfigs.py optics ./optical/vasprun.xml.gz --block 1 --components xx zz --style paper -o absorption.pdf
```

目录依次查找 vasprun.xml、vasprun.xml.gz、OUTCAR、OUTCAR.gz。可直接指定其他文件名。读取 XML 的 dielectricfunction 或 OUTCAR 成对的 IMAGINARY / REAL DIELECTRIC FUNCTION 表。多组响应时先查看命令列出的名称和序号，再用 `--block` 从 1 起选择。无名称时请核实计算设置，不能凭序号推断响应类型。静态介电常数和 DOS 无法代替光谱。

实部和虚部须有同一组非负、严格递增的光子能量（eV，至少两点，允许不等距），并有 energy 与张量列名。按列名配对，不插值、不平移零点。默认画齐全的 xx、yy、zz，也可按指定顺序选择。图中纵轴的 10 次幂是显示倍率。命令行报告原始 cm⁻¹ 最大采样值及对应能量和介电值。

假设相对磁导率为 1，对各笛卡尔对角分量按标量近似计算 αᵢ = 2E Im√εᵢᵢ / (ℏc)，ε 为无量纲复相对介电函数，ℏc 约为 1.97327 × 10⁻⁵ eV·cm。虚部为负时保留符号并告警。方向表示电场分量。存在非对角耦合时，这一结果不能直接解释为指定入射方向的传播本征模。无方向平均、拟合或带隙外推。

## 反射谱

沿用上节的动态介电函数、文件选择和能量网格。以下入射条件仅作示例，请按实际界面设置。多组响应时另加 `--block`。

```sh
python matfigs.py optics ./optical --reflectance --normal z --n0 1 --angle 0 --components xx yy --style ppt -o R.png
python matfigs.py optics ./optical --reflectance --normal y --n0 1.5 --angle 45 --plane-axis x --components xx zz --style paper -o R.pdf
```

`--reflectance` 选择单界面介电张量对角近似。须给出笛卡尔表面法向 N（`--normal`）、透明均匀入射介质的正实常数折射率 n₀（`--n0`）和相对法线的入射角 θ（`--angle`，0 至小于 90 度）。假设两侧相对磁导率为 1，样品为均匀被动半无限体。纵轴为反射功率与入射功率之比 R，无量纲，0 到 1，乘 100 才是百分数。报告原网格上的最小值、最大值及峰位。

- 正入射按横向电场分量分别计算 R = |(n₀ − √εᵢᵢ)/(n₀ + √εᵢᵢ)|²。默认选全部可用横向分量，不取平均。
- 斜入射须用 `--plane-axis` 指定入射面内切向轴 t。选 tt 表示 p 偏振，同时需要法向 εNN。另一横轴 s 对应 s 偏振，只需 εss。第二例的入射面为 xy，xx 选 p，zz 选 s。可用 `--components zz` 单画 s。
- 令 u = n₀ sin θ，c = cos θ。s 偏振取 a = n₀c，b = √(εss − u²)。p 偏振取 a = n₀√[(1 − u²/εNN)/εtt]，b = c。取实部非负的平方根，R = |(a − b)/(a + b)|²。仅将不超过 10⁻¹² 的浮点上溢舍回 1。

模型忽略非对角耦合，发现非零项会告警。未提供的耦合无法核实。显著耦合时不能当作全张量结果。所需虚部为负、公式奇异或数值越界时停止。暂不处理任意晶面旋转、偏振转换、薄膜干涉或有损入射介质。

## 单次计算的能量变化

~~~sh
python matfigs.py conv ./static --style ppt -o electronic.png
python matfigs.py conv ./relax/OSZICAR --steps ionic --field E0 --style paper -o ionic.pdf
python matfigs.py conv ./run.log --steps electronic --segment 2 -o cycle2.png
~~~

读取目录下的 OSZICAR 或指定的同格式文件。每次只画一个序列，默认 PPT。横轴保留原步号，纵轴减去所示序列最后一个有效值，图上另列该值的绝对读数（eV）。有空间时放大变化较小的尾段。

- --steps electronic 取电子迭代行的 E（eV/计算胞）。遇离子汇总或电子步号不再递增就另起一轮。--steps ionic 取离子汇总，能差换算成 meV/计算胞。离子步号重复、回退或中断后电子步重新计数时分段。--segment 从 1 起，默认最后一轮或一段。重启后若编号连续且无可见边界，无法自动区分，请分别指定各次运行的文件。
- 自动选择时，末段只有一次汇总且有对应电子记录，或末轮电子记录还没有汇总，优先展示该轮有效电子步。多步优化通常展示离子步。单个离子点也可以显式绘制。步号跳跃处断线，缺项会提示。仅凭 OSZICAR 不能判定力已收敛，也无法识别恰好截在完整数字后的中断。
- --field E 指定电子步，--field E0 或 F 指定离子步。按 [VASP OSZICAR 说明](https://www.vasp.at/wiki/index.php/OSZICAR)，F 是自由能，E0 通常为展宽趋零的能量，纯机器学习力场步的 E0 与 F 相同。默认优先 E0，整段缺 E0 或末步缺 E0 且 F 完整时提示并统一用 F。显式指定字段不会替换。不把 dE、d eps 或分子动力学汇总中含动能的 E 当作曲线值。未按化学式单元归一化。

## 能带与总态密度两联

~~~sh
python matfigs.py combo --band-dir ./bands --dos-dir ./static --style ppt -o combo.png
python matfigs.py combo --band-dir ./bands --dos-dir ./static/vasprun.xml --style paper -o combo.pdf
~~~

左侧沿原路径画普通能带，右侧画每计算胞的总 DOS，纵轴共享能量（eV）。下自旋 DOS 取负。两个面板各自标注有占据依据的带隙，路径采样与 DOS 采样可以不同，不插值匹配带边。默认仅 PPT。可用 --window -5 5 选择相对能窗。

- 能带目录需 EIGENVAL、KPOINTS 和带元素名的 POSCAR。DOS 目录优先 vasprun.xml，也可显式指定 XML 或 DOSCAR。优先核对 XML 最后含 DOS 步的结构，缺失时用同目录 POSCAR 或 CONTCAR，也可用 --structure 指定 DOS 侧结构。请保证文件属于各自计算步骤。
- 核对同一基矢（容差 0.00001 Å）、元素、周期位点（0.0001 Å）、通道数及可用的电子数和方法字段。支持位点重排和周期平移。换基、整体原点移动、超胞映射不自动处理。沿用普通能带的共线输入范围。请另核实赝势、磁序、收敛和未记录参数，结构相同不能证明能量零点相同。
- 默认 --reference vbm，以各自满占据最高能量为零，比较相对谱形。路径可能漏掉全局带边，此方式不能测定绝对带阶。DOS 侧需同一步可靠占据态，只有 DOSCAR 或网格估隙时请用 --dos-vbm 给出另行核实的 DOS 原始标尺下的 VBM（eV）。网格阈值不作为自动对齐依据。
- 若有独立共同参考，可改用 --dos-shift，数值为共同参考在能带计算中的读数减去在 DOS 计算中的读数（eV）。先给 DOS 加此值，再同时减去路径 VBM。此时不强制两侧带边重合。不能与 --dos-vbm 并用。
- --reference fermi 在对齐后统一减去已转换的 DOS 费米能，忽略路径费米能。金属需同时指定此选项及有依据的 --dos-shift。两次计算的费米能差不能用作标定。缺共同参考时停止并说明缺项。

## 光吸收、能带和态密度四联图

~~~sh
python matfigs.py combo --layout quad --band-dir ./bands --dos-dir ./static --components xx --style ppt -o quad.png
python matfigs.py combo --layout quad --band-dir ./bands --dos-dir ./static --components xx --style paper -o quad.pdf
~~~

每次输出一张图。省略 --style 时仅生成 PPT。省略 --layout 仍为普通两联。四联要求下列数据齐全。

- (a) 光子能量与相同网格上的动态介电实部、虚部。默认从 DOS 所用 XML 取同一步的吸收谱。独立计算用 --optics 指定带结构的 XML 或附同次静态 POSCAR 的 OUTCAR，可压缩为 gzip。多组响应使用 --block 选序号。默认取可用的 xx、yy、zz，--components 可单选或多选。沿用光吸收谱的方向近似，不推断光学带隙。
- (b) 路径目录提供 KPOINTS、POSCAR 和 EIGENVAL。缺 EIGENVAL 时，四联图直接读取同目录 vasprun.xml 最后含本征值步骤的结构、占据和能量，按原顺序核对 k 点。需要明确的路径采样。
- (c) 与 (d) 共用一份总态和轨道投影，支持 XML 或含可辨认投影的 DOSCAR。元素和轨道以实际字段为准。Sum 表示该元素所给轨道的投影和，不能当作全胞总态。双通道时下自旋取负，各元素的态密度量程独立。
- 沿用两联的结构、方法和能标检查。--window 只控制 (b)–(d) 的电子能量范围，(b) 和 (d) 共享纵坐标，(c) 横置。光子能量独立。默认拒绝不同自旋通道数。仅当已独立核实磁矩、磁态和本征值差异，才可用 --compare-spins 并列展示占据相同的双自旋路径和单通道 DOS。程序不会拆分单通道。请核对各次计算的赝势、收敛、电子数、磁序和未记录的参数，尤其是独立 OUTCAR 的配套结构及 INCAR。

## 总态与分波组合

~~~sh
python matfigs.py dos ./dos/vasprun.xml --combined --style ppt -o combined.png
python matfigs.py dos ./dos/vasprun.xml --combined --style paper -o combined.pdf
python matfigs.py dos ./dos/DOSCAR --combined --structure ./dos/POSCAR -o combined-car.png
~~~

每次只输出一种风格，默认 PPT。所有面板共用同一步的能量零点、窗口和带边。总态取自总 DOS 列，投影按计算胞内同元素所有位点求和，二者均为 states/eV。投影和不要求等于总态，不补差值。磁化分量、结构来源、能量窗口和估隙规则见下文。

- PPT 上图显示总态，下方按窗口内各元素轨道的最大绝对峰值排序，保留达到最强投影峰 10% 的轨道，每五条一组，共享能量横轴。此筛选仅用于展示，查看弱分量可用 --orbitals。
- paper 左图 (c) 灰色 Total 为总态，彩线为各元素投影和。右图 (d) 每个元素独立缩放，灰色 Projected sum 对应左图同元素彩线，彩线为非零轨道。两图能量轴方向不同，黑虚线标能量参考，有带隙且双边在窗口内时棕色点线标 CBM。双通道向下自旋显示为负。
- 缺投影块时只画总态。XML 只有位点总投影时按元素展示，缺总态时仅画可用投影。网格冲突或投影截断会报错。--combined、--pdos 和 --orbitals 互斥。

## 轨道分波态密度

~~~sh
python matfigs.py dos ./dos/vasprun.xml --orbitals --style ppt -o orbitals.png
python matfigs.py dos ./dos/vasprun.xml --orbitals --style paper -o orbitals.pdf
python matfigs.py dos ./dos/DOSCAR --orbitals --structure ./dos/POSCAR -o orbitals-car.png
~~~

每个面板对应一种元素。按计算胞累加同元素各位点的同类轨道，单位 states/eV。PPT 纵排共享横轴，paper 横排共享纵向能量轴，各面板独立缩放。灰色 Sum 是该元素所列轨道之和。自旋、能量参考和输入选择沿用下方元素投影规则。省略风格只出 PPT。

XML 按 partial 字段归组，例如 py、pz、px 归入 p，x2-y2 归入 d。只有部分分量时，图例表示实际提供的分量之和，具体字段见终端。仅保留字段明确给出的主量子数。全网格为零的轨道会提示并略去曲线。只有位点总量请用 --pdos。总量与分量重复、字段无法确认时请检查投影定义。

无字段名的 DOSCAR 按 [VASP 列序](https://vasp.at/wiki/DOSCAR) 读取，每轨道的自旋或磁化分量相邻。默认 1–4 个轨道按 s、p、d、f 顺序的分组列，9 或 16 个按 1、3、5、7 个磁量子数分列逐组相加。非标准列序请使用带字段名的 XML。

## 元素分波态密度

~~~sh
python matfigs.py dos ./dos --pdos --style ppt -o elements.png
python matfigs.py dos ./dos/vasprun.xml --pdos --style paper -o elements.pdf
python matfigs.py dos ./dos/DOSCAR --pdos --structure ./dos/POSCAR -o elements-car.png
~~~

按首次出现的元素顺序，将同元素所有位点的可用投影轨道相加，单位为每计算胞 states/eV。终端列出从 1 开始的位点编号。PPT 只画元素曲线，paper 的灰色 Total 来自独立的总 DOS。投影和可能与总量不同，不做缩放补齐。积分电子数只取总量积分列。单通道不镜像，双通道仅显示时对向下自旋取反，非共线四分量只取电荷。

- XML 使用最后含 DOS 的计算步、atominfo 和 partial 的字段及位点编号。若只有投影，省略灰色总量、积分及依赖总量网格的带边估计。缺少投影时，可直接指定另一份含投影的输出。
- DOSCAR 使用同目录 POSCAR，缺文件时用 CONTCAR，也可显式指定带元素名的结构。程序核对原子数、投影块头与能量网格，无法仅凭 DOSCAR 判断同原子数的结构是否错序。请核实来自同次计算。常见 s/p/d/f 分组与磁量子数分列均可求和。单通道总量对应的每行若有 16 个投影值，请根据计算指定 --components 1（16 轨道）或 --components 4（4 轨道各含电荷与三分量磁化），也可直接用 XML。
- 风格、能量窗口、阈值、EF 和零点与总态密度共用。目录优先 XML，遇到缺项不会自动拼接另一份输出。

## 总态密度

```sh
python matfigs.py dos ./dos --style ppt -o total.png
python matfigs.py dos ./dos/vasprun.xml --style paper -o total.pdf
python matfigs.py dos ./dos/DOSCAR --window -6 6 -o grid.png
```

每次只生成指定文件，省略风格时使用 ppt。目录优先读 vasprun.xml，缺文件才用 DOSCAR。显式路径只读该文件，解析失败不会混用其他计算。读取每个计算胞的总态密度（states/eV），无需投影、结构或能带目录。单通道只画一条，双通道按上正下负显示，积分仍按原始列在费米处线性插值。paper 黑虚线标出横轴零点。

- 费米能级 EF 取 XML 最后含 DOS 的计算步的 dos/efermi 或 DOSCAR 第六行。可用同一能标的 `--fermi`（eV）覆盖。缺 EF 时显示原始能量，省略费米线与带边。
- 优先取该 XML 步的 eigenvalues，占据数在满占据或零的 0.0001 以内，且最高满态与最低空态之间有包含 EF 的正隙时，以前者为 VBM 零点。部分占据或无法确认正隙时以 EF 为零。此差值只代表所采样的 k 点。
- 没有可用本征值时，按每点各通道绝对 DOS 最大值判断。EF 处线性插值不超过 `--threshold`（默认 0 states/eV）时，取左右最近超过阈值的网格点估计带边。两侧不全或 EF 有态则不标隙。粗网格、展宽尾部和阈值会影响结果，低 DOS 也可能被误判为隙。未标隙不能单独证明金属性。
- 默认聚焦零点附近 −10 至 8 eV，宽隙自动扩展，按数据范围裁剪。可用 `--window 下限 上限` 指定相对横轴范围。终端报告来源、判据和积分。暂不绘制磁化矢量或按体积归一化。

## 环境要求与自检

运行基线为 Python 3.12、NumPy 1.26.4、Matplotlib 3.8.4。程序从 VASP 计算目录生成 PNG 或 PDF，运行时无需联网、图形桌面、Git 或 pip。请使用 UTF-8 环境和可写的 Matplotlib 缓存目录。

```sh
python3 matfigs.py doctor
```

自检报告 Python 路径与版本、NumPy、Matplotlib 和字体。缺少绘图库时可先运行自检，再加载集群提供的 Python 环境或按 requirements.txt 准备离线依赖。自检不会下载或安装软件。

PPT 优先使用微软雅黑、Noto Sans CJK SC/JP 或 Source Han Sans SC。找不到时会警告并使用 Matplotlib 自带的 DejaVu Sans 输出英文标注，省略含非 ASCII 字符的计算标题。paper 使用 Times New Roman、STIXGeneral 或 DejaVu Serif。

## 离线运行

从 [发行页](https://github.com/yun6668374/matfigs/releases) 获取同一版本的 portable ZIP 和同名 .sha256 文件。包内含程序、使用说明和 MIT 许可证，Python 与绘图库需由运行环境提供。以下版本号按下载文件替换。

```sh
sha256sum -c matfigs-v0.28.0-portable.zip.sha256
unzip matfigs-v0.28.0-portable.zip
cd matfigs-v0.28.0-portable
python3 matfigs.py doctor
python3 matfigs.py --help
python3 matfigs.py band --help
```

本地回归环境为 Windows 11、Python 3.14.8、NumPy 2.5.5、Matplotlib 3.11.2。已在鸢算科技超算登录节点实测部署（无管理员权限，见文末部署实录），真实计算数据出图正常；其他超算环境未逐一实测。

## 极化与畸变

|参数|用法|
|---|---|
|`source`、`--point PERCENT PATH`|指定扫描根目录。要逐点列出输入，可重复传入百分数和路径，仍需保留根目录参数。|
|`--plot TYPE`|单图选 `polarization`（默认）、`energy` 或 `gap`。|
|`--plots A,B`、`--all`|指定多图或全部三图。与单图选择三选一，批量用 `--outdir DIR` 输出各图的 PNG。|
|`--axis U V W`|极化和能量图必填晶格方向。单独绘制带隙时可省略。|
|`--reference P`、`--expect P ...`|参考畸变默认为 0%。可列出预期采样点检查缺失，百分数只填数字。|
|`--energy-kind KIND`|仅在包含能量图时使用。默认依次选全路径共有的 `sigma`、`without` 或 `free`。|
|`--energy-reference P`、`--formula-units N`|能量图默认取采样最低能为零，可指定某个畸变点。每胞化学式单元数默认取分组计数的最大公约数，可指定正整数。|
|`--label TEXT`|自定义 PPT 页眉。|
|`--style ppt`、`--style paper`|每次只选一种风格，默认 `ppt`。|
|`-o FILE`、`--output FILE`、`--check`|单图用 `-o` 或其长写法 `--output` 指定新 PNG 或 PDF。只检查数据时用 `--check`，不写图。|

~~~bash
python matfigs.py polar runs --axis 0 0 1 --expect -30 0 15 70 --check
python matfigs.py polar runs --axis 0 0 1 --style ppt -o path.png
python matfigs.py polar runs --axis 0 0 1 --style paper -o path.pdf
python matfigs.py polar runs --axis 1 1 0 --point -5 "run A" --point 10 "run B" --reference 10 --check
~~~

按畸变百分数排序。自动读取子目录内 OUTCAR 或 OUTCAR.gz，支持 -30、+15、01_m030、zero、p015 或 POSCAR 首行 distortion -30% 等标记。也可以重复 --point 列出全部百分数与任意目录或文件名。默认参考为 0%，用 --reference 更改。重复点、缺参考、已识别目录缺输出会停止。非等距采样无法推断整目录缺失，请用 --expect 列出应有点。--label 自定义 PPT 页眉。

--axis 是当前晶胞中沿 u a + v b + w c 的有向整数晶向，约为互素指标后计算轴向量子。使用同一固定晶格、同一计算方法的绝缘路径。取最后完整配对的 p[ion] + p[elc]（eÅ），按晶格基底逐分量扣除相邻整量子跳变，以参考点固定分支，再投影并乘 1602.176634 / 晶胞体积（Å³）。打印每点原始值、相对值、沿 a、b、c 的修正整数和连续分支结果（μC/cm²）。各方向修正不一定相同。可将标准输出重定向到本地文本保存。

必须确认相邻真实变化在每个约化分量上小于半量子。接近半量子时停止，更大跨越可能混叠。程序核对晶格和可读的组成、部分方法字段，请另核实收敛、绝缘性、路径、参考态对称性和晶轴。只有合适的非极性参考与极性端态之间的变化才可解释为自发极化。变胞路径不适用。

### 相对能量与连续分支极化

```bash
python matfigs.py polar runs --plot energy --axis 0 0 1 --expect -30 0 15 70 --check
python matfigs.py polar runs --plot energy --axis 0 0 1 --style ppt -o relation.png
python matfigs.py polar runs --plot energy --axis 0 0 1 --style paper -o relation.pdf
```

沿用上面的固定晶胞 Berry 路径。每个结构取同一 OUTCAR 或 OUTCAR.gz 最后一次 p[ion]、p[elc] 和对应步的能量汇总。按畸变排序连接计算点，保留折返与端点差，不拟合或外推。用 --expect 列出应有点才能确证缺点，非对称采样会提示。请确认路径绝缘、各步收敛、赝势、截断能、k 网格和展宽等设置一致。

全路径依次优先选共同可用的 sigma（energy(sigma->0)）、without（energy without entropy）、free（TOTEN），可用 --energy-kind 指定其一。--reference 指定极化零点，默认 0%。能量默认减去采样最低值，可用 --energy-reference 指定已采样畸变百分数。差值乘 1000 再除以每胞化学式单元数，得 meV/f.u.。默认按 ions per type 最大公约数约简，缺失或需不同化学式口径时用 --formula-units 指定正整数。请核对分类型计数能否代表化学组成。

### 带隙与畸变

```sh
python matfigs.py polar runs --plot gap --expect -30 0 15 70 --check
python matfigs.py polar runs --plot gap --style ppt -o gap.png
python matfigs.py polar runs --plot gap --style paper -o gap.pdf
python matfigs.py polar runs --axis 0 0 1 --all --outdir figures
python matfigs.py polar runs --axis 0 0 1 --plots polarization,gap --style paper --outdir selected
```

单画带隙无需 Berry 偶极或晶轴。沿用畸变百分数、--point 和 --reference（默认 0，需实际采样）。各目录优先 EIGENVAL，缺失时用 OUTCAR 最后一个 E-fermi 后的完整能级占据表，均可 gzip。请用同一步静态计算结果，核对收敛、组成、泛函、自旋、网格与展宽。程序比较电子数、通道数和可读的 OUTCAR 方法信息，不能证明同目录文件来自同一次计算。KPOINTS 自动网格仅供标注。

按全部列出的 k 点（含零权点）和自旋取最低空态减最高占据态，单位 eV。单通道结合电子数与旋量标志识别满占据 1 或 2，旋量计算请保留含 LSORBIT 或 LNONCOLLINEAR 的 OUTCAR。距空或满占据超过 1e-6 的部分占据可能源于金属性或展宽，断线并在图底标叉，全部未定时停止。整数占据下每通道占据带数随 k 变化、带边接触或重叠记零。有限采样有隙不能证明全布里渊区绝缘。

批量按目录配对，输出所选风格的 PNG。含极化时需固定晶胞、绝缘路径与 --axis。若带隙提示金属或未定，请先核查极化的适用性。

## Bader 平均净电荷柱图

|参数|用法|
|---|---|
|`source`|传入计算目录或 CHGCAR 文件，默认核对总密度积分。|
|`--structure`|把输入文件按结构读取，例如 POSCAR。此时不核对密度网格积分。|
|`--acf FILE`|指定 ACF.dat 路径，默认在输入旁查找。柱图必须有积分表。|
|`--zval 元素=数值 ...`|覆盖 OUTCAR 的价电子数，须列全结构中的元素。各组价电子数不同时使用匹配的 OUTCAR。|
|`--style ppt`、`--style paper`|每次只选一种风格，默认 `ppt`。|
|`-o FILE`、`--output FILE`、`--check`|单图用 `-o` 或其长写法 `--output` 指定新 PNG 或 PDF。只检查数据时用 `--check`，不写图。|

```bash
python matfigs.py bader calc --check
python matfigs.py bader calc --style ppt -o bars.png
python matfigs.py bader calc --acf analysis/ACF.dat --style paper -o bars.pdf
python matfigs.py bader POSCAR --structure --acf ACF.dat --zval Na=1 Cl=7 -o bars.png
```

目录默认读取 CHGCAR、ACF.dat 和 OUTCAR（也支持 gzip）。也可直接指定密度文件。
使用同次计算的价电子积分表，坐标为 Å。按周期位置唯一匹配（0.002 Å），核对位点电子数加真空项与总密度积分。
按 OUTCAR 的元素顺序和分组展开 ZVAL，每个位点先算 Q/e = ZVAL − CHARGE，再按元素首次出现顺序画每原子算术平均。
正值表示失电子。用 --check 查看位点明细和平均值。缺少可靠的元素顺序或 ZVAL 时，可按结构标签逐一提供 --zval。
同元素不同价电子配置请用分组完整的 OUTCAR。程序不从元素名推断价电子数，也不运行分区。

只有结构文件时用 --structure 指定与分区一致的几何，仍检查 ACF 表尾电子数（如有），无法独立核对密度积分。
请自行确认来源，几何和电子数相同的异源表可能无法识别。不要使用全电子积分表或自旋差分表。

## 周期电荷密度切片

|参数|用法|
|---|---|
|`source`、`--hkl H K L`|传入 CHGCAR 文件或目录，必填非零晶面指数。|
|`--center X Y Z`|切片中心的分数坐标，默认 `0 0 0`。|
|`--u U V W`、`--v U V W`|同时指定两个面内晶格方向，须线性无关且均满足 hU + kV + lW = 0。省略时自动选取。|
|`--repeat M N`|沿两个方向的周期数，默认 `1 1`，可用正小数。|
|`--tol D`|标注距平面不超过 D Å 的原子，默认 0.15 Å。|
|`--range MIN MAX`|设定密度色限（e/Å³），默认由切片数据确定并包含零下界或负值。|
|`--acf FILE`、`--zval 元素=数值 ...`|指定价电子积分表和各元素价电子数，默认查找同目录 ACF.dat 和 OUTCAR。|
|`--no-bader`|仅标元素，不能与 `--acf` 或 `--zval` 同用。|
|`--with-bars`|左侧切片，右侧全胞元素平均净电荷柱图。必须有可核对的 ACF 和 ZVAL，不能与 `--no-bader` 同用。|
|`--style ppt`、`--style paper`|每次只选一种风格，默认 `ppt`。|
|`-o FILE`、`--output FILE`、`--check`|单图用 `-o` 或其长写法 `--output` 指定新 PNG 或 PDF。只检查数据时用 `--check`，不写图。|

```sh
python matfigs.py charge CHGCAR --hkl 0 0 1 -o slice.png
python matfigs.py charge CHGCAR --hkl 0 0 1 --style paper -o slice.pdf
```

可传文件、.gz 文件或目录（依次找 CHGCAR、CHGCAR.gz）。请确认文件是电荷密度，其他同格式场如 LOCPOT 无法仅靠网格识别。读取结构及第一块总电子密度，x 最快，格点坐标为各方向索引除以网格数，原值除以晶胞体积得到 e/Å³。网格均值乘体积应与 NELECT 一致。忽略增强占据和后续磁化块，不从网格本身推断自旋、净电荷或全电子密度。用 --check 仅检查数值。

--hkl 指定晶面，--center X Y Z 指定中心分数坐标（默认原点），平面满足 h·(r−center)=0。默认取一对面内整数基矢，各一个周期。可同时给出 --u U V W 和 --v U V W 指定向右和斜向上的晶格方向，再以 --repeat M N 指定两边周期数（允许小数）。按真实长度及夹角画平行四边形。三线性周期插值，每边 128–2400 个采样点，大视野可能丢失细节。第一块网格需能装入内存。

--tol 指定原子中心到平面的最大垂距（默认 0.15 Å），仅投影标注范围内的元素，缺元素名、靠边或重叠会省略。PPT 图下注明晶面及可容纳的简式。默认按切片取色限并包含零下界（负值保留），--range MIN MAX 可设定色限，超限饱和并报告比例。

### 可选的 Bader 净电荷

默认从密度文件所在目录查找 ACF.dat 和 OUTCAR（也可用 .gz）。没有 ACF.dat 时只标元素。已有同次计算的价电子积分表时，可以指定其他路径；缺少 OUTCAR 时，可按实际赝势逐元素给出 ZVAL。下例的 Na、Cl 和价电子数仅用于演示。

```sh
python matfigs.py charge CHGCAR --hkl 0 0 1 --acf ACF.dat --zval Na=1 Cl=7 --style paper -o net.png
python matfigs.py charge CHGCAR --hkl 0 0 1 --no-bader -o elements.png
```

### Bader 组合图

```sh
python matfigs.py charge calc --hkl 1 1 0 --with-bars --check
python matfigs.py charge calc --hkl 1 1 0 --with-bars --style ppt -o pair.png
python matfigs.py charge calc --hkl 1 1 0 --with-bars --style paper -o pair.pdf
```

两侧共用同一组位点净电荷（ZVAL − CHARGE，单位 e）。左图按晶面、中心、视野和距离筛选周期像，拥挤或靠边时省略标签。右图按输入晶胞中每个原子一次求元素均值，包含切面以外的原子。调整视野不会改变柱高。`--check` 列出逐位点结果和各组均值。请确认积分表来自该 CHGCAR，坐标和电子总数检查无法区分这两项恰好相同的不同计算。

读取标准 ACF 表头 # X Y Z CHARGE，以 Å 为单位按周期坐标唯一配对（容差 0.002 Å），逐位点计算 Q/e = ZVAL − CHARGE，正值表示失电子。手动 ZVAL 覆盖 OUTCAR，需列全元素。同名元素采用不同赝势时请用按组记录的 OUTCAR。元素下方显示带符号的三位小数，--check 可查看原子顺序对应的净电荷。程序不运行 Bader 分区。

检查原子数、坐标、位点积分之和（含已报告的真空电子）与网格电子数，并核对表尾电子数（如有）。自动文件冲突或缺少价电子数时告警并省略电荷，显式指定的输入冲突时报错。请自行确认同源性，几何和电子数相同的不同计算无法据此区分。不能用全电子积分表或磁化积分表替代价电子表。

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
