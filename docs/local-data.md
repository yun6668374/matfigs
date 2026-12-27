# 计算目录与输入文件

本页用于准备计算数据。以下是计划支持的输入，实际支持范围以各版本说明为准。可沿用现有计算目录与 VASP 文件名，无需转换 CSV，也无需将计算文件放入工具目录。

## 能带结构

普通能带和全部能带均使用同一次计算的 EIGENVAL、KPOINTS、POSCAR。金属另保留同次计算的 OUTCAR 或 vasprun.xml 供读取费米能级，也可通过 --fermi 提供。路径格式与限制见 [README](../README.md)。从 XML 直接读取本征值仍为后续计划。

|输入|用途|
|---|---|
|vasprun.xml、KPOINTS|从 XML 读取本征值、占据数与晶格，从 KPOINTS 核对高对称点标签和路径分段|
|EIGENVAL、KPOINTS、POSCAR|从 EIGENVAL 读取本征值与占据数，结合路径和实际使用的晶格计算倒空间距离|

从 v0.4.0 起可直接读取 Line-mode 端点及其 `!` 注释，缺少名称时显示坐标。请保留与 EIGENVAL 同次计算的原始 KPOINTS。可保留对应的 INCAR 和 OUTCAR 核对计算参数。请将自洽计算、能带路径和态密度计算的同名文件分别保存，避免混用。

## 总态密度

从 v0.5.0 起，dos 命令直接读取含总态密度的 vasprun.xml 或 DOSCAR。目录中两者都存在时优先 XML，也可明确指定文件。只需同次计算的能量和总态密度，无需投影或独立能带计算。费米能级来源、占据判据和网格估算限制见 [README](../README.md)。

## 元素分波态密度

使用 dos --pdos 时，优先提供带 atominfo 和 dos/partial 的 vasprun.xml。也可指定有逐原子投影块的 DOSCAR，并保留同次计算的 POSCAR 或 CONTCAR，确保元素顺序与各组原子数一致。可用 --structure 指定结构路径。总 DOS 无法反推元素分波。

## 其他计算的目录示例

|目录示例|建议保留的输入|
|---|---|
|conv/|OSZICAR，必要时配套 OUTCAR|
|optics/|含介电函数的 vasprun.xml|
|mag/|各磁构型独立子目录，例如 FM/ 和 G-AFM/，各自保留 OUTCAR、CONTCAR 和位点信息|
|polar/|各畸变点独立子目录，保留 OUTCAR、结构及带隙数据来源|
|charge/|同一计算的 CHGCAR、ACF.dat 和价电子信息|

计算文件可以留在本地或超算上，无需上传到 GitHub。
