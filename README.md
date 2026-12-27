# matfigs

matfigs 从 VASP 计算目录读取能带，在无图形桌面的计算节点生成 PNG 或 PDF。v0.2.0 支持普通能带和全部能带，两者都可选择 PPT 或 paper 风格。

## 离线运行

从 [v0.2.0 发行页](https://github.com/yun6668374/matfigs/releases/tag/v0.2.0) 获取 portable ZIP 和同名 .sha256 文件。包内含程序与 MIT 许可证，解释器、字体和依赖需由运行环境提供。支持基线为 Python 3.12、NumPy 1.26.4 和 Matplotlib 3.8.4。PPT 需微软雅黑、Noto Sans CJK SC/JP 或 Source Han Sans SC，paper 使用 Times New Roman 或 STIXGeneral。建议使用 UTF-8 环境，并确保 Matplotlib 缓存目录可写。

```sh
sha256sum -c matfigs-v0.2.0-portable.zip.sha256
unzip matfigs-v0.2.0-portable.zip
cd matfigs-v0.2.0-portable
python3 matfigs.py --help
python3 matfigs.py band --help
```

缺少依赖时请加载集群已有的 Python 科学计算环境，或提前在兼容系统准备 requirements.txt 所需的离线安装文件。程序运行时无需联网。云端 Linux 测试不代表特定超算已实测。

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

两种风格均用单面板显示路径上的全部能带，纵轴自动覆盖深能级与高能导带。实线为自旋向上，虚线为自旋向下。即使两者重合，也会绘制两个通道。最大自旋能量差按同一 k 点、同一带序号的两通道能量差绝对值统计，解释高能态差异前需核对数值收敛性。

## 输入和限制

- EIGENVAL 需为双自旋、占据数为 0 或 1 的绝缘体数据。当前不读取 XML。PPT 标题沿用计算的 SYSTEM，分享图片前请检查标题。
- 同目录 POSCAR 使用单一正缩放系数。KPOINTS 用显式 Reciprocal 坐标，首行最后写路径，例如 G-X|Y-G，其中 G 表示 Γ，竖线表示断点。每段均匀取相同数量的点，包含两端，共用端点重复写入。零权重路径点连续排在有权重网格之后。
- 程序仅在路径上确定价带顶和导带底，报告原始能量与带隙，图中以价带顶为零。普通能带主窗口为 −10 至 8 eV，PPT 另放大 −1 至 3 eV。仅普通模式在窗口内两自旋对应能级差小于 0.0001 eV 时合画。固定窗口外的带边可能不可见。
- 请核对三份文件确实来自同一结构。路径上的带隙不能替代整个布里渊区的搜索结果。
