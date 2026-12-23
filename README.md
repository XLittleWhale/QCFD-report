# 非定常流动的量子模拟与流场重建

[课程报告 PDF](article/main.pdf) · [汇报幻灯片 PDF](slides/slides.pdf) · [计算与复现说明](code/README.md)

本项目使用 Qiskit 和 OpenQASM 2 复现 Meng 等关于二维发散势流与二维衰减涡的量子模拟，并研究具有面外速度的 Beltrami 初态在密度调制下的可压缩演化。报告从 Madelung 变换与 Clebsch 分解出发，讨论旋量初态的构造、谱演化和有限采样对流场重建的影响。

## 算例与结果

| 算例 | 比较对象 | 计算结果 |
| --- | --- | --- |
| [二维发散势流](code/case_01_diverging_flow/) | 公开电路的本地模拟、有限采样、原文理想解与芯片实测 | [流场与剖面](code/case_01_diverging_flow/figures/) · [误差指标](code/case_01_diverging_flow/results/metrics.csv) |
| [二维衰减涡](code/case_02_decaying_vortex/) | 双分量电路的本地模拟、原文理想解与芯片实测 | [涡量与流线](code/case_02_decaying_vortex/figures/vortex_comparison.png) · [误差指标](code/case_02_decaying_vortex/results/metrics.csv) |
| [Beltrami 初态的可压缩演化](code/case_03_beltrami/) | 自建四分量电路、同初值经典 FFT 解与两档有限采样 | [散度、流线与面外速度](code/case_03_beltrami/figures/) · [误差指标](code/case_03_beltrami/results/metrics.csv) |

## 使用方法

- [文章源码](article/main.tex) 和 [幻灯片源码](slides/slides.tex) 各自包含编译所需的图件。在仓库根目录运行 `sh code/build_documents.sh all`，可用 XeLaTeX 与 BibTeX 或 Tectonic 重新编译。
- [公共算法](code/qasm_flow/) 负责电路演化、测量和流场重建。三个算例均附有电路、输入或初态构造程序、结果数组及绘图代码。
- 复现实验使用 Python 3.12。有限采样依赖 NumPy 版本，请按[环境与运行说明](code/README.md#运行与复现)配置各算例。

## 原文与数据

前两个算例对应 Meng 等发表于 *Communications Physics* 的[原文](https://doi.org/10.1038/s42005-024-01845-w)图 2 与图 3。公开电路、理想数值解及芯片测量数据来自[配套数据集](https://doi.org/10.6084/m9.figshare.27173766)。本组的电路模拟和有限采样均在本地完成。
