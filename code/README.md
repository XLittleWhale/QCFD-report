# 非定常流动的量子模拟与流场重建

[主文章](../article/main.pdf) · [汇报幻灯片](../slides/slides.pdf)

三个算例共用 [qasm_flow](qasm_flow/) 中的电路模拟、测量和流场重建代码。下列命令从项目根目录执行。各算例已经包含运行所需的输入和计算结果，可以直接读取数组、查看图件或编译文稿。

| 算例 | 入口 | 数值结果 | 绘图 |
| --- | --- | --- | --- |
| 二维发散势流 | [reproduce.py](case_01_diverging_flow/reproduce.py) | [结果](case_01_diverging_flow/results/) | [图件](case_01_diverging_flow/figures/) |
| 二维衰减涡 | [reproduce.py](case_02_decaying_vortex/reproduce.py) | [结果](case_02_decaying_vortex/results/) | [图件](case_02_decaying_vortex/figures/) |
| Beltrami 初态的可压缩演化 | [reproduce.py](case_03_beltrami/reproduce.py) | [结果](case_03_beltrami/results/) | [图件](case_03_beltrami/figures/) |

## 运行与复现

计算使用 Python 3.12。用 `python -m pip install -r code/requirements.txt` 可在一个环境中运行全部脚本。若需复现报告的有限采样数值，建议按以下命令分别安装。相同种子下，NumPy 2.4.6 和 2.5.5 的多项抽样序列不同。前两例共用一个环境，第三例使用另一个环境。虚拟环境目录也可放在项目外。

```sh
python3.12 -m venv temp/env_paper
temp/env_paper/bin/python -m pip install -r code/case_01_diverging_flow/requirements.txt
temp/env_paper/bin/python code/case_01_diverging_flow/reproduce.py
temp/env_paper/bin/python code/case_02_decaying_vortex/reproduce.py

python3.12 -m venv temp/env_beltrami
temp/env_beltrami/bin/python -m pip install -r code/case_03_beltrami/requirements.txt
temp/env_beltrami/bin/python code/case_03_beltrami/reproduce.py
temp/env_beltrami/bin/python code/postprocess.py
```

脚本默认更新本算例目录下的结果和图件。第二、三例支持 `--output-dir`。测试不同采样量时，请给第三例指定单独的输出目录，以保留正式结果。例如，在第三例环境中运行

```sh
python code/case_03_beltrami/reproduce.py --shots 10000 100000 --seed 42 --output-dir temp/trial
```

## 输入与输出

- `qasm/` 保存 OpenQASM 2 电路。文件名中的 `t_0`、`t_pi_over_4`、`t_pi_over_2` 分别指时刻 0、π/4、π/2。
- 前两例的 `inputs/` 含作者理想解 `ideal_t_*.npz` 和芯片实测 `chip_t_*.npz`，保留了重复实验数据。来源为 [Meng 等的配套数据集](https://doi.org/10.6084/m9.figshare.27173766)。仅在需要从原工作簿重新提取输入时运行 `python code/preprocess.py`，也可传入外部 QCFluid 根目录。原始工作簿未随仓库分发，脚本默认从 `temp/references/qcfluid/` 读取。
- 各例的 `results/fields_t_*.npz` 存放目标时刻的格点场，`metrics.csv` 汇总指标。平面场按 `[y, x]` 排列，旋量和多分量场按 `[分量, y, x]` 排列。
- 发散势流另有 `sampled_t_*.npz`，每个测量基抽样十万次，种子依次为 42、43、44。衰减涡的 `radius` 和 `radial_omega` 给出径向剖面，`omega` 为二维涡量。
- Beltrami 算例自行生成四分量电路。无前缀的流场来自精确电路，`fft_` 对应同初值的经典谱解，默认的 `shots_` 和 `shots_1000000_` 对应每基十万次与百万次采样，种子分别为 42–44 和 45–47。面外速度取 `velocity[2]`。
- [postprocess.py](postprocess.py) 读取现有结果，生成初态、汇报剖面与流线等图，并同步第一、三例的文稿图件。第二例的脚本输出 `vortex_comparison.pdf` 和 PNG，文章沿用已排好的涡量场与径向剖面分图，放在 `article/figures/`。幻灯片中另有专用涡量场对照图。

## 单时刻模拟

[qasm_flow/run_flow.py](qasm_flow/run_flow.py) 调用 `circuit_evolution.py` 演化电路，按 `paper_cases.py` 确定分量权重，使用 `measurement.py` 和 `flow_fields.py` 重建物理量。默认输出精确期望值。模拟有限次测量可增加 `--shots 100000 --seed 43`。自定义电路可通过 `--weights`、`--nx`、`--ny` 与 `--bit-order` 指定权重、网格与比特次序。

```sh
python code/qasm_flow/run_flow.py code/case_01_diverging_flow/qasm/diverging_flow_t_pi_over_4.qasm -o temp/flow.npz
python code/qasm_flow/run_flow.py code/case_02_decaying_vortex/qasm/vortex_phi_p_t_pi_over_4.qasm code/case_02_decaying_vortex/qasm/vortex_phi_m_t_pi_over_4.qasm -o temp/vortex.npz
```

## 文稿编译

使用 XeLaTeX 和 BibTeX，或 Tectonic。两份文稿各有完整图件，可以独立编译。以下命令将辅助文件写入 `temp/build/`，正式 PDF 分别位于 `article/main.pdf` 和 `slides/slides.pdf`。

```sh
sh code/build_documents.sh all
```

将 `all` 改为 `article` 或 `slides` 即可分别编译。
