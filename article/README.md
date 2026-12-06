# 量子流体力学课程报告

使用 XeLaTeX 编译，中文字体使用 TeX Live / MiKTeX 提供的 Fandol。请安装包含 ctex、Fandol、amsmath、natbib 等宏包的 TeX 发行版。

## 编译

在本目录运行（初始参考文献为空，只需运行两次 XeLaTeX）：

```sh
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```

添加真实 BibTeX 条目并在正文使用 `\cite{key}` 后：

```sh
xelatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
xelatex -interaction=nonstopmode -halt-on-error main.tex
xelatex -interaction=nonstopmode -halt-on-error main.tex
```

空参考文献文件可能产生缺少 main.bbl 的提示，首次编译仍可生成 PDF。没有条目和引用时不必运行 BibTeX。最终交付前请补充真实引用、摘要及封面信息。输出为 main.pdf。

## 章节分工

| 成员 | 文件 |
| --- | --- |
| A | sections/01_introduction.tex、02_theoretical_framework.tex |
| B | sections/03_quantum_algorithm.tex |
| C | sections/04_diverging_flow.tex |
| D | sections/05_decaying_vortex.tex |
| E | sections/06_extended_application.tex、appendix.tex（汇总） |
| A、B | sections/07_conclusion.tex |

章节仅含标题、标签和待填注释，不含实质研究结果。章节文件内不要添加 `\documentclass`、`\begin{document}` 或 `\end{document}`。

## 目录约定

- main.tex：封面、摘要、目录、章节入口、参考文献和附录。
- references.bib：经核实的参考文献。
- sections/：按成员分工独立撰写的章节。
- figures/：报告插图；引用示例 `\includegraphics[width=.8\textwidth]{example.pdf}`（添加真实图片后使用）。
- tables/：可选的独立 LaTeX 表格。
- code/：新增公共代码、算例脚本或 Notebook。
- results/：新增计算数据与结果。

已有 Case1/、Case2/、Case3/、Figure/、QCFluid/ 和论文文件保留原位。新增 figures/ 与已有 Figure/ 用途不同，请按路径大小写引用。本次初始化遇到同名文件会跳过，绝不覆盖。

建议图片标签使用 fig: 前缀，表格使用 tab:，公式使用 eq:，并附上算例名称以避免成员间重名。英文代码可用 listings；中文代码注释如需排版，请另行验证显示效果。
