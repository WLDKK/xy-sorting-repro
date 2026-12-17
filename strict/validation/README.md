# 单批抽样与等式森林的复现实验

适用于《严格成对和比较模型下小和集 X+Y 的全输出排序》中文稿。使用 CPython 3.13.15，运行时保留 Python 的断言。除重绘图 4 需 PyMuPDF 外，核验程序只依赖标准库。在本目录运行以下命令。

```text
python -B ../verify.py
python -B paired.py
python -B plot.py
python -B example1.py
```

- 第一条命令运行 [strict-v1](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v1) 的自检。结果应与 ../checks.json 和本次保存的 verify_rerun.json 一致。包含小规模穷举、强制回退、结构计数及递推检查。
- 第二条命令生成表 4 的逐次记录 paired_runs.csv 和汇总 paired_summary.csv。输入由 paired.py 中的 cases 构造。blocks 和 scales 分别用生成种子 2013 与 9369，求解种子为 55 至 63。各组使用标记参数 marking_power=4。每次配对中，两边耗用相同的标记随机位，对照组随后跳过森林构造。脚本逐项检查两边抽到的 d 对格完全相同，再将每份输出与按 (和值, 行号, 列号) 独立排序的下标序列核对。核采样分别按两边的矩阵运行。
- 第三条命令根据逐次记录重绘 figure4.pdf，使用 PyMuPDF 2.2（MuPDF 1.28.6）。图 4 中先对每个种子取比，再对 9 个比值取中位数，横线给出最小值和最大值。表 4 的各列分别取中位数，表中两列中位数之比不一定等于图中的中位数。
- 第四条命令另行核验例 1 的五档构造，输出 example1_runs.csv 和 example1_summary.csv。这 45 次与配对实验中的同一批完整算法运行相对应。程序重放标记，并独立利用标签与和值的二分图核对森林边数。

## 字段与口径

R0 和 R 分别为省略森林和保留森林时收尾排序的代表数，comparisons0 和 comparisons 分别为两次运行中比较接口的实际调用次数，包括去重、选出格的排序、阶梯抽样、核验及代表排序。fields 表示用了几个指纹分量，fallback 表示八次核验均失败后是否逐格排序。listed 是被标记行列覆盖的格数，交叉格只计一次。forest 是森林中保留的等式数。计数不含在程序外构造参考序列的开销。

## 版本与材料

单批参考实现和校验程序保留在上级目录。其英文研究札记和发布说明可在上述原始标签查看。新增加的脚本与表 4、图 4 的数据随本中文稿提供。表 2、图 3 及表 3 来自 [v1.4.4 复现包](https://github.com/WLDKK/xy-sorting-repro/releases/tag/v1.4.4) 的行归并与固定样本实验。该版本的多轮计时不用于衡量本文的单批算法。
