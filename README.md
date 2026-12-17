# Support-sensitive X+Y sorting using only comparisons of pair sums

**严格成对和比较模型下小和集 X+Y 的全输出排序** · [strict-v2.1](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v2.1)

[双语全文 / Bilingual PDF](strict/paper/xy-sorting-bilingual.pdf) · [English](https://github.com/WLDKK/xy-sorting-repro/releases/download/strict-v2.1/xy-sorting-en.pdf) · [中文](https://github.com/WLDKK/xy-sorting-repro/releases/download/strict-v2.1/xy-sorting-zh.pdf) · [LaTeX](strict/paper/main.tex) · [复现指南](strict/README.md)

给定两个长度均为 n 的有序数组，设 S 为不同和值数。只比较两个原始成对和，按和值和原下标的字典序列出全部 n² 个下标对。单批算法的期望总时间为 **O(n² + S log n)**，最坏空间为 **O(n²)** 个机器字。当 S = O(n² / log n) 时达到输出下界。

For any fixed c > 0, interleaving a constant number of independent copies gives the same asymptotic time bound with probability at least 1 − n⁻ᶜ. The experiments measure one copy. For S = Θ(n²) the upper bound remains O(n² log n).

| strict-v2.1 | 入口 |
|---|---|
| 算法与证明 | [英文](strict/paper/en/) · [中文](strict/paper/zh/) · [尾概率分析](strict/paper/zh/tail.tex) |
| 实现 | [C++17](strict/bench/forest.cpp) · [Python 比较接口](strict/strict_pairs.py) |
| 表 4 与图 4 | [72 组配对数据](strict/validation/paired_runs.csv) |
| 表 5–6 | [逐次计时](strict/bench/archive/observations.jsonl) · [汇总](strict/bench/archive/results.csv) |

在仓库根目录运行以下命令，使用 Python 标准库核对表 2–6 的数据，无需重新计时。

```sh
python -B strict/verify_data.py
```

历史版本可查阅 [strict-v1 研究札记](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v1) 和 [v1.4.4 多轮算法](https://github.com/WLDKK/xy-sorting-repro/releases/tag/v1.4.4)。[早期实验说明](MULTIROUND.md) 和根目录的 run.py 对应多轮版本。
