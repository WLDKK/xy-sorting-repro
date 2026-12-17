# 投稿论文详细版

[《比较加法模型下小和集 X+Y 的全输出排序算法详细版》PDF](https://github.com/WLDKK/xy-sorting-repro/blob/v1.4.4/supplement/full-version.pdf) 是投稿版的随稿补充材料。详细版第 4、5 节对应投稿版第 3、4 节，第 6 节对应投稿版的实验部分。

| 查阅内容 | 详细版位置 | 对应实验材料 |
| --- | --- | --- |
| 平衡行归并与离群容错的完整证明 | 第 4 节，定理 1 与推论 1 | [行块归并的逐层记录数](../raw/row_levels.jsonl) |
| 核向量采样、指纹分组和代表数收缩 | 第 5 节，尤其是第 5.4 节算法 3 | [C++17 核采样实现](../src/kernel_field.hpp) |
| 排序基线、同值压缩、早停及端到端开销 | 第 6.2–6.4 节，表 2–5 | [运行说明](../README.md)、[逐次日志目录](../raw/) |
| 20 种子实验与工作集测量 | 第 6.5 节，表 6 | [独立进程逐次记录](../raw/extended_native.jsonl)、[由日志重建的完整 CSV](../raw/extended_summary.csv) |

表 6 取完整 CSV 中 `method=kernel` 的七行。每行汇总同一输入、规模下 20 个固定种子的运行，用时以秒为单位，四分位数采用包含端点的线性插值。其他方法的测量以及进程峰值工作集也列在完整 CSV 中。

在仓库根目录运行 `python run.py --tables-only`，即可由归档日志生成 `results/tables_from_archive/extended_summary.csv` 与 `table6-rows.tex`。该命令同时核对仓库内的静态 CSV。另行执行 `python run.py --extended` 可重测独立进程实验。

[English: extended manuscript (PDF)](https://github.com/WLDKK/xy-sorting-repro/blob/v1.4.4/supplement/full-version.pdf). Section 5 contains the complete analysis of the randomized algorithm. Section 6.5 reports the 20-seed experiment. The [run log](../raw/extended_native.jsonl) and [summary](../raw/extended_summary.csv) accompany Table 6.
