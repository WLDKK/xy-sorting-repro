# 小和集 X+Y 全输出排序的复现实验

**研究札记 · 2026-12-16**　[仅比较原始成对和的单批抽样算法](strict/README.md) 给出期望总时间 `O(n² + S log n)` 的推导、独立核验脚本和反例。该工作正在接受复核。[strict-v1 研究版本](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v1) 与下方 v1.4.4 的多轮实验分别归档。

**Working note** · [Sorting small sumsets using only comparisons of pair sums](strict/README.md). See the separate proof and checks for the one-batch algorithm. The earlier manuscript and its experiments are pinned to [v1.4.4](https://github.com/WLDKK/xy-sorting-repro/tree/v1.4.4).

## 原多轮算法与实验材料

本仓库对应《比较加法模型下小和集 X+Y 的全输出排序算法》。两种算法都输出全部三元组 `(X[i] + Y[j], i, j)`，和值相等时按原下标对排序。v1.4.4 收录 C++17 与 CPython 实现、固定种子、原始计时和操作计数，以及投稿版表 2–5、详细版表 6 和图 2–3 的生成程序。第 5.2 节的整数排序对照另附逐次计时和中位数汇总。[本版压缩包与英文矢量原图](https://github.com/WLDKK/xy-sorting-repro/releases/tag/v1.4.4)

Reproducibility materials for *Full-output sorting of X+Y with small support in the comparison-addition model*. Run `python run.py --tables-only` to reconstruct the published values from the original logs. Run `python run.py --table 3` to regenerate and check the common-sample experiment, including the exact rational reference.

## 稿件与复现材料

| 入口 | 内容 |
| --- | --- |
| [随稿详细版](supplement/README.md) | 完整证明、稀疏核采样伪代码与表 6 的多种子扩展实验，可直接[阅读 PDF](supplement/full-version.pdf)。 |
| [实验源码](src/) 与 [运行入口](run.py) | 确定性与随机算法的实现，以及独立核对和计时程序。 |
| [数据与统计](raw/) | 逐次原始记录、种子和汇总。[完整 CSV](raw/extended_summary.csv) 由 [20 种子逐次日志](raw/extended_native.jsonl) 生成。 |
| [论文图形](figures/) | 图 2 和图 3 的矢量 PDF。 |
| [实现版本对照](comparison/) | 模运算实现的配对实验、源码差异与相应记录。 |

## 环境与首次运行

在仓库根目录执行以下命令。归档实验使用 Windows 11、Intel Core Ultra 9 275HX、64 位 CPython 3.13.15 和 GCC 15.1.0。计时内核均为单线程，驱动程序按顺序启动各次测量。复算计数与表格只用 Python 标准库，保持 Python 默认的断言设置即可。重测 C++ 需要支持 C++17 和 `__int128` 的 GCC 或 Clang，默认编译器为 `g++`，也可通过环境变量 `CXX` 指定。

```sh
python run.py --tables-only
```

结果写入 `results/tables_from_archive/`。此命令从原始记录重建全部表体、两图的数据、C++ 分阶段占比、早停对照及新旧核实现的配对汇总。表 1 是相关工作的理论比较。重新测得的时间会随硬件、编译器和系统负载变化。下表给出投稿版表 2–5 和详细版表 6 的重跑命令与输出位置。

| 稿件 | 独立重新运行并核对 | 归档输入（位于 `raw/`） | 表体文件 |
| --- | --- | --- | --- |
| 表 2(a)、(b) 及第 5.2 节整数对照 | `python run.py --table 2` | `E03.json`、`external_cpp.jsonl`、`row_levels.jsonl`、`integer_baselines.jsonl` | `baselines.tex`、`timings.tex`、`integer_baselines.csv` |
| 表 3 | `python run.py --table 3` | `E02-batch.json`、`E02.json` | `batch.tex` |
| 表 4(a)、(b) | `python run.py --table 4` | `E03.json`、`large_kernel.jsonl` | `paths.tex`、`costs.tex` |
| 表 5 | `python run.py --table 5` | `tie_orders.json`、`cross_checks.jsonl`、`mod2_rounds.jsonl`、`E01.jsonl` | `checks_cn.tex`、`checks_en.tex` |
| 详细版表 6 | `python run.py --extended` | `extended_native.jsonl`、`extended_example_levels.json` | `extended_summary.csv`、`table6-rows.tex` |

逐表命令将重测记录写入 `results/table-编号/raw/`，核对成功后将表体写入同目录的 `tables/`。表 2 同时运行 Python 计数与 C++ 计时，表 3–5 只需 CPython，详细版表 6 的 20 种子实验另用 C++17。可先用以下两条命令编译两个 C++ 基准并核对小规模输出。

```sh
python src/benchmarks.py --smoke
python src/kernel_cpp_experiment.py --raw results/cpp-smoke --smoke-only
```

完整重跑使用 `python run.py`，包括每轴 4096 项的四轮 CPython 计时、早停对照、C++ 配对实验和下文的三个新增核对。输出位于 `results/full/`。`python run.py --counts-only` 运行其中的 Python 部分，输出位于 `results/counts/`。新旧核实现的配对实验也可用 `python comparison/compare.py --out results/kernel_ab` 单独重测。4096 项输入的一次全输出含 16777216 个三元组，归档 CPython 测量的峰值工作集约为 4.41 GiB。

## 第 5.2 节的整数排序对照

本组复用表 2(b) 的八个输入，运行前生成相同的两轴坐标，再核对输入字节的 SHA-256 和输出支撑。每组都在同一 C++17 可执行文件中比较平衡行归并、堆顶单次下滤的堆归并、全量 `std::sort` 和稳定基数排序。仅在 `linear` 上另测直接计数分桶。基数排序按行主序枚举，将 64 位有符号和值减去最小和值后作为非负键，按由低到高的有效字节稳定分发。减法使用无符号算术，可覆盖整个有符号 64 位键域。计数分桶对每个可能的和值开一个桶，以前缀和定位，再按行主序稳定写入。两种实现均保留每个原始下标对。按和值取位或寻址利用了实验的整数输入条件。

每法预热一次，每个输入交错测量 20 轮。方法在各执行位置出现次数相同，每一对不同方法在同一轮中相邻且按指定方向执行的次数也相同。GCC 15.1.0 使用 `-O2 -std=c++17 -DNDEBUG`，各方法均为单线程。计时从进入方法到返回完整三元组数组，包括分配、计算和值、排序和写出。输入生成与计时后的逐项核对另计。输出总数、下标范围、和值以及严格三元组次序全部通过检查。比较新方法时使用同一批的各法中位数。表 2(b) 与图 2 的原计时仍由 `external_cpp.jsonl` 和 `figure_row_timings.jsonl` 生成。

```sh
python src/integer_baselines.py --smoke
python src/integer_baselines.py
```

第一条命令检查负数、重复项、跨字节键、64 位端点及溢出拒绝。第二条命令重跑八个输入，把逐轮顺序、纳秒数和中位数 CSV 写入 `results/integer/`。归档的原始记录与汇总分别见 [逐轮计时](raw/integer_baselines.jsonl) 和 [八组输入的中位数](raw/integer_baselines.csv)。CSV 最后一列是同批行归并中位用时除以该方法中位用时。大于 1 表示该方法用时较短。计数分桶的两行对应 `linear` 的两个规模。

## 表 3 的共同样本

每轴 112 项，分块数据种子为 2013，抽样种子为 55。两轴均有 112 个不同坐标，故 `d0 = 224`。固定轮数策略每轮的预算是 `6 × 224 = 1344` 对。表 3 使用其中一半，即 **672 对同值项**，涉及 634 个不同的目标和值，删去零行和重复行后有 311 条约束。四种处理读取同一份序列化样本，数据保存在 `E02-batch.json` 的 `draws`、`observed`、`rows` 和 `field_rng_state` 字段中。

初始有 12544 个待排序项。直接合并扫描到的等值类消去 837 个（6.7%），有限域核指纹消去 5803 个（46.3%）。两项百分比都以 12544 为分母。`src/rational_reference.py` 在有理数域上独立消元，逐项核对每个格的代表编号。

## 图 2、图 3 和阶段计时

绘图使用 Matplotlib。两张图都可从归档日志重绘为 PDF 和 SVG。《中国科学：信息科学》版将图 2 的横轴展开，使两幅实验图能够按同一宽度排印，坐标刻度沿用相同字号。

本版采用 Paul Tol 的 Muted 定性色卡。图 3(b) 的 C++17 两行使用优化原型与堆归并的顺序平衡计时。图 2 与图 3(a) 均以深绿三角表示双尺度输入。图 3(a) 的实线实心标记表示 T，虚线空心标记表示 D。图 3(b) 对每个规模分别列出 CPython 与 C++17 的百分比分布，在条形右侧列出排序与写出、其余两项的小比例。[Paul Tol 色卡](https://sronpersonalpages.nl/~pault/)

```sh
python -m pip install matplotlib==3.11.2
python src/plot_figures.py --raw raw --out results/figures_en --lang en
python src/plot_figures.py --raw raw --out results/figures_zh --lang zh
```

中文图需要宋体或思源宋体等脚本支持的中文衬线字体。稿内英文版对应 `results/figures_en/figure2.pdf` 与 `figure3.pdf`。仓库的 `figures/` 保留了终稿使用的两份英文矢量 PDF，可与生成文件直接对照。精确数值见 `results/tables_from_archive/figure_data.json`。

- **表 2(a)** 的读取数仅累计实际发生的归并。落单的行块直接移交至下一层，无须读取其记录。
- **图 2 和表 2(b)** 使用同输入、同输出的单线程 C++ 对照。图 2 的 512、1024 项记录见 `figure_row_timings.jsonl`，2048、4096 项记录见 `external_cpp.jsonl`。每种方法先预热一次，再将三种方法的六种执行顺序各运行两遍。加速比为优化堆归并与平衡行归并各自十二次用时的中位数之比，按未取整的纳秒值计算。编译选项为 `-O2 -std=c++17 -DNDEBUG`。堆归并按 Bernstein 的方法直接替换堆顶后下滤，比较键包含原下标。[Bernstein 论文](https://cr.yp.to/papers/sortedsums-19990928-retypeset20220327.pdf)
- **图 3(a)** 使用 `E03.json` 中种子 55 的 T、D 轨迹，第 0 轮是初始代表数。T 只做核指纹分组，D 合并扫描到的等值类，B 合用两者，E 在 B 的基础上允许早停。表 4 的星号表示三个种子均在首轮达到实际支撑且稀疏乘总数相同。
- **图 3(b)** 在每轴 256 和 4096 项的固定双尺度输入上并列两种实现。CPython 数据来自 `scales256_phases.jsonl`（256 项，三个种子各三次）和 `large_phases.jsonl`（4096 项，种子 55 的一次完整四轮运行）。优化 C++17 原型使用 `kernel_cpp.jsonl` 相应规模的六次计时，三个种子各测两次。每条堆叠柱的分母是该实现、该规模的端到端总用时之和，分子是同组的阶段用时之和。核采样包括抽素数和求核向量，分组包括指纹计算、基数分组和和值核验，四段以外的时间归入 Other。C++17 的收尾包括最终父指针压缩，CPython 将这一步归入 Other。四行的精确占比见 `results/tables_from_archive/figure_data.json` 的 `phase_shares`。
- **第 5.3 节 C++17 实验** 使用 `kernel_cpp.jsonl` 的 24 条记录，在 256、512、1024、4096 四档各测六对。编译器另加 `-DPAIR_SUM_NO_MAIN` 以链接共用的输出类型和堆实现。计时覆盖将全部三元组写入内存，输入生成与结果核验在计时区间外。每个种子各测一次原型先、一次堆先。原型与堆归并各自六次中位用时之比依次为 7.99、7.18、6.76、7.53，汇总在 `kernel_cpp.csv`。4096 项时中位用时为 6.2674 s 和 0.8324 s。按六次未舍入用时合计，抽素数与求核向量占 47.5%，指纹分组与核验占 27.0%，见证抽样占 17.2%，收尾占 5.7%，其余占 2.5%（分别舍入后共 99.9%）。`raw/kernel_cpp_runs.jsonl` 原样保留顺序平衡复测的 24 条逐次记录，`raw/kernel_cpp.jsonl` 为同一批记录附上输入族与运行环境，沿用原版表图读取格式。源码摘要和计时口径见 `raw/kernel_cpp_environment.json`。
- **早停对照** 见 `paired_early.jsonl` 和生成的 `paired_early.csv`。B 与 E 在相同输入和种子上配对。512、1024 项各用三个种子，4096 项有一对。先按种子计算 `100 × (1 − E用时/B用时)`，再取中位数。

C++ 两个程序均要求输入轴非空、有序且所有坐标及成对和可用有符号 64 位整数表示。读入后先以 GCC/Clang 的 `__int128` 计算最小和与最大和，超出范围即报错退出。核指纹与堆归并的配对计时，以及七组 20 种子与峰值工作集测量，均从 `src/` 编译。同一组四份原生源码的 SHA-256 分别保存在 `raw/kernel_cpp_environment.json` 和 `raw/extended_native_manifest.json` 中。两种核实现另外采集的 24 对计时及补丁见[实现对照](comparison/README.md)。

以下是重测两个独立对照的入口。

```sh
python src/early_comparison.py --output results/paired_early.jsonl
python src/kernel_cpp_experiment.py --raw results/kernel_cpp
```

## 输入、种子和输出核验

表 2(b) 及扩展双尺度输入的数据种子均为 9369。linear 在每轴从整数区间 `[0, 2n)` 无放回抽取 n 个坐标。outliers 使用同一组 linear 输入，随机选取每轴的 k = floor(n / log₂ n) 个位置（n 为 2 的幂）。两轴的替换值分别是 4nt 和 4n(k+1)t，1 ≤ t ≤ k，排序后均位于高端。distinct 取 `X[i]=i`、`Y[j]=nj`。

scales 的每个数组从低段 `[0,a)` 和高段 `[8b,9b)` 各抽取 n/2 个整数。CPython 3.13.15 的 `random.Random(9369)` 依次抽取 X 低段、X 高段、Y 低段、Y 高段。n 为 256、512、1024、2048、4096 时，`(a,b)` 分别为 (384,4224)、(1024,16384)、(2048,45056)、(5120,163840)、(12288,552960)。表 4 的 blocks、scales 常规输入和 C++ 固定轮数配对使用种子 55、1729、20261128。C++ 配对实测的四档输入在种子 55 下的稀疏矩阵向量乘次数是 1531、3067、6139、24571。4096 项、种子 1729 首轮使用两个素域，全程 49142 次稀疏乘。

小规模及表 3、表 4 的带标输出逐项与独立排序结果核对。大规模计时逐项核对下标与和值、严格次序和总数。表 5 包含八种同值多根排列、863 组独立交叉用例（其中 12 组强制模 2 指纹碰撞），另有 2049 组固定轮数有理数输入。完整环境记录见 `raw/environment.json`，各配对计时记录也包含输入哈希、求解种子及核对数目。

## 例 1 原构造、随机种子与进程峰值工作集

例 1 固定 X[i] = i、Y[j] = isqrt(n) × j。双尺度输入沿用原文数组和输入种子 9369。下列七组各使用同一组预先确定的 20 个不同伪随机求解种子。每次测量均单独启动单线程进程，每组先用额外的种子预热，再按固定的随机次序交错测量。所有运行均核对全部 n² 个三元组的下标、和值、严格次序和总数。

| 输入 | n | 首轮代表数 | 首轮恰达 S | 首轮用 1 / 2 个素域 | 原型中位用时 (s) | Q1–Q3 (s) | IQR (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| scales | 256 | 11674 | 20/20 | 19 / 1 | 0.01816 | 0.01790–0.01839 | 0.00050 |
| scales | 512 | 43559 | 20/20 | 19 / 1 | 0.07033 | 0.06926–0.07094 | 0.00168 |
| scales | 1024 | 125581 | 20/20 | 20 / 0 | 0.28643 | 0.28413–0.28981 | 0.00568 |
| scales | 4096 | 1546738 | 20/20 | 19 / 1 | 5.88483 | 5.79147–5.92071 | 0.12924 |
| example1 | 256 | 4336 | 20/20 | 18 / 2 | 0.01519 | 0.01492–0.01549 | 0.00057 |
| example1 | 1024 | 33760 | 20/20 | 16 / 4 | 0.25281 | 0.25055–0.26386 | 0.01331 |
| example1 | 4096 | 266176 | 20/20 | 18 / 2 | 5.77520 | 5.66135–5.83792 | 0.17657 |

例 1 三种方法的中位用时及行树记录读取量如下。

| n | 行归并 (s) | 优化堆 (s) | 核指纹 (s) | 行树读取/输出项 |
|---:|---:|---:|---:|---:|
| 256 | 0.00262 | 0.00252 | 0.01519 | 5.8833 |
| 1024 | 0.05059 | 0.04983 | 0.25281 | 6.9405 |
| 4096 | 1.20895 | 0.94953 | 5.77520 | 7.9697 |

在 n=4096 的例 1 原构造上，行归并、堆归并、核指纹的进程峰值工作集中位数依次为 583.0、260.5、597.8 MiB。分别减去 256 MiB 完整输出数组容量，差值为 327.0、4.5、341.8 MiB。进程峰值含运行时内存，且峰值出现时输出未必已全部驻留，这些差值只作算术比较。双尺度输入上三种方法的峰值中位数依次为 578.7、260.5、602.7 MiB。

分位数按线性插值计算（Python statistics.quantiles 的 inclusive 规则）。首轮和所有轮次的素域数分别记录。完整 CSV 同时列出三种方法的用时与峰值工作集。Windows 的 PeakWorkingSetSize 在算法返回、核验开始前读取，单位为 MiB（2²⁰ 字节），包括输入、完整输出与进程运行时。4096² 个 16 字节三元组的输出数组恰为 256 MiB。计时覆盖算法和输出写入。同一优化原型用于两项实验。20 种子实验每次单独启动进程，四档配对计时则在同一进程内交换核指纹与堆归并的运行次序，两组中位数分别计算。

```sh
python run.py --tables-only
python run.py --extended
```

第一条从原始记录重建表格及扩展统计。第二条在新进程中重跑扩展实验，结果写入 results/extended。20 个种子、编译器和输入摘要见 raw/extended_native_manifest.json，360 条逐次记录见 raw/extended_native.jsonl，例 1 的逐层记录数见 raw/extended_example_levels.json。

## 选轴、半预算抽样与第二轮合并

单独重跑选轴、半预算抽样与稀有等式实验使用以下命令。生成的记录以文件名与 `raw/` 中的归档对应，`extra_summary.json` 汇总百分比和逐轮代表数。

```sh
python src/extra_cases.py --out results/extra/raw
```

- `axis_levels.json` 使用基准程序的 `--levels` 统计归并输入记录数。例 1 原构造在 n=256、1024、4096 时分别按两轴分行，转置后的层记录数还逐层比对区间并集的闭式。4096 项时两个方向的平均读取量为 7.97 和 2.16 条/输出项。对称构造取 m=16、64、256、1024，n=2m，两轴都是低段 0,…,m−1 与高段 4m²+√m j（0 ≤ j < m）的并。脚本核对支撑 5m−2+√m(m−1)，并检验前 log₂√m 个归并层的记录数下界。小规模另以稳定秩桶恢复转置结果的原下标次序。
- `half_budget_seeds.jsonl` 固定 blocks 输入（数据种子 2013）和 672 对预算，求解种子从 0 至 19。每次重用表 3 的同样本处理与有理数参照，并核对全部 12544 个三元组。分母为 12544−6648=5896，20 次核指纹冗余消去比例的最小值、中位数和最大值依次为 95.88%、98.79%、100.00%。论文表 3 本身仍取种子 55。
- `rare_rounds.json` 记录 n=64、L=4n² 的示例。两轴均以 0,…,62 开头，末项分别是 L 和 L+62。两个混合区间只在 L+62 重叠，对应 (0,63) 与 (63,62)。使用标准策略 T、每轮 768 对、种子 55，活动代表数依次为 4096、252、251、251。该跨区间等式在各轮的直接训练抽样中分别出现 0、4、0 次，输出与独立排序逐项相同。另用固定种子 0–19 重跑同一输入，逐轮日志见 `rare_seed_trials.jsonl`。4 次在首轮达到 251，另外 15 次在第二轮达到，最后 1 次在第三轮达到。
- `mod2_rounds.jsonl` 逐种子记录表 5 的前缀核验和整轮回退。12 次均做两轮，每轮尝试 8 维，共 192 次前缀失败、24 次整轮回退。表 4 的专用对照在 `E03.json` 中只取种子 63，每轮上限 2 维，两轮共 4 次前缀失败、2 次回退。

`python run.py --tables-only` 从归档生成 `results/tables_from_archive/extra_summary.json`。只想复算两个 Python 例子时，可在独立命令末尾加 `--python-only`。

## 脚注反例

```sh
python mundhra_trace.py
```

脚本追踪 Mundhra 预印本算法 2.1 第 9 行。取 `X[i]=i`、`Y[j]=nj`，n 为 2、3、4、5 时，指针分别前移 4、14、33、64 次。脚本同时核对完整输出和闭式 `(n³+n−2)/2`。[对应预印本](https://arxiv.org/abs/2504.16393v1)

实验代码与复现说明采用 [MIT 许可证](LICENSE)。论文详细版单列在 [supplement/](supplement/) 目录。
