# 小和集 X+Y 全输出排序的复现实验

本仓库对应《比较加法模型下小和集 X+Y 的全输出排序算法》。两种算法都输出全部三元组 `(X[i] + Y[j], i, j)`，和值相等时按原下标对排序。仓库收录 C++17 与 CPython 实现、固定种子、原始计时和操作计数，以及表 2–5 和图 2–3 的生成程序。

Reproducibility materials for *Full-output sorting of X+Y with small support in the comparison-addition model*. Run `python run.py --tables-only` to reconstruct the published values from the original logs. Run `python run.py --table 3` to regenerate and check the common-sample experiment, including the exact rational reference.

## 环境与首次运行

在仓库根目录执行以下命令。归档实验使用 Windows 11、Intel Core Ultra 9 275HX、64 位 CPython 3.13.15 和 GCC 15.1.0。计时内核均为单线程，驱动程序按顺序启动各次测量。复算计数与表格只用 Python 标准库，保持 Python 默认的断言设置即可。重测 C++ 需要支持 C++17 和 `__int128` 的 GCC 或 Clang，默认编译器为 `g++`，也可通过环境变量 `CXX` 指定。

```sh
python run.py --tables-only
```

结果写入 `results/tables_from_archive/`。此命令从 `raw/` 中的原始记录重建全部表体、两图的数据、C++ 分阶段占比与早停对照。表 1 是相关工作的理论比较。重新测得的时间会随硬件、编译器和系统负载变化。表 2–5 的输出位置、单独重跑命令如下。

| 稿件 | 独立重新运行并核对 | 归档输入（位于 `raw/`） | 表体文件 |
| --- | --- | --- | --- |
| 表 2(a)、(b) | `python run.py --table 2` | `E03.json`、`external_cpp.jsonl`，分层读取量另见 `row_levels.jsonl` | `baselines.tex`、`timings.tex` |
| 表 3 | `python run.py --table 3` | `E02-batch.json`、`E02.json` | `batch.tex` |
| 表 4(a)、(b) | `python run.py --table 4` | `E03.json`、`large_kernel.jsonl` | `paths.tex`、`costs.tex` |
| 表 5 | `python run.py --table 5` | `tie_orders.json`、`cross_checks.jsonl`、`E01.jsonl` | `checks_cn.tex`、`checks_en.tex` |

逐表命令将重测记录写入 `results/table-编号/raw/`，核对成功后将表体写入同目录的 `tables/`。表 2 同时运行 Python 计数与 C++ 计时，其余三张表只需 CPython。可先用以下两条命令编译两个 C++ 基准并核对小规模输出。

```sh
python src/benchmarks.py --smoke
python src/kernel_cpp_experiment.py --raw results/cpp-smoke --smoke-only
```

完整重跑使用 `python run.py`，包括每轴 4096 项的四轮 CPython 计时、早停对照和 C++ 配对实验。输出位于 `results/full/`。`python run.py --counts-only` 运行其中的 Python 部分，输出位于 `results/counts/`。4096 项输入的一次全输出含 16777216 个三元组，归档 CPython 测量的峰值工作集约为 4.41 GiB。

## 表 3 的共同样本

每轴 112 项，分块数据种子为 2013，抽样种子为 55。两轴均有 112 个不同坐标，故 `d0 = 224`。固定轮数策略每轮的预算是 `6 × 224 = 1344` 对。表 3 使用其中一半，即 **672 对同值项**，涉及 634 个不同的目标和值，删去零行和重复行后有 311 条约束。四种处理读取同一份序列化样本，数据保存在 `E02-batch.json` 的 `draws`、`observed`、`rows` 和 `field_rng_state` 字段中。

初始有 12544 个待排序项。直接合并扫描到的等值类消去 837 个（6.7%），有限域核指纹消去 5803 个（46.3%）。两项百分比都以 12544 为分母。`src/rational_reference.py` 在有理数域上独立消元，逐项核对每个格的代表编号。

## 图 2、图 3 和阶段计时

绘图使用 Matplotlib。两张图都可从归档日志重绘为 PDF 和 SVG。

```sh
python -m pip install matplotlib==3.11.2
python src/plot_figures.py --raw raw --out results/figures_en --lang en
python src/plot_figures.py --raw raw --out results/figures_zh --lang zh
```

中文图需要宋体或思源宋体等脚本支持的中文衬线字体。稿内英文版对应 `results/figures_en/figure2.pdf` 与 `figure3.pdf`。数值另见 `results/tables_from_archive/figure_data.json`。

- **图 2 和表 2(b)** 使用同输入、同输出的单线程 C++ 对照。图 2 的 512、1024 项记录见 `figure_row_timings.jsonl`，2048、4096 项记录见 `external_cpp.jsonl`。每种方法先预热一次，再将三种方法的六种执行顺序各运行两遍。加速比为优化堆归并与平衡行归并各自十二次用时的中位数之比，按未取整的纳秒值计算。编译选项为 `-O2 -std=c++17 -DNDEBUG`。堆归并按 Bernstein 的方法直接替换堆顶后下滤，比较键包含原下标。[Bernstein 论文](https://cr.yp.to/papers/sortedsums-19990928-retypeset20220327.pdf)
- **图 3(a)** 使用 `E03.json` 中种子 55 的 T、D 轨迹，第 0 轮是初始代表数。T 只做核指纹分组，D 合并扫描到的等值类，B 合用两者，E 在 B 的基础上允许早停。表 4 的星号表示三个种子均在首轮达到实际支撑且稀疏乘总数相同。
- **图 3(b)** 使用 CPython 计时。`scales256_phases.jsonl` 保存 256 项的九次运行，各阶段用时之和除以端到端总用时之和。`large_phases.jsonl` 保存 2048、4096 项的测量，图中 4096 项使用种子 55 的一次完整四轮运行。四个计时区间之外的时间计入 Other。
- **第 5.3 节 C++17 实验** 使用 `kernel_cpp.jsonl` 的 24 条记录，在 256、512、1024、4096 四档各测六对。编译器另加 `-DPAIR_SUM_NO_MAIN` 以链接共用的输出类型和堆实现。计时覆盖将全部三元组写入内存，输入生成与结果核验在计时区间外。原型与堆归并的中位用时比分别为 10.3、9.3、8.7、8.3，汇总在 `kernel_cpp.csv`。4096 项的阶段占比按六次原型运行合计，抽素数与求核向量占 55.9%，指纹分组与核验占 21.8%，见证抽样占 15.5%，收尾占 4.9%，其余约 2% 包括初始化和活动集维护。
- **早停对照** 见 `paired_early.jsonl` 和生成的 `paired_early.csv`。B 与 E 在相同输入和种子上配对。512、1024 项各用三个种子，4096 项有一对。先按种子计算 `100 × (1 − E用时/B用时)`，再取中位数。

以下是重测两个独立对照的入口。

```sh
python src/early_comparison.py --output results/paired_early.jsonl
python src/kernel_cpp_experiment.py --raw results/kernel_cpp
```

## 输入、种子和输出核验

表 2(b) 及扩展双尺度输入的数据种子均为 9369。linear 在每轴从整数区间 `[0, 2n)` 无放回抽取 n 个坐标。outliers 从相同种子的 linear 输入出发，每轴替换 `floor(n / floor(log2 n))` 个坐标（测试的 n 为 2 的幂）。distinct 取 `X[i]=i`、`Y[j]=nj`。

scales 的每个数组从低段 `[0,a)` 和高段 `[8b,9b)` 各抽取 n/2 个整数。CPython 3.13.15 的 `random.Random(9369)` 依次抽取 X 低段、X 高段、Y 低段、Y 高段。n 为 256、512、1024、2048、4096 时，`(a,b)` 分别为 (384,4224)、(1024,16384)、(2048,45056)、(5120,163840)、(12288,552960)。表 4 的 blocks、scales 常规输入和 C++ 固定轮数配对使用种子 55、1729、20261128。C++ 配对实测的四档输入在种子 55 下的稀疏矩阵向量乘次数是 1531、3067、6139、24571。4096 项、种子 1729 首轮使用两个素域，全程 49142 次稀疏乘。

小规模及表 3、表 4 的带标输出逐项与独立排序结果核对。大规模计时逐项核对下标与和值、严格次序和总数。表 5 包含八种同值多根排列、863 组独立交叉用例（其中 12 组强制模 2 指纹碰撞），另有 2049 组固定轮数有理数输入。完整环境记录见 `raw/environment.json`，各配对计时记录也包含输入哈希、求解种子及核对数目。

## 脚注反例

```sh
python mundhra_trace.py
```

脚本追踪 Mundhra 预印本算法 2.1 第 9 行。取 `X[i]=i`、`Y[j]=nj`，n 为 2、3、4、5 时，指针分别前移 4、14、33、64 次。脚本同时核对完整输出和闭式 `(n³+n−2)/2`。[对应预印本](https://arxiv.org/abs/2504.16393v1)

代码和随附文档采用 [MIT 许可证](LICENSE)。实验原型和复现脚本的开发与调试使用过 OpenAI Codex，桌面版构建号为 26.1120.6357.0。
