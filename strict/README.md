# Sorting small sumsets using only comparisons of pair sums

**Working note · 16 December 2026 · strict-v1**

[Proof (PDF)](https://github.com/WLDKK/xy-sorting-repro/releases/download/strict-v1/strict-pair-sums.pdf) · [LaTeX source](proof.tex) · [Reference implementation](strict_pairs.py) · [Check results](checks.json)

Given sorted real arrays of length `n`, let `S` be the number of distinct sums and `N = n²`. The only input-dependent queries compare `X[i]+Y[j] < X[k]+Y[l]`. The output lists every original pair in increasing order of (sum, i, j), including repeated coordinates. The note gives a Las Vegas expected total time bound of **O(N + S log n)** and worst-case **O(N)** space. For `S = O(N/log n)` this matches the writing cost in expectation. The general case `S = Θ(N)` still permits a logarithmic factor.

The partial grid contains all cells in a marked row or column, including cells marked at both ends. A spanning forest records actual equalities. Enlarging the mark set by three labels bounds the total weight of exceptional equalities. A single batch of independent staircase samples then suffices. With `T = 2^ceil(log₂(n)/4)` the expected number of representatives is at most `S + O(n^(7/4))`. Section 4 also derives the looser exponent 15/8 for the earlier marking probability.

## 中文说明

本目录是一份供独立复核的研究札记。对实数输入只比较两个原始成对和。先对随机标记的部分行列排序，由同值格建立森林，再用一批阶梯抽样和经核验的有限域核指纹分组。收尾只排序代表，按秩恢复全部原下标。文中给出了双重计数证明、核采样与碰撞分析，并将整数运算、随机位、预处理和写出计入总时间。

[原多轮实验版本 v1.4.4](https://github.com/WLDKK/xy-sorting-repro/releases/tag/v1.4.4) 的计时和压缩率专属于当时的算法。本目录只报告新方法的正确性及结构核验。该札记使用了生成式 AI 协助推导、审查和实现，尚待同行独立复核。

## Run from the repository root

```sh
python -B strict/verify.py
```

Requires Python 3.10 or later and the standard library. The recorded run used CPython 3.13.15. Keep assertions enabled. The command prints JSON to stdout. Compare it with [checks.json](checks.json). To typeset the note, run `pdflatex proof.tex` twice from the `strict` directory.

```python
from strict.strict_pairs import sort_indices

x = [0, 0, 1, 3]
y = [-1, 0, 1, 1]
def less(i, j, k, l):
    return x[i] + y[j] < x[k] + y[l]

pairs, counts = sort_indices(len(x), less, seed=55)
triples = [(x[i] + y[j], i, j) for i, j in pairs]
assert triples == sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
```

The sorter only receives the length and the strict comparator. Provide nondecreasing arrays of equal length and exact comparisons. A numerical sum can be written once per output pair. Integer seeds reproduce finite tests. Omitting the seed uses the system random source. The mathematical argument uses independent fair bits. Python emulates the control flow with native integer arithmetic. The counters count comparator calls and requested bits, not wall time or total RAM operations.

## What the checks cover

- [verify.py](verify.py) compares every output with a full reference sort on exhaustive, rational and skewed inputs, forced marks and forced modulus-2 collisions. It also checks the degree and validity of finite scalar recurrences against Gaussian elimination.
- [structure.py](structure.py) reconstructs components independently from cliques on listed cells, checks the crossing property and weight at most three for each augmented mark set, verifies rank bounds over small fields and enumerates exact training laws on three small grids. It includes a fixed-prime counterexample.
- The examples use the original blocks generator with seed 2013, the overlapping two-scale generator with seed 9369 and the progressions `X[i] = i`, `Y[j] = 16j`. Both marking powers use solver seed 55. A seed fixes a pseudorandom stream. Changing the marking power changes which parts of the stream are used.
- The code reuses the staircase, stable output and sparse field routines in [src](../src/). The original [reproduction commands](https://github.com/WLDKK/xy-sorting-repro/tree/v1.4.4) apply to the earlier manuscript. The formal estimates follow from the proofs. The finite checks help detect errors in the construction and its implementation.

**Status.** This is a preliminary research result. OpenAI Codex contributed to the proof, adversarial review, implementation and writing. Independent mathematical review and attribution checks are welcome.
