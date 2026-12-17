# strict-v2.1 · One-batch sorting

[Paper](paper/xy-sorting-bilingual.pdf) · [XeLaTeX source](paper/main.tex) · [Release assets](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v2.1)

The English version occupies pages 1–22 and the Chinese version pages 23–44. Both use the bibliography on page 45. Compile main.tex from paper/ with XeLaTeX until references stabilize. The release also supplies separate language editions, a flat TeX package and a self-contained experiment bundle.

## Reproduce from the repository root

Use CPython 3.13.15 with assertions enabled. The first command checks the numerical rows of Tables 2–6 directly against the manuscript. The remaining commands exercise the proof checks and matched sampling study.

```sh
python -B strict/verify_data.py
python -B strict/verify.py
python -B strict/validation/independent.py
python -B strict/validation/paired.py
```

- Tables 2–3 use the earlier [raw records](../raw/). In Table 3, Checks counts sum equality tests in fingerprint verification only. The failed first component accounts for one test and the second prefix for 5,803. Subsequent direct merges remove eight more representatives in the combined treatment.
- Table 4 and Figure 4 use the same ordered samples with and without the forest. See [instructions in Chinese](validation/README.md). The paired script regenerates the CSVs. The plotting script requires PyMuPDF.
- Tables 5–6 use [C++17 measurements](bench/archive/results.csv). For scales at n = 4096, the six-run medians were 0.803 s for heap merging, 5.76 s for repeated sampling and 3.54 s for one batch. The separate 20-seed study measures variability. All validated outputs agree even when more than S representatives survive.
- The [earlier note](https://github.com/WLDKK/xy-sorting-repro/blob/strict-v1/strict/proof.tex) and [strict-v1 release](https://github.com/WLDKK/xy-sorting-repro/releases/tag/strict-v1) document the first version.

## Native benchmark

```sh
cd strict/bench
g++ -O2 -std=c++17 -DNDEBUG -DPAIR_SUM_NO_MAIN forest.cpp pair_sum_benchmark.cpp -o run.exe
python -B run.py --check
python -B run.py
```

On Linux use -o run. The check compares 928 cases with Python and tests two out-of-range inputs. The full run writes to rerun/, leaving archive/ intact. The fixed-width harness checks both extreme sums in 128-bit arithmetic. Each timing includes materializing the output triples. The reference sorter accepts only n and a comparison function. See [source](strict_pairs.py).

The repository MIT license covers the software. The manuscripts are research texts by their named authors.
