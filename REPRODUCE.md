# Reproducing the finite checks

## Requirements

The exact calculations were tested with Python 3.12. Each check starts from the definitions in its program. The expected JSON files contain case parameters and comparison records. Neither the data nor the tests require an account. Use an ordinary copy of the files and do not enable the interpreter's optimization mode.

From the repository root run `python3 -IB verify.py`. Optionally, to verify the checksums separately, use `shasum -a 256 -c CHECKSUMS` on macOS or `sha256sum -c CHECKSUMS` on Linux. The checksum list covers the executable sources, the drawing program and their reference results. The verifier itself writes no files. Numerical checks use integer or rational arithmetic.

## Correspondence with the paper

| Section | Source | Scope and control |
|---|---|---|
| 2 and 3 | `checks/local.py` | All 19,530 words of lengths 1 through 6 over a five-element alphabet of increments. Also 562 continuous-law rank checks and 489 separate finite-alphabet checks using midranks. The latter are algebraic controls only. The N = r = 2 control also shows that a zero-mean product can change its second moment from 1/9 to 149/1260 under the peak condition. |
| 3 and 6 | `checks/affinity_check.py` | Bounds on the parameters, the sum over lengths of extensions, and secant inequalities. A deliberately incorrect choice of the larger coefficient is detected. |
| 4 | `checks/geometry.py` | Shared address sets, 122,884 pairs and 123,792 triples after fixing one word by translation. Omitting the second old word leaves shared cells in 20,155 tested configurations. |
| 5 | `checks/cover.py` | 451,504 configurations. The check uses actual retained cells. Omitting the removal at the old word in partial conflicts fails on 167,037 configurations. |
| 7 | `checks/cumulants.py` | For the independent-fitness cube, compute the complete peak-count law by a dynamic program on prefixes of the fitness ranking. Compare its scalar cumulants with joint cumulants summed over tuples including repetitions. |
| 7 and 9 | `checks/exponents.py` | Rational checks of the regrouping of exponents, the strict slack needed for high orders and the normalization of the modular limit. |
| 9 | `checks/modules.py` | Independent-block variance, the count of common competitors at distance two and the polynomial identity for integer powers, for sizes or orders 2 through 256. |
| Appendix B | `checks/ring4.py` | Simplex integration and two choices of alternating centres give peak probability 1066199/9979200, mean count 1066199/623700 and planted mean rank statistic 1070497/13860587. |

A pair of ordered words can be translated so that the first word is zero. In the geometric tests a triple then has two remaining free words. For the connected cumulant tests the first word is zero and the remaining words are sorted and weighted by their multinomial multiplicities. This represents 112,812 ordered tuples across the tested orders and sizes. All 6,007 disconnected tuples have zero joint cumulant. For r = 3 the normalized indicators at words 000, 111, 001 have joint cumulant -1/3 even though the first two address balls are disjoint.

The 64 inputs in `expected/geometry.json` specify N and r. The 55 records in `expected/cover.json` also specify a mode. Mode 0 uses one old word. Modes 1 and 2 exhaust one and two additional old words respectively. Mode 3 uses four fixed lists of old words, including tests with a mark across the cyclic boundary. Every new word is enumerated. Test sets can overlap. Do not treat the reported counts as independent random observations.

## Figures

In a clean copy of this directory use Python with ReportLab 4.4.9, then run `python3 -IB figures.py`. It writes `matching.pdf`, `cover.pdf` and `blocks.pdf` under `figures/` and replaces those three names if present. Use an empty directory containing a copy of the script if you want to keep earlier renderings. ReportLab is unnecessary for the exact checks.

The third figure uses the analytic independent-block limit. At offset x = r - log2(N) it plots erfc(2^(-x/2)/4). Its value at zero is about 0.724. This is not a numerical fit or a prediction of the critical curve for overlapping windows.
