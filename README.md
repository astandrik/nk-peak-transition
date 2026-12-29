# Peak counts in adjacent NK landscapes

**Exact finite checks for a logarithmic transition in adjacent NK landscapes**, version 1.0.0.

Companion software for [Anton Standrik](https://orcid.org/0009-0004-3091-4951), *A logarithmic transition for peak counts in adjacent NK landscapes*.

[Preprint](https://www.alphaxiv.org/abs/2612.nk-peak-transition) · [Article DOI](https://doi.org/10.83249/14g9-5p56) · [Software DOI](https://doi.org/10.5281/zenodo.25748667) · [Reproduction](REPRODUCE.md) · [Contributions and rights](NOTICE.md) · [MIT license](LICENSE)

## Run the checks

From an extracted copy of the repository with Python 3.12, run

```sh
python3 -IB verify.py
```

The checks use the Python standard library. They require no network, external data or installation. Keep assertions enabled. The program verifies the input files against `CHECKSUMS`, recomputes the finite results, compares the complete records and exits with `PASS all finite checks` on success.

## What the checks cover

In a binary ring with N sites and interaction range K, each table uses a window of r = K + 1 consecutive sites. Its entries are independent samples from a common atomless law. A peak is a word whose fitness strictly decreases under each single-bit change. The paper asks when the number of peaks is close to its expectation.

- The local tests check cyclic shifts of window sums, conditional rank identities and the example of a four-bit ring using rational integration.
- The geometric tests check which cells can be shared by several candidate peak events. They exercise overlapping arcs, including pieces that meet across the end of the ring.
- The cumulant calculation compares a count by exact vertex rank orders with a sum over joint peak events. It includes the three-word example in which a prescribed order misses a connection.
- Further checks cover the algebra of the moment bounds and the independent-module comparison.

The proof is analytic. The finite calculations can expose errors in identities and case distinctions. They do not prove the limiting statements or identify the exact critical window of the adjacent model. All inputs are synthetic mathematical objects. No biological observations are used.

The optional script `figures.py` generates the three vector figures in the paper. It requires ReportLab. See [REPRODUCE.md](REPRODUCE.md) for the separate figure workflow.
