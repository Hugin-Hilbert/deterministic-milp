# Deterministic single-exponential time for mixed integer linear programming

[Read the paper (PDF)](paper/deterministic-ilp.pdf) · [LaTeX source](paper/deterministic-ilp.tex) · [References and dependencies](SOURCES.md)

**Preprint · 13 December 2026**

We give a deterministic algorithm for mixed integer linear programming. The exponential dependence is on the number of integer variables. The algorithm supports feasibility, recovery of a feasible point, exact linear optimization and detection of unboundedness.

## Results

Let $n$ count integer variables, $k$ continuous variables and $m$ original constraints.

| Setting | Bound |
| --- | --- |
| Explicit rational data of total length $L$, with no prescribed box | $2^{O(n)}\operatorname{poly}(L)$ bit operations |
| Explicit real data with integer variables in $[-2^b,2^b]^n$ | $2^{O(n)}\operatorname{poly}(m,k,1+b)$ arithmetic, comparison and control steps |
| Compact convex set in that box, accessed by exact intersection tests | $2^{O(n)}\operatorname{poly}(1+b)$ queries and additional bit operations for integer feasibility and recovery |

A query asks whether the convex set meets at most $6n+2$ closed rational halfspaces simultaneously. For the projection of a linear program, this costs one continuous LP on the original variables. The algorithm needs no inner radius or bound on the separation of objective values.

The real-data result uses the arithmetic model and LP theorem of [OpenAI](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/Strongly-polynomial-linear-programming-November-24-2026/paper.pdf). The bit bound for rational systems uses only polynomial bit-time LP. The dependence on the box exponent $b$ is necessary in the scalar model.

## Development of the result

On 29 November 2026, before the [public release of GPT-6.3 Astra on 11 December](https://help.openai.com/en/articles/6825453-chatgpt-release-notes), we recorded an $O(\sqrt{\log\log n})$ bound on the covering radius of the cube for stable unimodular lattices in the given coordinates. That argument used the [October subgaussian rounding theorem of Letwin, Reis and Rothvoss](https://arxiv.org/abs/2610.29238v2). Their [December paper](https://github.com/btletwin/ip/blob/da2eda07b9e1aa1b700fc75df69d88f107faf7a5/integer-programming-pdflatex.pdf) gives a dimension-independent covering bound for the cube and a randomized single-exponential algorithm for integer programming.

When we first read their December manuscript, we had not obtained a single-exponential algorithm for general integer programming. The deterministic algorithm in this preprint came afterwards. It uses their geometric smoothing lemma and adapts their determinant accounting.

## Reading guide

- [Gaussian capacity](paper/capacity.tex) controls both branching and changes of metric.
- [The decision procedure](paper/search.tex) bounds the search tree and the sizes of its rational queries.
- [Mixed integer optimization](paper/lp.tex) recovers an exact optimum from Boolean decisions.
- [Appendix A](paper/table.tex) gives the finite derivative test. [Appendix B](paper/lattice.tex) gives the deterministic lattice subroutine.

## Reproducing the checks

The paper builds with pdfLaTeX and latexmk. The checks require Python 3, NumPy and SciPy. From the repository root run

```sh
make pdf
python3 -m pip install -r requirements.txt
make check
```

The scripts check finite examples of the threshold simulation, Gaussian energy, matrix inequalities, lattice calculations and derivative quantization. They are not an implementation of the full algorithm or a formal verification. OpenAI models assisted in the research, writing and preparation of the checks.
