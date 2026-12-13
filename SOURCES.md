# Source and dependency notes

The section numbers below refer to the indicated versions. The Git repository contains our text and checks. The external papers are linked at their sources.

## [LRR26a] Letwin, Reis and Rothvoss

[Strongly log-concave measures and lattices](https://arxiv.org/abs/2610.29238v2), version 2, 23 October 2026. The PDF SHA-256 is `855ff023a49a2386120f633acc97ffa32c5e09af144e9ddee3e60fbbf1d6e6bc`.

* Appendix B adapts the Gaussian variational argument in Section 3, especially equation (3.5) and Lemmas 3.1–3.4 on pages 10–12. It uses one finite list and bounds the effects of truncation and rational updates.
* The development note refers to Theorem 1.6 on page 5 and its proof in Section 4.3. The November estimate for the cube is a historical observation and plays no role in the proof of the results here.

## [LRR26b] Letwin, Reis and Rothvoss

[Integer programming in single-exponential time](https://github.com/btletwin/ip/blob/da2eda07b9e1aa1b700fc75df69d88f107faf7a5/integer-programming-pdflatex.pdf), research draft dated 12 December 2026. The Git revision is `da2eda07b9e1aa1b700fc75df69d88f107faf7a5`. The PDF SHA-256 is `65b3950a14ec6043d8c34c4ea750dc8a20e0e1d15b79664b46e7feed5a75d679`.

* Page 4 separates the randomized oracle guarantee in Theorem 1.1 from explicit rational integer programming in Corollary 1.2. Our Boolean oracle supplies exact intersection tests with a short list of halfspaces. We do not identify it with the separation oracle in Theorem 1.1.
* Lemma 2.2 on page 6 gives the two subspace updates that we use at the end of Appendix B. The input to these updates comes from the deterministic finite-list procedure.
* Sections 2.7 and 2.8 on pages 8–9 supply the determinant potential and the way to sum costs across a tree. Our Sections 2 and 3 use the actual section at each branch and a Gaussian capacity on that section.
* The only covering input is Lemma 4.3 on page 13. In Section 3.1 we apply it on the tested subspace with no auxiliary coordinates, using Gaussian integration by parts and both derivative bounds of the table. This lemma follows in LRR from their Theorem 4.1 and Corollary 4.2 on page 12. The application is existential and adds no sampling step.

## [OAI26a] OpenAI

[Strongly polynomial linear programming, introduction and Theorem 1](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/Strongly-polynomial-linear-programming-November-24-2026/build/introduction.tex#L9-L40), 24 November 2026. The [full paper](https://github.com/openai/math/blob/92b516ef8e2abf66c3db7aa31438d3010bc7956f/preprints/Strongly-polynomial-linear-programming-November-24-2026/paper.pdf) is pinned to the same revision. Its PDF SHA-256 is `96ac1c55365364382fa2eb8cb2b3c674400e24149a9ed781f2e4a6ed27000f68`.

Theorem 1 on page 1 supplies a deterministic algorithm for explicitly given real LPs in the scalar model stated there. We use exact feasibility, optimization and the improving-ray guarantee. No bound on the separation between two objective values is assumed. The arithmetic theorem in our Section 4 takes this result as an input. The rational bit-time corollary only needs a polynomial bit-time rational LP algorithm. The new Boolean table test, the threshold simulation and the lower bound on dependence on the domain are proved in this paper.

## [MV13] Micciancio and Voulgaris

[A deterministic single exponential time algorithm for most lattice problems based on Voronoi cell computations](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi.pdf), extended abstract. The PDF SHA-256 is `f5e1d2cffbac7bc1090a3afbec7c6bee0dd13796107ff2cb8f1fd1833723639a`.

Section 3, Theorem 3.1 and Corollary 3.3 on PDF page 4 give the deterministic exact Euclidean closest-vector algorithm used in Appendix B. We apply it to rational lattices and targets after clearing denominators. The recursion over cosets to enumerate all points in a ball is given in Appendix B.

## [OAI26b] OpenAI

[ChatGPT release notes](https://help.openai.com/en/articles/6825453-chatgpt-release-notes), entry of 11 December 2026, consulted 13 December 2026. This is the public rollout date of GPT-6.3 Astra. The development note reports the chronology of this project and makes no claim about when other groups obtained their results.
