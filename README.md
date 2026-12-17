# PC-90180 · Finite undistillability far from PPT with positive key

[Proof (PDF)](proof.pdf) · [Proof source and references](submission/proof.md) · [Output](check_output.txt) · [Work log](log.md) · [Technical excerpts](trace/actions.jsonl)

Partial result for [PC-90180](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90180), [proposal 1985](https://github.com/OpenRSI-Foundation/physics-commons/issues/1985). For any prescribed number of copies, positive one-way key and undistillability up to that number coexist with distance arbitrarily close to one from **all** PPT states. The local dimension grows. Separately, at fixed local dimension four an explicit sufficient parameter for the Das–Bäuml–Horodecki family improves from doubly to singly exponentially small. **No single state is proved to work at all horizons.**

The first proof uses the expanded interval in Faisal's v2 Theorem 1, a relative bound for a modified QFT private-state mixture and a swap test against correlated PPT states. The second uses the separability of the complement of a maximally entangled projector and compares the odd terms to the entire positive support. The two constructions have different tradeoffs.

## Reproduction

Python 3.12.3 with assertions, standard library for the first script and NumPy 2.5.5 for the second:

~~~sh
python3 -IBS submission/exact.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB submission/matrices.py
~~~

The first checks finite sets of parameters with exact fractions, including a rational relaxation of the swap tail estimate. The second constructs small matrices, varies the QFT noise to cross the PPT threshold, checks the four-dimensional rotation and key entropy, and tests regrouped Schmidt-rank-two vectors. It uses fixed seeds and floating-point tolerances. It does not construct the exponentially large states or prove universal positivity. We invoke the cited all-copy theorem, not a new verification of its certificate. Expert verification; there is no official checker verdict.

Rebuild the PDF with Pandoc and TeX Live:

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, 50% each, supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) performed research, derivations, verification, code and drafting. Original text and data CC BY 4.0. Original software Apache-2.0. Cited material retains its own terms.
