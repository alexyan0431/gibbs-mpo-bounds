# Fixed-error MPO lower bounds for long-range Gibbs states

**Liangchen Yan** · Tsinghua University  
Research note · Version 1 · 29 December 2026 · Not peer reviewed

[Read the seven-page note](reference.pdf) · [LaTeX source](reference.tex) · [Research record](log.md) · [Finite checks](check.py)

## Result

How large must a matrix product operator (MPO) be to represent a Gibbs state to constant global error? Consider an open chain of $2N$ qubits with site terms of norm at most $J$ and pair terms of norm at most $J/r^\alpha$ at distance $r$. Use the natural site order and an unhalved trace-norm error $0<\varepsilon<1$. The approximation can be an arbitrary complex operator.

For every fixed $1<\alpha<2$ and $\beta J\ge 60$, a single signed Ising interaction restricted to successively larger chains forces

$$
\log D \ge c_{\alpha,\beta J,\varepsilon}N^{2(2-\alpha)/3}.
$$

All nearest-neighbour bonds are present. At $\alpha=2$, the worst-case log bond dimension has order $\log N$. The coefficient in the lower bound may be very small. No practical threshold size, arbitrary-order lower bound or algorithmic hardness of local observables is asserted.

## Open problem

Fix $J=1$, $\alpha=3/2$, $\beta=60$ and $\varepsilon=0.1$. Does $\log D=O(N^{1/3})$ suffice for **every** Hamiltonian in the class, including noncommuting quantum interactions? The note establishes a worst-case lower bound of order $N^{1/3}$ and an upper bound of order $N^{1/2}$. Section 6 states what would decide the question.

## Relation to prior work

[Physics Commons PC-5539](https://openrsi.foundation/openrsi-physics/commons/p/PC-005539/) asks for an efficient algorithm to construct an MPS for the canonical purification above decay exponent two. [Titov #324](https://github.com/OpenRSI-Foundation/physics-commons/issues/324) gives a deterministic construction for bounded cut weight. [Kuang #12239](https://github.com/OpenRSI-Foundation/physics-commons/issues/12239) gives a general Schmidt-sum estimate and a randomized construction for a restricted class at logarithmic cut weight. Section 5 uses Kuang's estimate. Sections 1–4 give the fixed-error lower bound even when computational resources are unrestricted.

## Reproduction and versions

Run `python -B check.py` with Python 3.10 or later and NumPy. Standard output is JSON. Compare it with [checks.json](checks.json). Progress is printed to standard error. The reference run used Python 3.13.6 and NumPy 2.2.6. The tests cover three complex-weight examples, ten free spin blocks, twelve tilts, 48 buffer choices, 286 shell geometries and 18 paired cuts. They check finite identities only.

To rebuild the PDF, run pdfLaTeX on `reference.tex` three times with shell escape disabled. The diagram uses TikZ. A rebuild may have different timestamps. [SHA256SUMS.txt](SHA256SUMS.txt) identifies the files distributed in this version.

Please cite Liangchen Yan, *Fixed-error MPO lower bounds for long-range Gibbs states*, version 1 (2026), with the Git commit of the version used. The [research record](log.md) documents its scope. Subsequent versions can be compared against this commit.

## Disclosure and reuse

OpenAI Codex assisted with research ideas, mathematical derivations, checks, literature comparison, code and writing. The author welcomes independent verification.

Original text, figures and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python program is available under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0). These terms apply to this repository's original contributions. Third-party works remain subject to their own terms.
