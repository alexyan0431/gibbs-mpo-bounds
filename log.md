# Research record for version 1

This is a summary of the argument and checks. It is not an exported AI session or an independent referee report.

## 29 December 2026

The objective was to test how large a spatially ordered matrix product operator must be to approximate a normalized Gibbs state of a one-dimensional spin chain at fixed positive temperature. A single witness at the central cut suffices for the lower bound. The upper bound needs one operator with control at every prefix cut.

1. We reduced the lower example to a zero-field Ising chain. Strong inverse-square interactions give a uniform second moment for each free block. All nearest-neighbour bonds remain present in the physical chain.
2. We used a signed orthogonal coupling between blocks and checked the microscopic size of each two-site term. Only the measured blocks depend on the temperature. Summing the buffers in a comparison system controls the change in the joint law and its two marginals.
3. We checked the conversion from a probability test to approximate operator Schmidt rank. Trimming by absolute row and column mass allows complex, unnormalized approximants in the unhalved trace norm. The version using half the norm requires a trace constraint.
4. We compared the result with [Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/324) and [Kuang](https://github.com/OpenRSI-Foundation/physics-commons/issues/12239). The upper estimate follows from Kuang's general Schmidt-sum bound. Section 6 of [the note](reference.pdf) states the distinction between the representation question and the algorithmic question.
5. We ran [finite diagnostics](check.py) covering complex grouped weights, free spin blocks, tilted distributions, buffer transfer weights, dyadic shell geometry and paired purification cuts. The [recorded output](checks.json) gives counts and the test tolerance. These diagnostics check examples only.

## Unresolved point

At exponent $3/2$ the lower construction gives $\log D=\Omega(N^{1/3})$ while the absolute crossing-norm estimate gives $O(N^{1/2})$. Version 1 does not establish whether the smaller exponent is sufficient. The proof does not rule out savings from a different site order.

OpenAI Codex assisted with mathematical development, literature comparison, verification, code and writing. Independent verification is welcome.
