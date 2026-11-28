# Arithmetic of the Joint Spectral Radius

Research by LostPatrol. This release contains a research overview and reproducible checks.

This project investigates the algebraicity of the joint spectral radius (JSR) for rational matrix families and its relation to finite spectrum-maximizing products. The examples here concern the pair of shear matrices $U = ((1,1),(0,1))$ and $\alpha U^\mathsf{T}$.

## Results represented here

- An exact search uses Farey recursion and quadratic-field comparisons to certify periodic plateaus in the Sturmian family. With a denominator bound of 2,000 and $1/2 \le \alpha \le 1$, it visits 31 plateaus and reports no unresolved gaps containing a parameter under the bound.
- For the classical Fibonacci parameter, a separate computation uses an explicit approximation and checks lattice certificates with exact arithmetic. For integer polynomials of degree at most $1,2,3,5,10$, respectively, the experiment excludes coefficient-height bounds $10^{299},10^{199},10^{148},10^{98},10^{52}$.
- The ongoing analysis studies positivity-preserving lifts from real algebraic to rational matrix families, the unbounded algebraic degrees possible on periodic plateaus, and a candidate pointwise connection between algebraicity and finite attainment for nonnegative matrix pairs. The general rational JSR question and the arithmetic nature of the Fibonacci parameter remain open here.

## Reproduce the checks

Use Python 3.13. The plateau search uses the standard library. The height check also uses SymPy.

```powershell
python -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt
.venv/Scripts/python.exe -B code/sturmian_jsr_exact_search.py --denominator 2000
.venv/Scripts/python.exe -B code/fibonacci_alpha_height_certificate.py --degrees 1,2,3,5,10
```

Inspect `all parameters certified` and `unresolved` in the first command's output. The exact plateau comparisons build on Morris and Sidorov's endpoint theorem. The classical Fibonacci counterexample to finite attainment is due to Hare, Morris, Sidorov and Theys. Both programs establish finite exclusions under their stated arithmetic bounds. [Sturmian plateau theorem](https://arxiv.org/abs/1107.3506) · [Fibonacci counterexample](https://arxiv.org/abs/1006.2117)

## Cite this research artifact

The [arithmetic counterexamples](COUNTEREXAMPLES.md) rule out specific strengthenings of the working moment and trace statements. Each example states the weakening it tests and gives an explicit certificate.

Primary papers and the exact source locations are listed in [SOURCES.md](SOURCES.md). Bibliographic entries are available in [references.bib](references.bib).

Use the versioned GitHub release and [CITATION.cff](CITATION.cff) to identify the exact snapshot. The released files are available under the [MIT License](LICENSE).

## Research commitment

[`research-commitment.sha256`](research-commitment.sha256) contains the SHA-256 digest of a retained private manifest for selected research documents. The manifest records each original file's SHA-256 and relative path, with two spaces as the delimiter and one LF-terminated entry per line. It is encoded in UTF-8 without a byte-order mark. To verify a later disclosure, hash the supplied manifest and compare it to this release, then hash each supplied file and compare it to its manifest entry. A match links the supplied bytes to the digest published with this snapshot. Authorship, validity of proofs and scientific priority require additional evidence.
