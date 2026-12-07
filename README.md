# Separating Arrival-Time Incentive Compatibility from Position-Server Fairness in Online Bipartite Matching

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24931469.svg)](https://doi.org/10.5281/zenodo.24931469)

**Yuanhongde Wang** · December 7, 2026 · cs.GT / cs.DS · [ORCID 0009-0002-0915-1481](https://orcid.org/0009-0002-0915-1481)

[Read the paper](paper/main.pdf) · [Verification transcript](scripts/results.txt) · [Build status](BUILD_STATUS.txt)

On a fixed weighted market in uniformly random arrival order, ordinary arrival-time incentive compatibility (IC) gives each position the same probability of service. Position-server fairness (PSF) gives each position the same probability of receiving each particular server. Allowing these server probabilities to vary improves the worst-case reward even when every user must receive a server on a complete four-by-four market.

| Complete market | Use of servers | Ordinary IC | Sharp PSF ratio |
| --- | --- | ---: | ---: |
| 3 × 3 | Optional | ≥ 14/31 | 4/9 |
| 3 × 3 | Full | = 4/9 | 4/9 |
| 4 × 4 | Optional | ≥ 477/1178 | 2/5 |
| 4 × 4 | Full | ≥ 68/177 | 3/8 |

Each guarantee applies to every nonnegative real weight matrix of that size. The LP duals establish optimality for policies using favorites and relative ranks. The manuscript extends the primal guarantees to general weights by mixing with the transportation policy. A separate upper bound allows arbitrary cardinal observations in the three-user full-use case. The optimal uniform ordinary-IC ratio over balanced complete markets remains open. [December PSF benchmark](https://arxiv.org/abs/2612.05194v1)

For arbitrary revealed neighborhoods, including empty rows, the optimal optional ratio under either fairness condition is exactly 1/n for any positive number of servers and n users. A random position served at its favorite feasible server gives the lower bound. The rectangular upper bound uses a star and a single-edge input. Chakraborty and Gupta previously proved the balanced upper bound using stars and perfect matchings. [September result, Theorem 4.1](https://arxiv.org/html/2609.36311v1#S4)

## Reproduce the certificates

From the repository root, run with Python 3.10 or newer. Default verification uses the standard library.

```bash
mkdir -p .build
OPENBLAS_NUM_THREADS=1 python3 scripts/verify.py > .build/results.txt
diff -u scripts/results.txt .build/results.txt
```

The verifier reconstructs 26 LPs, checks rational primal and dual feasibility and equality of objectives, then runs the policy on 1,586 labeled profiles across the programs. It enumerates all 34,796 profile/order pairs and propagates exact coin probabilities. The matrix mode also evaluates the transportation branch and the offline optimum. To reproduce the service matrix in Section 3, run

```bash
OPENBLAS_NUM_THREADS=1 python3 scripts/verify.py --matrix '[[3,0,0],[2,0,0],[1,0,0]]'
```

Rows represent users. A rational weight may be supplied as a JSON string such as `"1/3"`. Add `--required` to evaluate the full-use policy for a supported size. The sparse vectors in [the certificate bundle](scripts/certificates.json) follow the deterministic column and constraint order in [the verifier](scripts/verify.py). To rediscover candidate bases, run `OPENBLAS_NUM_THREADS=1 python3 scripts/verify.py --generate` in a working copy with NumPy and SciPy. This replaces that copy's bundle after exact checks. Other solver versions can return a different optimal basis.

## Check the Lean algebra

Run from this repository's root with the designated mathlib environment. Change the argument to `--dir` to use an equivalent local mathlib checkout. The verified toolchain is Lean 4.33.1 and the mathlib revision is `0df444a360eaa60ab8c11dca51a86af692955474`.

```bash
mkdir -p .build
PATH="$HOME/.elan/bin:$PATH" lake --dir "$HOME/open-math-agents/.oma/formal-conjectures" env lean lean/OnlineICMatching.lean > .build/lean.log
diff -u lean/verification.log .build/lean.log
```

The [formalization](lean/OnlineICMatching.lean) proves the strict comparisons, threshold summation, charging and convex-mixture inequalities, the three-user PSF value, and the algebra and limiting steps of the full-use upper bound. The [Lean transcript](lean/verification.log) lists the axioms for each theorem. The paper supplies the probabilistic premises and the Python verifier checks the finite LPs.

## Build the manuscript

```bash
cd paper && pdflatex -halt-on-error main.tex && bibtex main && pdflatex -halt-on-error main.tex && pdflatex -halt-on-error main.tex
```

The checkout includes the generated `main.aux` and `main.bbl` so the first pass of this exact sequence resolves citations and cross-references. BibTeX regenerates the bibliography from [references.bib](paper/references.bib). The preprint PDF and [LaTeX source](paper/main.tex) use the same title and author information as the citation and deposit metadata.

## Citation and licenses

Use the preferred preprint entry in [CITATION.cff](CITATION.cff) (Zenodo DOI: [`10.5281/zenodo.24931469`](https://doi.org/10.5281/zenodo.24931469)). The [Zenodo metadata](.zenodo.json) describes the preprint.

The manuscript and files in `paper/` are © 2026 Yuanhongde Wang, licensed under [CC BY 4.0](paper/LICENSE). The verification code, certificates, and accompanying repository materials outside `paper/` are covered by the [MIT license](LICENSE).
