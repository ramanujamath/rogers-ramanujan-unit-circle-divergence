# The Rogers–Ramanujan continued fraction on the unit circle

Paper and verification scripts for

> Sumit Kumar Jha, *The Rogers–Ramanujan continued fraction on the unit circle*, preprint, December 2026.

Let K(q) = 1 + q/(1 + q²/(1 + q³/(1 + …))).

**Theorem.** If |q| = 1 and q is not a root of unity, then K(q) diverges, both in the classical sense and in the general sense of Jacobsen.

Schur (1917) settled the roots of unity: K(q) converges at a primitive m-th root of unity exactly when 5 does not divide m. Bowman and McLaughlin (2004) conjectured divergence almost everywhere on the unit circle.

**Idea of the proof.** For q = e^(2πiα) with α irrational, the matrix products that generate K(q) are bounded, by an absolute constant, along the denominators of the convergents of α. This comes from an exact relation between the products for α and for 1/α, in which a 2×2 matrix built from Faddeev's quantum dilogarithm turns out to be unitary.

**Status.** Preprint, not yet peer reviewed.

## Contents

| Path | What it is |
|---|---|
| `paper/rogers-ramanujan-unit-circle.pdf` | the paper |
| `paper/rogers-ramanujan-unit-circle.tex` | LaTeX source |
| `scripts/norms.py` | reproduces the table of norms in the last section, and tests the bound on random α |
| `scripts/identities.py` | checks the main exact identities numerically (difference equations, determinant, reflection, unitarity, renormalization) |

The proof does not depend on these computations.

## Running the scripts

Python 3.8 or later.

```
pip install mpmath numpy
python3 scripts/norms.py
python3 scripts/identities.py
```

Each takes about a minute or less. In our run the largest error reported by `identities.py` was 1.9e-14.

## Use of AI

AI tools (Claude, Anthropic) assisted in mathematical exploration, numerical computations, literature search and preparation of the text. The author has reviewed all of the content and takes full responsibility for it. See the declaration at the end of the paper.
