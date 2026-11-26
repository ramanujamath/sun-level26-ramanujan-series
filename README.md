# Two Ramanujan-type series of Sun and a level-26 generating function

**Author:** Sumit Kumar Jha (Greater Noida, India), <sumitkumarjha75@gmail.com>

This repository has the manuscript and verification code for a proof of two
series for 1/π that Zhi-Wei Sun conjectured ([arXiv:2505.02767](https://arxiv.org/abs/2505.02767),
Conjecture 1.2). Let

$$S_n(x)=\sum_{i,j=0}^{n}\binom{n}{i}^2\binom{n}{j}^2\binom{i+j}{i}x^{i+j}.$$

The two series are

$$\sum_{n\ge0}(7n+1)\frac{S_n(1/11)}{9^n}=\frac{5445}{104\sqrt{39}\,\pi},\qquad
\sum_{n\ge0}(1365n+181)\frac{S_n(1/18)}{16^n}=\frac{1377}{\sqrt2\,\pi}.$$

## How the proof works

On the curve x = t/(1+2t), z = t, the generating function Σ S_n(x) zⁿ equals
(1+2t)·Z(t). Here Z satisfies a third-order differential equation, and the
weighted sum Σ n S_n(x) zⁿ is a combination of Z and its derivative. Both
statements are proved by explicit algebraic certificates. Z is the level-26
modular form η(τ)η(2τ)η(13τ)η(26τ)/X^{7/4}, written in terms of a level-26
modular function X. Modular equations of degrees 3 and 5 show that
X(i√(3/26)) = 1/9 and X(i√(5/26)) = 1/16. The constants then follow from
the Fricke involution τ ↦ −1/(26τ).

## Contents

| Path | What it is |
|---|---|
| `paper/sun_level26.tex`, `paper/sun_level26.pdf` | Rewritten manuscript |
| `paper/certificate_data.txt` | Certificate lists, included verbatim in Appendix C |
| `paper/original_draft.pdf` | Original draft, kept for reference |
| `AUDIT.md` | Step-by-step audit and the changes made from the draft |
| `verification/` | Verification code (Python 3.8+, standard library only) |

## Running the checks

```bash
python3 verification/run_all.py
```

The run takes about 15 seconds and needs no packages. The scripts check:

- `check_certificates.py`: both certificate identities (3.3) and (3.7),
  exactly, as Laurent-polynomial identities, plus a negative control.
- `check_modular.py`: f_m(X(q), X(q^m)) = O(q^301) for m = 3, 5; the
  diagonal factorisations; the multipliers λ_m; and the final rational
  normalisations.
- `check_power_series.py`: independent series checks (not part of the
  proof). Sun's polynomials, the constant-term definition and the recurrence
  all give the same Z. The weighted identity (1.5) holds to O(t^41). The
  η-quotient equals Z(X), and (D_qX)² = X²g(X)Φ², both to O(q^61).
- `check_numerics.py`: both series and the special values agree with the
  stated constants to 55+ digits, and the Atkin–Lehner invariance of X is
  confirmed numerically.

## Building the paper

```bash
cd paper && latexmk -pdf sun_level26.tex
```

## Citation

See `CITATION.cff`.
