# Audit of the manuscript

This audit covers *Two Ramanujan-type series of Sun and a level-26 generating
function* (S. K. Jha). It compares the original draft
(`paper/original_draft.pdf`) with the rewrite (`paper/sun_level26.tex`).
Every finite claim was re-checked with the scripts in `verification/`, which
use only the Python standard library.

## Verdict

No mathematical errors were found. Every step of the proof was re-derived by
hand or checked by machine, and all constants are correct. The proof
depends on one external input, the level-26 modular parametrisation of
Campbell–Cooper–Ye (arXiv:2602.09352). We checked that input independently:
exactly to order q^60, and numerically for the Atkin–Lehner invariance.

## Step-by-step checks

| Claim | Status | How checked |
|---|---|---|
| Bound S_n(x) ≤ (1+√(2x))^{4n} and ρ < 512/625 (Lemma 2.1) | ✔ | By hand; ρ < 512/625 is equivalent to 1/√3 < 3/5 |
| Constant-term formula (2.2) for F | ✔ | By hand, including the discriminant identity; also by series comparison to O(t^11) |
| G = (1+2t)Z and the CT formula for H (2.6), (2.7) | ✔ | By hand; series check to O(t^41) |
| Certificate (3.3), c₀ = 60t(1+2t)^8 | ✔ | Exact Laurent-polynomial identity (1135-term a₀) |
| Certificate (3.7), c₁ = 12t²(1+2t)^4 | ✔ | Exact Laurent-polynomial identity (374-term a₁) |
| Division step: 4c₀Lφ = δ_u(a₀D^{-5/2}) + δ_v(b₀D^{-5/2}) | ✔ | By hand |
| Recurrence (3.4) from LZ = 0 | ✔ | Re-derived; the coefficient factors as (n(n−j)g_j − h_j)(n − j/2) |
| (3.6) and the definition of M | ✔ | Re-derived from θG = 2tZ + rθZ |
| Recurrence (n+1)k_n + (4n+2)k_{n−1} = 0 | ✔ | By hand |
| η-product identity Φ = Z(X) and D_qX = X√g(X)Φ (from [CCY]) | ✔ | Exact to O(q^61) |
| Invariance of X under Γ₀(26), W₂, W₁₃, W₂₆ (from [CCY]) | ✔ | Numerical; also found that W₂, W₁₃ send w ↦ 1/w and W₂₆ fixes w |
| Index and pole-count argument in Lemma 4.1 (bounds 128, 288 < 301) | ✔ | By hand |
| f_m(X(q), X(q^m)) = O(q^301) | ✔ | Exact integer arithmetic |
| Diagonal factorisations (4.8), (4.9) and root selection | ✔ | Exact, plus the bound q_* < 1/10 for m = 5 |
| D_q log w > 11/18 for q ≤ 1/7 | ✔ | Exact |
| Fricke rule Φ(−1/(26τ)) = −26τ²Φ(τ) | ✔ | By hand (the √ factors multiply to −26τ²) |
| Implicit-function formulas for Y′, Y″ and λ_m formula (4.10) | ✔ | Re-derived |
| Table of λ_m, g′/g, f-ratio; g(1/9), g(1/16) | ✔ | Exact |
| Final formula (4.14) and constants 81/(8√39π), 8/(5√2π) | ✔ | Exact (squares compared) and numerically to 55 digits |
| Normalisations 605/117 and 6885/8 in the final proof | ✔ | Exact |
| Theorem 1.1 itself | ✔ | Series summed directly to 55+ digits |
| Attribution: Sun, Conjecture 1.2, eqs. (1.14)–(1.15) | ✔ | Matches arXiv:2505.02767v4 (published in FCNT 2 (2026)) |

## Issues found in the original draft and how they were fixed

1. **Clashing notation.** `H` stood for both the upper half-plane and the
   weighted generating function. `Z` stood for both the power series Z(t)
   and the eta quotient Z(τ). In the rewrite the upper half-plane is ℍ and
   the eta quotient is Φ(τ).
2. **An unnecessary analytic argument (Section 4.2).** The draft proved
   that Z converges for |t| ≤ 1/9 by an ODE singularity argument, which needs
   Fuchs-type theory that was not stated. The rewrite instead uses
   Z = G/(1+2t) and Lemma 2.1, which already give convergence for
   |t| < 1/8.
3. **The ordering of the special-value proof was implicit.** Lemma 4.1
   used the positivity of X(τ_*), but the monotonicity argument that
   provides it appeared later. The rewrite proves the axis lemma
   (Lemma 4.3) first and explains why it applies once t₀ is known.
4. **Steps that were stated without derivation** now have one written out:
   the coefficient formula behind recurrence (3.4); the expansion of
   z∂P/∂z behind (2.7); how D_qX = −X√g(X)Φ near τ₀ follows from the Fricke
   rule; and where R(t₀) = −1 and R′(t₀) = 2λ_m/t₀ come from.
5. **Undefined or loosely defined terms.** The rewrite defines Atkin–Lehner
   involutions, gives explicit matrices, and explains "Hauptmodul" in plain
   terms. "Pole divisor of degree k" became "k poles counted with
   multiplicity". It also adds a short explanation of how a certificate
   proves a constant-term identity.
6. **External inputs are now marked as such.** The facts taken from
   Campbell–Cooper–Ye are collected in Proposition 4.1, and a remark
   records how each one was checked independently.
7. **Verifier dependency.** The Appendix D code in the draft needs SymPy.
   The new verifier uses only the Python standard library, includes a
   negative control, and adds independent series and numerical checks.
   Because the code now lives in the repository, Appendix D was replaced
   by a description of what the code checks (Appendix B). The certificate
   data stays in the paper (Appendix C), since the proof depends on it.
8. **Front matter.** The "Corresponding author" line was dropped because
   there is a single author. Author information now sits in the standard
   amsart fields. The AI-use statement now mentions Claude, which was used
   for this rewrite; edit it if you want different wording.

## Points for the author to confirm

- The proof uses Campbell–Cooper–Ye for two facts: that X is a Hauptmodul
  for Γ₀(26)+ (a single simple pole), and that Φ satisfies LZ = 0.
  Both are consistent with every check here. A referee may still ask for
  a precise theorem or table number in the final arXiv version of [CCY].
- The [CCY] reference points to v1 of the arXiv preprint. Update it if a
  journal version appears.
