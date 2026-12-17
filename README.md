# Critical Neumann Gap of the Simplex–Sphere Intersection at the Condensation Threshold

**PC-90159 · Statistical physics & mathematical physics**

For $N \ge 5$, let $M_N := \{q \in \mathbb{R}^N : q_i > 0 \text{ for all } i,\; \sum_{i=1}^N q_i = N,\; \sum_{i=1}^N q_i^2 = 2N\}$ carry the Euclidean occupation metric restricted to $T M_N$ and normalized intrinsic surface measure $\mu_N$, and let $\lambda_N := \lambda_N(2)$ be the Neumann spectral gap over the full real Sobolev space $H^1(M_N)$ (with no symmetry restriction and including even $N$ where $\{0,2\}^N \cap \partial M_N$ contains non-transverse boundary tangencies).

We prove unconditionally that there exist absolute constants $C, N_0 > 0$ such that

$$\lambda_N \ge \frac{1}{4} - C N^{-5/8} \quad (N \ge N_0), \qquad \lim_{N \to \infty} \lambda_N = \frac{1}{4},$$

so the critical relaxation time for $\frac{1}{2}\Delta$ converges to $8$, resolving the critical prediction of Arezzo and Scardicchio ([arXiv:2611.02025v1](https://arxiv.org/abs/2611.02025v1), November 2026, where the best rigorous lower bound was $c N^{-4}\exp(-16 N^{1/3})$).

## Proof Architecture

[PROOF.md](PROOF.md) establishes the theorem in six self-contained sections:

1. **Componentwise integrated Bochner identity (§1):** Instead of completing a single square on $\nabla u$ (which hits the condensation-cap barrier of [arXiv:2611.02025v1](https://arxiv.org/abs/2611.02025v1), Eq. (55)), we exploit the geometric boundary identity $V_i = \langle \nabla u, P_i \rangle = 0$ on wall $q_i = 0$ to complete $N$ separate squares $|\nabla V_i + X_i V_i|^2$ on the ambient gradient components $V_i$, leaving the wall-normal flux of $X_i$ unpenalized at $q_i = 0$.
2. **Doubly regularized profile and moving-cutoff divergence (§§2–3):** Combining a smooth high-occupation cutoff at scale $R = N^{1/8}$ with a smooth $\{0, e\}$-degeneracy switch controlled by $J_0(q)/N$ prevents both large-condensate blow-up and $J \to 0$ denominator singularities, yielding $\min_i B_i(q) \ge \frac{e - 1}{e^2} - C N^{-5/8}$ uniformly at every regular energy $7/4 \le e < 2$ ($N/e \notin \mathbb{Z}$).
3. **Smooth corner exhaustion and full critical $H^1(M_N)$ domain (§§4–5):** Exhausting $U_e$ by smooth log-exponential sublevel sets $F_\tau(q) = \sum_{j=1}^N e^{-q_j/\tau} \le 1$ dominates the positive diagonal outward flux by the principal curvature term $S_b/\tau$ across arbitrarily many simultaneously active walls, and ambient spherical dilation $S_2 \to S_e$ plus capacity-zero cutoff around the finite singular set $\{0,2\}^N \cap S_2$ (for even $N$) transfers $\lambda_N(2) \ge 1/4 - C N^{-5/8}$ to all of $H^1(M_N)$.
4. **Matching variational upper bound (§6):** Local central-limit Fourier inversion of the two-constraint exponential tilt $p_m(S, T)$ gives uniform one-site exponential domination $f_N(z) \to e^{-z}$, $f_N(z) \le C e^{-z}$, so $F(q) = e^{a q_1}$ ($a \uparrow 1/2$) yields $\limsup_{N \to \infty} \lambda_N \le \inf_{0 < a < 1/2} (1 - a)^2 = 1/4$.

## Offline Verification

Exact symbolic checks (`SymPy`), 11 formal algebraic/analytic deduction theorems in [PC90159.lean](PC90159.lean) and [Tail.lean](Tail.lean) (Lean 4.35.0 with Mathlib `v4.35.0`, standard axioms `[propext, Classical.choice, Quot.sound]` only), and multi-scale numerical geodesic/curvature/asymptotic consistency checks:

```sh
python3 -B verify_pc90159.py
python3 -B numerical_consistency_check.py
shasum -a 256 -c SHA256SUMS.txt
```

If Mathlib `.olean` artifacts are not pre-populated in `MATHLIB_CACHE`, run `lake exe cache get && lake build` before `python3 -B verify_pc90159.py`.
