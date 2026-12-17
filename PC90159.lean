import Mathlib.Tactic
import Mathlib.Analysis.SpecificLimits.Basic

/-!
PC-90159, algebraic and limiting steps of the proof.
This file and Tail.lean check deductions, not the underlying
Riemannian and Sobolev theory or the Fourier estimates.
-/
namespace PC90159
open Filter Topology
set_option maxHeartbeats 800000

/-- Baseline for the two moment constraints, Section 2. -/
theorem profile_sum {n : ℕ} (q : Fin n → ℝ) (e : ℝ)
    (hm : ∑ i, q i = (n : ℝ)) (hs : ∑ i, (q i)^2 = n * e) :
    ∑ i, (2 * q i - e - q i * (q i - e)) = n * (2 - e) := by
  simp_rw [show ∀ z : ℝ, 2*z-e-z*(z-e) = (2+e)*z-e-z^2 from fun z => by ring]
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hm, hs]
  simp
  ring

theorem power_loss (k : ℝ) (hk : 0 ≤ k) (hk' : k ≤ 1) (n : ℕ) :
    1 - k^n ≤ n * (1 - k) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have hl : k^n ≤ 1 := pow_le_one₀ hk hk'
    nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hk')]

/-- The differential equation for k implies the sign needed at large z. -/
theorem cutoff_tail (z e k kp : ℝ) (hz : 80 ≤ z) (he : 7/4 ≤ e)
    (he' : e ≤ 2) (hk : 0 ≤ k) (hk' : k ≤ 1)
    (hd : -(z * kp) = k * (1 - k^16)) :
    z^2 / 2 * (1-k) ≤
      (z*(z-e) - (2*z-e))*(1-k) + z*(z-e)*kp := by
  have h : -(z * kp) ≤ 16 * (1-k) := by
    rw [hd]
    have h1 := power_loss k hk hk' 16
    norm_num at h1
    exact le_trans (mul_le_of_le_one_left (sub_nonneg.mpr (pow_le_one₀ hk hk')) hk') (by linarith only [h1])
  have h2 : z^2 / 2 ≤ z*(z-e) - (2*z-e) - 16*(z-e) := by
    nlinarith [mul_nonneg (show 0 ≤ z by linarith) (show 0 ≤ 2 - e by linarith)]
  linarith only [mul_le_mul_of_nonneg_right h2 (sub_nonneg.mpr hk'),
    mul_le_mul_of_nonneg_left h (show 0 ≤ z-e by linarith)]

/-- Equation (9), including the exceptional diagonal component. -/
theorem flux (N e t z h H J δ : ℝ) (hN : 0 < N) (he : 1 < e) (hJ : 0 < J) :
    (-(δ - (1 + (t-1)*(z-1)/(e-1))/N)
       + t*((h-z*H/N)/J-(z-1)/(N*(e-1))))/e =
    1/(N*(e-1))-δ/e+(t*(h-z*H/N)/J-z/(N*(e-1)))/e := by
  have he' : 0 < e-1 := by linarith
  have he0 : 0 < e := by linarith
  field_simp
  ring

/-- Passing from the projected divergence to (10).
B is the diagonal projection error, T the theta term,
and G the inner product in differentiating the denominator. -/
theorem divergence (N s H J D B T G : ℝ) (hN : 0 < N) (hs : 0 < s) (hJ : 0 < J) :
    (D+H-B-T-(N-2)/(N*s)*(J+s*H))/J-G/J^2 =
      -(N-2)/(N*s)+(D+(2*H/N-B-T-G/J))/J := by
  field_simp
  ring

/-- The curvature term, divergence and square combine before estimation. -/
theorem expansion (N e t y J D E p W : ℝ)
    (hN : 0 < N) (he : 1 < e) (hJ : 0 < J) :
    (N-4)/(N*(e-1)) +
      ((N-2)/(N*(e-1))*(t-1)+y+t*(-(N-2)/(N*(e-1))+(D+E)/J))/e -
      (p-2*t*y+t^2*W)/e^2 =
    (e-1)/e^2 - (4-2/e)/(N*(e-1)) + (1-p)/e^2 +
       t*(D+E)/(e*J) + (e+2*t)*y/e^2 - t^2*W/e^2 := by
  have he' : 0 < e-1 := by linarith
  have he0 : 0 < e := by linarith
  field_simp
  ring

/-- The singular errors all carry the factor t, as in (12). -/
theorem loss_bound (t e J R C D E y W p : ℝ)
    (ht : 0 ≤ t) (he : 1 ≤ e) (hJ : 0 < J)
    (hR : 0 ≤ R) (hC : 1 ≤ C) (hE : -C*R ≤ E)
    (hy : -C*R*t/J ≤ y) (hw : W ≤ R/J) (hp : p ≤ 1) :
    t/(e*J)*(D-3*C*R*(1+t)) ≤ (1-p)/e^2 +
       t*(D+E)/(e*J) + (e+2*t)*y/e^2 - t^2*W/e^2 := by
  have he0 : 0 < e := by linarith
  have hC0 : 0 ≤ C := by linarith
  calc
    _ ≤ 0/e^2 + t*(D+ -C*R)/(e*J) + (e+2*t)*(-C*R*t/J)/e^2 - t^2*(R/J)/e^2 := by
      have hl : 0 ≤ C*e + t*(3*C*e-2*C-1) := by
        have hce : 0 ≤ 3*C*e-2*C-1 := by nlinarith
        exact add_nonneg (by positivity) (mul_nonneg ht hce)
      field_simp
      linarith only [mul_nonneg (mul_nonneg ht hR) hl]
    _ ≤ _ := by
      gcongr
      linarith

/-- The two nonnegative terms in the smoothed boundary estimate. -/
theorem boundary (a b n s γ τ e C : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : (1+γ)/e ≤ 1/τ) (hm : (1+γ)*C*τ ≤ γ/(n*s)) :
    0 ≤ a/τ-b/(n*s)+(1+γ)*(b/(n*s)-a/e-C*τ*b) := by
  simp only [div_eq_mul_inv] at hd hm ⊢
  linarith only [mul_nonneg ha (sub_nonneg.mpr hd), mul_nonneg hb (sub_nonneg.mpr hm)]

/-- Exact quotient of the one-coordinate test in the limiting law. -/
theorem upper_quotient (a : ℝ) (ha : 0 < a) (hh : a < 1/2) :
    (a^2/(1-2*a))/(1/(1-2*a)-1/(1-a)^2) = (1-a)^2 := by
  have h1 : 0 < 1-2*a := by linarith
  have h2 : 0 < 1-a := by linarith
  have hpos : 0 < 1/(1-2*a)-1/(1-a)^2 := by
    rw [sub_pos]
    exact one_div_lt_one_div_of_lt h1 (by nlinarith [sq_pos_of_pos ha])
  apply (div_eq_iff hpos.ne').mpr
  rw [mul_sub, ← mul_div_assoc, ← mul_div_assoc, mul_one, div_self (by positivity : (1-a)^2 ≠ 0)]
  apply (div_eq_iff h1.ne').mpr
  rw [sub_mul, div_mul_cancel₀ _ h1.ne']
  ring

/-- Limit squeeze from the lower estimate (with its vanishing error)
and the fixed-a trial family, without a uniform-in-a assumption. -/
theorem critical_limit (gap err : ℕ → ℝ) (herr : Tendsto err atTop (𝓝 0))
    (lower : ∀ᶠ n in atTop, 1/4 - err n ≤ gap n)
    (upper : ∀ a : ℝ, 0 < a → a < 1/2 → ∀ δ : ℝ, 0 < δ →
      ∀ᶠ n in atTop, gap n ≤ (1-a)^2 + δ) :
    Tendsto gap atTop (𝓝 (1/4)) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  let d := min (ε/4) (1/4)
  have hd : 0 < d := by unfold d; positivity
  have hd1 : d ≤ ε/4 := min_le_left _ _
  have hd2 : d ≤ 1/4 := min_le_right _ _
  have hu := upper (1/2-d) (by linarith) (by linarith) d hd
  filter_upwards [lower, hu, herr.eventually (gt_mem_nhds hε)] with n h1 h2 h3
  rw [Real.dist_eq, abs_lt]
  constructor
  · linarith
  · nlinarith

end PC90159

