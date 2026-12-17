import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# PC-90159: quantitative tail estimate

This file verifies the implication from the last inequality of (12) to (13).
The hypotheses on D are consequences of (6), using just the term t² of the
tail sum when t ≥ 2R. Use a common C for all upper constants. Fix K ≥ 2
with c K ≥ 3 C. Taking R ≥ K suffices once (5), (6) and (12) hold.
The conclusion uses R⁻⁵ = N^(-5/8). The argument needs only an ordered field.
-/

namespace PC90159

variable {𝕜 : Type*} [Field 𝕜] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]

theorem tail_estimate {N R K c C η e t J J₀ D B : 𝕜}
    (hN : N = R^8) (hK : 2 ≤ K) (hR : K ≤ R)
    (hc : 0 < c) (hC : 0 ≤ C) (hη : 0 < η) (hKc : 3*C ≤ c*K)
    (he : 1 ≤ e) (ht : 0 ≤ t) (htsq : t^2 ≤ 2*N)
    (hJ : 0 < J) (hJJ : J₀/2 ≤ J)
    (hD : -(C/N) ≤ D)
    (hDsmall : J₀ ≤ η*N → c*N ≤ D)
    (hDtail : 2*R ≤ t → c*t^2 - C/N ≤ D)
    (hB : (e-1)/e^2 - C/N + t/(e*J) * (D - C*R*(1+t)) ≤ B) :
    (e-1)/e^2 - (C + 2*(K*C*(2+K))/η)/R^5 ≤ B := by
  have hKp : 0 < K := by linarith only [hK]
  have hR1 : 1 ≤ R := by linarith only [hK, hR]
  have hRp : 0 < R := by linarith only [hR1]
  have hN1 : 1 ≤ N := hN.symm ▸ one_le_pow₀ hR1
  have hNp : 0 < N := by linarith only [hN1]
  have hep : 0 < e := by linarith only [he]
  have hCN : C/N ≤ C := by
    apply (div_le_iff₀ hNp).2
    simpa using mul_le_mul_of_nonneg_left hN1 hC
  let A := K*C*(2+K)
  have hA : 0 ≤ A := by unfold A; positivity
  have hcost : 0 ≤ (2*A/η)/R^5 := by positivity
  have hbase : C/N ≤ C/R^5 := by
    apply div_le_div_of_nonneg_left hC (by positivity)
    rw [hN]
    exact pow_le_pow_right₀ hR1 (by decide)
  have hbound : t * (C*R*(1+t) - D) / (e*J) ≤ (2*A/η)/R^5 := by
    have hgood (hd : C*R*(1+t) ≤ D) :
        t * (C*R*(1+t) - D) / (e*J) ≤ (2*A/η)/R^5 := by
      apply le_trans _ hcost
      exact div_nonpos_of_nonpos_of_nonneg
        (mul_nonpos_of_nonneg_of_nonpos ht (sub_nonpos.mpr hd)) (by positivity)
    by_cases hj : J₀ ≤ η*N
    · -- The denominator may be arbitrarily small. The numerator is nonpositive.
      apply hgood
      have ht4 : t ≤ 2*R^4 := by
        apply le_of_sq_le_sq _ (by positivity)
        rw [hN] at htsq
        nlinarith only [htsq, show 0 ≤ R^8 by positivity]
      calc
        C*R*(1+t) ≤ C*R*(3*R^4) :=
          mul_le_mul_of_nonneg_left
            (by linarith only [ht4, show 1 ≤ R^4 from one_le_pow₀ hR1]) (by positivity)
        _ = 3*C*R^5 := by ring
        _ ≤ c*K*R^5 := mul_le_mul_of_nonneg_right hKc (by positivity)
        _ ≤ c*R*R^5 := mul_le_mul_of_nonneg_right
          (mul_le_mul_of_nonneg_left hR hc.le) (by positivity)
        _ = c*R^6 := by ring
        _ ≤ c*N := by
          rw [hN]
          exact mul_le_mul_of_nonneg_left (pow_le_pow_right₀ hR1 (by decide)) hc.le
        _ ≤ D := hDsmall hj
    by_cases hlarge : K*R ≤ t
    · -- A large occupation supplies a quadratic term in D.
      apply hgood
      have ht2 := (mul_le_mul_of_nonneg_right hK hRp.le).trans hlarge
      have ht1 : 1 ≤ t := by linarith only [ht2, hR1]
      have hcrt : C ≤ C*R*t := by
        simpa [mul_assoc] using mul_le_mul_of_nonneg_left (one_le_mul_of_one_le_of_one_le hR1 ht1) hC
      have hcr : C*R ≤ C*R*t := by
        simpa using mul_le_mul_of_nonneg_left ht1 (show 0 ≤ C*R by positivity)
      have hquad : 3*C*R*t ≤ c*t^2 := by
        calc
          3*C*R*t ≤ c*K*R*t := mul_le_mul_of_nonneg_right
            (mul_le_mul_of_nonneg_right hKc hRp.le) ht
          _ = c*(K*R)*t := by ring
          _ ≤ c*t*t := mul_le_mul_of_nonneg_right
            (mul_le_mul_of_nonneg_left hlarge hc.le) ht
          _ = c*t^2 := by ring
      linarith only [hquad, hCN, hcrt, hcr, hDtail ht2]
    -- The remaining cost is bounded by A R³ / (η N / 2).
    have htK : t ≤ K*R := le_of_not_ge hlarge
    have hden : η*N/2 ≤ e*J := by
      have h1 := mul_le_mul_of_nonneg_right he hJ.le
      linarith only [le_of_not_ge hj, hJJ, h1]
    have hnum : t * (C*R*(1+t) - D) ≤ A*R^3 := by
      have hfactor : C*R*(1+t) - D ≤ C*((2+K)*R^2) := by
        have hlin : R*(1+t) + 1 ≤ (2+K)*R^2 := by
          have hR2 : R ≤ R^2 := by
            simpa [pow_two] using mul_le_mul_of_nonneg_left hR1 hRp.le
          linarith only [mul_le_mul_of_nonneg_left htK hRp.le, hR1, hR2]
        linarith only [mul_le_mul_of_nonneg_left hlin hC, hD, hCN]
      calc
        _ ≤ t * (C*((2+K)*R^2)) := mul_le_mul_of_nonneg_left hfactor ht
        _ ≤ K*R * (C*((2+K)*R^2)) := mul_le_mul_of_nonneg_right htK (by positivity)
        _ = A*R^3 := by unfold A; ring
    calc
      _ ≤ A*R^3 / (e*J) := div_le_div_of_nonneg_right hnum (by positivity)
      _ ≤ A*R^3 / (η*N/2) :=
        div_le_div_of_nonneg_left (by positivity) (by positivity) hden
      _ = (2*A/η)/R^5 := by rw [hN]; field_simp
  have hcombine : (C + 2*A/η)/R^5 = C/R^5 + (2*A/η)/R^5 := add_div _ _ _
  change (e-1)/e^2 - (C + 2*A/η)/R^5 ≤ B
  rw [div_mul_eq_mul_div] at hB
  rw [← neg_sub D, mul_neg, neg_div] at hbound
  linarith only [hbound, hbase, hB, hcombine]

end PC90159
