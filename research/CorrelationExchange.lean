import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebraic parts of Correlation-Exchange.tex. Energy, spectral, localization
and continuum estimates are analytic inputs, not formalized here. -/

noncomputable section
namespace CorrelationExchange

/-- Defect of a projection used as reference for a general matrix. -/
theorem defect {A : Type*} [Ring A] (Q G : A) :
    Q*(1-G)*Q+(1-Q)*G*(1-Q) = (G-Q)^2+G*(1-G) := by
  noncomm_ring

/-- Identity behind the single localized row estimate. -/
theorem cutoff {A : Type*} [Ring A] (Q G c : A) :
    (1-Q)*c*G*c*(1-Q)+Q*c*(1-G)*c*Q =
      (c*G-Q*c)*(G*c-c*Q)+c*G*(1-G)*c := by
  noncomm_ring

/-- The filled second copy carries exactly the complementary hole matrix. -/
theorem complement {A : Type*} [Ring A] (Q G c d : A) (h : c*c+d*d = 1) :
    1-(c*G*c+d*Q*d) = c*(1-G)*c+d*(1-Q)*d := by
  calc
    _ = c*c+d*d-(c*G*c+d*Q*d) := by rw [h]
    _ = _ := by noncomm_ring

/-- Lower left and upper right entries of F² − 2 FQF for the
blocks a, b, b* and c. These terms matter for noncommuting G and Q. -/
theorem off_diagonal {A : Type*} [Ring A] (a b u c : A) :
    (b*a+c*b-2*(b*a), a*u+u*c-2*(a*u)) = (c*b-b*a, u*c-a*u) := by
  apply Prod.ext <;> simp only <;> noncomm_ring

/-- Combining the block identity with the commutator and the last square. -/
theorem variance_identity {D V₀ V ω t u a c x r p : ℝ}
    (hD : D = V₀-V) (hblock : V₀-ω-2*t = a+c-x)
    (hvar : V = 2*(ω+t+u)-(ω+r^2)+p) :
    D = a+c-x+r^2-2*u-p := by
  linarith

/-- Large count cap, with s the square root of the free variance. -/
theorem large_cap {D b r s : ℝ} (hb : 0 ≤ b) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (h₁ : D ≤ s^2) (h₂ : D ≤ b+r^2+2*r*s) :
    max D 0 ≤ b+3*r*s := by
  apply max_le _ (by positivity)
  rcases le_total r s with h | h
  · nlinarith [mul_le_mul_of_nonneg_left h hr]
  nlinarith [mul_le_mul_of_nonneg_right h hs, mul_nonneg hr hs]

/-- At small counts the charge square cancels the unweighted c² term.
Here s = √m, p is the centered diagonal norm and v = √V. -/
theorem small_cap {D a b c m r s p v : ℝ}
    (hb : 0 ≤ b) (hm : 0 ≤ m) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (ha : a ≤ m*b) (hc : c-2*m*b ≤ p^2)
    (hv : v ≤ s) (hp : p ≤ 2*s+2*r) (hx : r^2 ≤ m*b)
    (hD : D ≤ a+c+2*r*v-p^2+2*r*p) :
    max D 0 ≤ 7*m*b+6*r*s := by
  apply max_le _ (by positivity)
  linarith [mul_le_mul_of_nonneg_left hv hr, mul_le_mul_of_nonneg_left hp hr]

/-- On two spectral bands use the trace at the smaller width and the
energy bound at the larger width. -/
theorem bands {x y A B d e : ℝ}
    (ha : 0 ≤ A) (hb : 0 ≤ B)
    (hd : 0 < d) (he : 0 < e)
    (hx' : x ≤ A*d) (hy' : y ≤ A*e) :
    min (x*(B/e)) (y*(B/d)) ≤ A*B := by
  rcases le_total d e with h | h
  · refine le_trans (min_le_left _ _) ?_
    rw [← mul_div_assoc, div_le_iff₀ he]
    have h₁ := hx'.trans (mul_le_mul_of_nonneg_left h ha)
    nlinarith [mul_le_mul_of_nonneg_right h₁ hb]
  refine le_trans (min_le_right _ _) ?_
  rw [← mul_div_assoc, div_le_iff₀ hd]
  have h₁ := hy'.trans (mul_le_mul_of_nonneg_left h ha)
  nlinarith [mul_le_mul_of_nonneg_right h₁ hb]

/-- The unbounded positive pair at the balancing scale D*. -/
theorem high_tail {h l t : ℝ} (e : ℝ) (hh : 0 < h) (hl : 0 < l) :
    (1/h^3)*t^3*e/((l/h)^2/t^2) = t^5/l^4 * (l/h) * (l*e) := by
  field_simp

/-- Polarization with both signs needs only a lower bound on the last
diagonal deficit. -/
theorem polar {a d m u v P N : ℝ} (hp : 0 ≤ P) (hn : 0 ≤ N)
    (hU : -v ≤ u) (hP : d+2*a*m+a^2*u ≤ P) (hN : d-2*a*m+a^2*u ≤ N) :
    2*a*|m| ≤ P+N+|d|+a^2*v := by
  have hv := mul_le_mul_of_nonneg_left hU (sq_nonneg a)
  have hd := neg_le_abs d
  rcases le_total m 0 with hm | hm
  · rw [abs_of_nonpos hm]
    linarith
  rw [abs_of_nonneg hm]
  linarith

/-- Fourier coefficients in the two-derivative decomposition. -/
theorem multiplier {q : ℝ} (a : ℝ) (hq : 0 < q) :
    (q/(q^2+a^2*q^4))^2 + (a*q^2/(q^2+a^2*q^4))^2 = 1/(q^2+a^2*q^4) := by
  have hden : 0 < q^2+a^2*q^4 := by positivity
  field_simp

/-- No differentiability of the constrained minimum in coupling is needed. -/
theorem monotone {u v T U W X : ℝ} (hu : 0 ≤ u) (huv : u < v)
    (h₁ : T+u*W ≤ U+u*X) (h₂ : U+v*X ≤ T+v*W) :
    X ≤ W ∧ T ≤ U ∧ u*(W-X) ≤ U-T ∧ U-T ≤ v*(W-X) := by
  have h : X ≤ W := by
    by_contra! hbad
    nlinarith [mul_pos (sub_pos.mpr huv) (sub_pos.mpr hbad)]
  refine ⟨h, ?_, ?_, ?_⟩
  · nlinarith [mul_nonneg hu (sub_nonneg.mpr h)]
  · linarith
  linarith

end CorrelationExchange
#print axioms CorrelationExchange.defect
#print axioms CorrelationExchange.cutoff
#print axioms CorrelationExchange.complement
#print axioms CorrelationExchange.off_diagonal
#print axioms CorrelationExchange.variance_identity
#print axioms CorrelationExchange.large_cap
#print axioms CorrelationExchange.small_cap
#print axioms CorrelationExchange.bands
#print axioms CorrelationExchange.high_tail
#print axioms CorrelationExchange.polar
#print axioms CorrelationExchange.multiplier
#print axioms CorrelationExchange.monotone
