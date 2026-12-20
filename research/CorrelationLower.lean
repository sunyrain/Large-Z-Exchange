import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Selected finite calculations from Correlation-Lower.tex.
The spectral estimates and the exterior-algebra representation remain
separate mathematical inputs. -/

noncomputable section
namespace CorrelationLower
open Finset

/-- A point below the cap and its translation across the same threshold.
The variables are the initial depth and the translated linear increment. -/
theorem cap {q h s d D : ℝ} (hq : 0 < q) (hd : 0 < d)
    (hh₁ : d*q ≤ h) (hh₂ : h ≤ D*q)
    (hs₁ : h+d*q ≤ s) (hs₂ : s+q^2/2 ≤ h+D*q) :
    -D*q ≤ -h ∧ -h ≤ -d*q ∧ d*q ≤ -h+s+q^2/2 ∧
      -h+s+q^2/2 ≤ D*q ∧ 0 < -h+s+q^2/2 := by
  have ht := mul_pos hd hq
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · nlinarith
  constructor
  · linarith
  nlinarith

/-- The two diagonal blocks in the spectral excess for a determinant. -/
theorem projection_cost {A : Type*} [Ring A] (P Q : A) (h : P*P = P) :
    Q*(1-P)*Q+(1-Q)*P*(1-Q) = (P-Q)^2 := by
  rw [pow_two]
  linear_combination (norm := noncomm_ring) -h

/-- Direct ordering after the hole change, including the contraction. -/
theorem mixed_order {A : Type*} [Ring A] (a b d e z : A)
    (h : d*e + e*d = z) :
    a*d*e*b = a*z*b-a*e*d*b := by
  rw [← h]
  noncomm_ring

/-- A scalar shift in the Fock operator cancels in the double sector. -/
theorem shift_cancel (f g p q m : ℝ) (hp : p = q) :
    (f+m)*p-(g+m)*q = f*p-g*q := by
  rw [hp]
  ring

/-- Every pair is used once in the coupling and the energy count. -/
theorem count_powers {L q : ℝ} (hL : 0 < L) (hq : 0 < q) :
    (L^3*q^3)*(1/q^2)^2 = L^3/q ∧
    (L^3/q)*(q/L^4) = 1/L ∧
    (1/q^2)*((L^3*q)*q/L^2) = L ∧
    (L^3*q)*(1/q^2)^2/L^3 = 1/q^3 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> field_simp

/-- Cauchy via a finite sum of squares for spectator coefficients. -/
theorem spectator {ι : Type*} (s : Finset ι) (f : ι → ℝ) :
    (∑ i ∈ s, f i)^2 ≤ (s.card : ℝ) * ∑ i ∈ s, (f i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (f i - f j)^2 := by
    exact sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  have e (i j : ι) : (f i-f j)^2 = (f i)^2+(f j)^2-2*f i*f j := by ring
  simp_rw [e, sum_sub_distrib, sum_add_distrib, sum_const, nsmul_eq_mul,
           ← mul_sum, ← sum_mul] at h
  rw [← mul_sum] at h
  linarith

/-- Summing a uniform error over geometric transfers. -/
theorem simultaneous {ι : Type*} (s : Finset ι) (c d : ι → ℝ)
    (a b : ℝ) (hc : ∀ i ∈ s, a ≤ c i) (hd : ∀ i ∈ s, d i ≤ b) :
    (s.card : ℝ)*a ≤ ∑ i ∈ s, c i ∧
    ∑ i ∈ s, d i ≤ (s.card : ℝ)*b := by
  constructor
  · simpa using sum_le_sum hc
  · simpa using sum_le_sum hd

/-- Uniform loss relative to the packet coupling. -/
theorem coupling_loss {L q : ℝ} (hL : 0 < L) (hq : 0 < q) :
    ((1/(L*q^2))*(1/(Real.sqrt L*q)))/(q/L) =
       1/(Real.sqrt L*q^4) := by
  have hs : 0 < Real.sqrt L := by positivity
  field_simp

/-- The sign of the energy gain is preserved by normalization. -/
theorem normalize {b d n t g : ℝ} (hn : 0 ≤ n) (hg : 0 < g)
    (hden : t^2*n ≤ 1) (hnum : -2*t*b+t^2*d ≤ -2*g) :
    (-2*t*b+t^2*d)/(1+t^2*n) ≤ -g := by
  have hp : 0 < 1+t^2*n := by positivity
  rw [div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left hden hg.le]

/-- Small common coefficient for all scales and both signs of d. -/
theorem gain {K L c C ε b d : ℝ} (hL : 0 < L) (hK : 0 < K)
    (hε : 0 < ε) (hsmall : C*ε ≤ c)
    (hb : c*K/L ≤ b) (hd : d ≤ C*K*L) :
    -2*(ε/L^2)*b+(ε/L^2)^2*d ≤ -c*ε*K/L^3 := by
  calc
    _ ≤ -2*(ε/L^2)*(c*K/L)+(ε/L^2)^2*(C*K*L) := by
      exact add_le_add (mul_le_mul_of_nonpos_left hb
        (mul_nonpos_of_nonpos_of_nonneg (by norm_num) (by positivity)))
        (mul_le_mul_of_nonneg_left hd (sq_nonneg _))
    _ = (-2*c+C*ε)*(ε*K/L^3) := by field_simp
    _ ≤ (-c)*(ε*K/L^3) := by
      exact mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    _ = _ := by ring

/-- Nuclear-to-physical energy conversion and constant trial tolerance. -/
theorem restore {K L c : ℝ} (hL : 0 < L) (h : 2 ≤ c*K*L^3) :
    c*K*L^3/2 ≤ L^6*(c*K/L^3)-1 := by
  have e : L^6*(c*K/L^3) = c*K*L^3 := by field_simp
  rw [e]
  linarith
end CorrelationLower
#print axioms CorrelationLower.cap
#print axioms CorrelationLower.projection_cost
#print axioms CorrelationLower.mixed_order
#print axioms CorrelationLower.shift_cancel
#print axioms CorrelationLower.count_powers
#print axioms CorrelationLower.spectator
#print axioms CorrelationLower.simultaneous
#print axioms CorrelationLower.coupling_loss
#print axioms CorrelationLower.normalize
#print axioms CorrelationLower.gain
#print axioms CorrelationLower.restore
