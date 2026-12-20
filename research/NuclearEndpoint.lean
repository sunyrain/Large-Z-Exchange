import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Bounds
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite calculations in Nuclear-Endpoint.tex. The operator-algebra
representations and uniform analytic estimates remain external. -/

noncomputable section
namespace NuclearEndpoint
open Finset

/-- The paired Wick letter in the sandwiched product norm. -/
theorem dual_pair (p : ℝ) : p*(1-p)^2+(1-p)*p^2 = p*(1-p) := by ring

/-- Omission of a repeated band in the sum, using its square-root
weight in both Cauchy factors. Here w is the square root of t_min. -/
theorem omitted {ι : Type*} (s : Finset ι) (r w m : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hm : ∀ i ∈ s, 0 ≤ m i)
    (hr : ∀ i ∈ s, r i ^ 2 = (w i)^2*m i) :
    (∑ i ∈ s, r i)^2 ≤ (∑ i ∈ s, w i)*(∑ i ∈ s, w i*m i) := by
  apply sum_sq_le_sum_mul_sum_of_sq_eq_mul s hw
  · exact fun i hi => mul_nonneg (hw i hi) (hm i hi)
  intro i hi
  rw [hr i hi]
  ring

/-- A finite version of the band count. Increasing the length of the
weakly ordered list increases the geometric bound by a factor of four. -/
def band (k N : ℕ) : ℝ :=
  ∑ n ∈ range N, ((n+k).choose k : ℝ)*(3/4 : ℝ)^n

theorem band_rec (k N : ℕ) :
    band (k+1) (N+1) = band k (N+1) + (3/4)*band (k+1) N := by
  unfold band
  rw [sum_range_succ', sum_range_succ', mul_sum, add_right_comm, ← sum_add_distrib]
  congr 1
  · refine sum_congr rfl fun n _ => ?_
    rw [show n+1+(k+1)=n+1+k+1 by omega, Nat.choose_succ_succ]
    rw [show n+1+k=n+(k+1) by omega]
    push_cast
    rw [pow_succ]
    ring
  simp

/-- This bound is independent of the number of dyadic bands. -/
theorem band_bound (k N : ℕ) : band k N ≤ 4^(k+1) := by
  induction k generalizing N with
  | zero =>
    induction N with
    | zero => simp [band]
    | succ n ihn =>
      have e : band 0 (n+1) = (3/4)*band 0 n+1 := by
        unfold band
        rw [sum_range_succ', mul_sum]
        simp only [Nat.choose_zero_right, Nat.cast_one, one_mul, pow_zero, pow_succ]
        simp_rw [mul_comm _ (3/4 : ℝ)]
      rw [e]
      norm_num at ihn ⊢
      linarith
  | succ k ihk =>
    induction N with
    | zero =>
      simp only [band, range_zero, sum_empty]
      positivity
    | succ n ihn =>
      rw [band_rec]
      have h := ihk (n+1)
      rw [pow_succ (4:ℝ) (k+1)] at ihn ⊢
      linarith

/-- Cancellation of the factorial from exterior multiplication. -/
theorem factorial_bound (p q : ℕ) :
    (p+q+1).factorial ≤
      (p+q+1)*(2^(p+q)*p.factorial*q.factorial) := by
  rw [Nat.factorial_succ, ← Nat.add_choose_mul_factorial_mul_factorial p q]
  exact Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _
    (Nat.mul_le_mul_right _ (Nat.choose_le_two_pow _ _)))

/-- Mean energy and a hard cutoff together control every higher moment. -/
theorem energy_moment {x d : ℝ} (hx : 0 ≤ x) (hd : x ≤ d) (k : ℕ) :
    x^(k+1) ≤ x*d^k := by
  rw [pow_succ', mul_comm x (d^k), mul_comm x (x^k)]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hx hd k) hx

/-- Zero-energy ladder in the two variables u and √r u'. Put v=1/√r. -/
theorem ladder (j v x y : ℝ) :
    (2-j^2*v^2)*((1-j^2*v^2)*x+j*v*y)^2+
      (j*v*(-2+j^2*v^2)*x+(1-j^2*v^2)*y)^2 =
    (2-(j-1)^2*v^2)*x^2+y^2-(2*j-1)*v^2*x^2 := by ring

/-- For the radial endpoint estimate the accumulated boundary cost
grows like ℓ²√S. -/
theorem boundary (N : ℕ) (s : ℝ) :
    ∑ j ∈ range N, ((j:ℝ)+1)*s = N*((N:ℝ)+1)*s/2 := by
  induction N with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih]
    push_cast
    ring

/-- A compressed projection after mixing with independent warm modes. -/
theorem auxiliary {l b c : ℝ} (hl : l^2 = 1-b) :
    1-(l^2*c+b/2) = l^2*(1-c)+b/2 := by
  rw [hl]
  ring

/-- A singular value σ=x³ pays σ^(4/3) after the inverse fourth power. -/
theorem singular_value {x u : ℝ} (hp : 0 < x) (hu : u^2 ≤ 1/x^2) :
    (x^3*u)^2 ≤ (x^2)^2 := by
  rw [mul_pow]
  have h := (le_div_iff₀ (by positivity : 0 < x^2)).mp hu
  have hh := mul_le_mul_of_nonneg_left h (show 0 ≤ x^4 by positivity)
  nlinarith

/-- The positive energy tail is dyadically summable in Schatten class
4/3, with exponents 2 and 4 on the two factors. -/
theorem far_power {x : ℝ} (hx : 0 < x) :
    (x^4)^(-1:ℤ)*x^3 = 1/x := by
  rw [zpow_neg, zpow_one]
  field_simp

/-- With y=√R and L=Z^(1/3), the bound on β is equivalent to
R³ ≤ Z^(2/3). -/
theorem scale {y L : ℝ} (hy : 0 < y) (hL : 0 < L) :
    y^3/L ≤ 1 ↔ (y^2)^3 ≤ L^2 := by
  rw [div_le_iff₀ hL, one_mul, show (y^2)^3 = (y^3)^2 by ring]
  have hp : 0 < y^3 := by positivity
  constructor
  · intro h
    simpa only [pow_two] using mul_self_le_mul_self hp.le h
  intro h
  by_contra! h'
  nlinarith [mul_self_lt_mul_self hL.le h']

end NuclearEndpoint
#print axioms NuclearEndpoint.dual_pair
#print axioms NuclearEndpoint.omitted
#print axioms NuclearEndpoint.band_rec
#print axioms NuclearEndpoint.band_bound
#print axioms NuclearEndpoint.factorial_bound
#print axioms NuclearEndpoint.energy_moment
#print axioms NuclearEndpoint.ladder
#print axioms NuclearEndpoint.boundary
#print axioms NuclearEndpoint.auxiliary
#print axioms NuclearEndpoint.singular_value
#print axioms NuclearEndpoint.far_power
#print axioms NuclearEndpoint.scale
