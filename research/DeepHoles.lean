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

/-! Selected finite steps in Deep-Holes.tex. The vector limit, local
regularity of the occupied projection and the distributional argument
require the written proof. -/

noncomputable section
namespace DeepHoles
open Finset

/-- The lower bound for a shifted Hamiltonian on the added sector. -/
theorem coercive {H E c v t : ℝ} (ht : 0 ≤ t) (ht' : t ≤ 1)
    (he : H ≥ (1+t)*E) (hv : v ≤ H+c) :
    H-E-t*v ≥ -t*c-t^2*E := by
  have h := mul_le_mul_of_nonneg_left he (sub_nonneg.mpr ht')
  nlinarith [mul_le_mul_of_nonneg_left hv ht]

/-- Subtracting the potential on the added sector includes the new
particle's contribution. -/
theorem addition {A : Type*} [Ring A] (W V a : A) :
    W*a-a*W-V*a = (W*a-a*W-a*V)-(V*a-a*V) := by noncomm_ring

/-- The exchange contraction removes the new particle term if Pf=f. -/
theorem reference {A : Type*} [Ring A] (J V K h P f : A) (hp : P*f = f) :
    J*(V*f-(K*f-h*(P*f)))-J*(h*f) = J*(V*f-K*f) := by
  rw [hp]
  noncomm_ring

/-- The two parts of the one-body occupation loss. -/
theorem parts {A : Type*} [Ring A] (G : A) :
    1-G = (1-G)^2+G*(1-G) := by noncomm_ring

/-- Finite scalar counterpart of graph-core resolvent approximation. -/
theorem inverse_error {u v x e g : ℝ} (hg : 0 < g) (he : g ≤ x-e)
    (a : ℝ) (h : |(x-e)*u-(x-e)*v| ≤ a) : |u-v| ≤ a/g := by
  have hpos : 0 ≤ x-e := by linarith
  rw [← mul_sub, abs_mul, abs_of_nonneg hpos] at h
  rw [le_div_iff₀ hg, mul_comm]
  exact le_trans (mul_le_mul_of_nonneg_right he (abs_nonneg _)) h

/-- Polynomial divided differences at each pair energy. -/
theorem difference (x y : ℝ) (n : ℕ) :
    (x-y) * (∑ q ∈ range n, x^(n-1-q)*y^q) = x^n-y^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ']
    have h : (∑ q ∈ range n, x^(n+1-1-(q+1))*y^(q+1)) =
        (∑ q ∈ range n, x^(n-1-q)*y^q)*y := by
      rw [sum_mul]
      refine sum_congr rfl fun i _ => ?_
      rw [show n+1-1-(i+1) = n-1-i by omega, pow_succ]
      ring
    rw [h]
    simp only [Nat.add_sub_cancel, Nat.sub_zero, pow_zero, mul_one]
    rw [pow_succ, pow_succ]
    linear_combination y*ih

/-- The Laplacian on a radial power times a harmonic polynomial. -/
theorem fourier_sign {l k : ℝ} (hl : 0 ≤ l) (hk : 0 ≤ k) :
    0 < (-2-2*l-2*k)*((-2-2*l-2*k)+2*l+1) :=
  mul_pos_of_neg_of_neg (by linarith) (by linarith)

/-- All nonzero terms of one homogeneous component agree in sign. -/
theorem same_sign (q j : ℕ) (h : q ≤ j) :
    (-1:ℝ)^q * (-1:ℝ)^(j-q) = (-1:ℝ)^j := by
  rw [← pow_add, Nat.add_sub_of_le h]

/-- The leading symbol after commuting powers on both sides of 1/r. -/
theorem order (n q j l : ℝ) :
    2*(n-1-q)-2-2*l-2*(j-q) = 2*(n-1)-2-2*l-2*j := by ring

/-- Probability lost from a fixed occupied sector. -/
theorem vacuum {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |1-a-b-1|+a+b = 2*(a+b) := by
  rw [abs_of_nonpos (by linarith : 1-a-b-1 ≤ 0)]
  ring

/-- A two-hole event detects the discrepancy even after optimizing
the independent occupations. -/
theorem pair_test {p q x y d : ℝ} (h : p-q = y-x)
    (hd : |p-q|+|x-y| ≤ d) : 2*(p-q) ≤ d := by
  linarith [le_abs_self (p-q), neg_le_abs (x-y)]

/-- Independent counts have a quadratic probability for at least two. -/
theorem independent {ι : Type*} (s : Finset ι) (p : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, p i*p j) = (∑ i ∈ s, p i)^2 := by
  simp_rw [← mul_sum, ← sum_mul, pow_two]

/-- First-order entropy difference between the two block weights. -/
theorem entropy_weight (a b : ℝ) : (a+2*b)-(a+b) = b := by ring
end DeepHoles
#print axioms DeepHoles.coercive
#print axioms DeepHoles.addition
#print axioms DeepHoles.reference
#print axioms DeepHoles.parts
#print axioms DeepHoles.inverse_error
#print axioms DeepHoles.difference
#print axioms DeepHoles.fourier_sign
#print axioms DeepHoles.same_sign
#print axioms DeepHoles.order
#print axioms DeepHoles.vacuum
#print axioms DeepHoles.pair_test
#print axioms DeepHoles.independent
#print axioms DeepHoles.entropy_weight
