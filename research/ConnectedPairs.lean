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

/-! Finite identities in Connected-Pairs.tex. The local limit, spectral
estimates and commutator domains remain external to these implications. -/

noncomputable section
namespace ConnectedPairs
open Finset

/-- Two factors in a commutator. -/
theorem split {A : Type*} [Ring A] (W X Y : A) :
    W*(X*Y)-(X*Y)*W = (W*X-X*W)*Y+X*(W*Y-Y*W) := by
  noncomm_ring

/-- Moving the second interaction commutator to the left leaves a pair. -/
theorem pair {A : Type*} [Ring A] (W X Y P : A)
    (h : X*(W*Y-Y*W)+(W*Y-Y*W)*X = -P) :
    W*(X*Y)-(X*Y)*W = (W*X-X*W)*Y-(W*Y-Y*W)*X-P := by
  linear_combination (norm := noncomm_ring) h

/-- Crossing two occupied creators. -/
theorem twice {A : Type*} [Ring A] (a b R : A) :
    a*b*R = R*a*b-(a*R+R*a)*b+(b*R+R*b)*a+
      (a*(b*R+R*b)-(b*R+R*b)*a) := by noncomm_ring

/-- The direct multiplier commutator and the exchange term. -/
theorem bracket {A : Type*} [Ring A] (a c M k s : A)
    (h : a*c+c*a = s) (hk : M*c-c*M = k) :
    c*(-M*a)+(-M*a)*c = -M*s+k*a := by
  rw [← h, ← hk]
  noncomm_ring

/-- Free energy of the product of two spectral letters. -/
theorem damping {A : Type*} [Ring A] (D x y u v : A)
    (hx : D*x-x*D = -u) (hy : D*y-y*D = -v) :
    D*(x*y)-(x*y)*D = -(u*y+x*v) := by
  rw [split, hx, hy]
  noncomm_ring

/-- The difference of two determinant products. -/
theorem product_error {a b c d r : ℝ}
    (ha : |a| ≤ 1) (hd : |d| ≤ 1) (hc : |a-c| ≤ r) (hb : |b-d| ≤ r) :
    |a*b-c*d| ≤ 2*r := by
  have e : a*b-c*d = a*(b-d)+(a-c)*d := by ring
  rw [e]
  refine le_trans (abs_add_le _ _) ?_
  rw [abs_mul, abs_mul]
  nlinarith [mul_le_mul ha hb (abs_nonneg _) (by norm_num : (0:ℝ) ≤ 1),
    mul_le_mul hc hd (abs_nonneg _) ((abs_nonneg _).trans hc)]

/-- The connected signal controls the best local quasi-free distance. -/
theorem distance {x y z d : ℝ}
    (hx : |x| ≤ d) (hy : |y| ≤ 2*d) (hz : |z| ≤ 2*d) :
    |x-y+z| ≤ 5*d := by
  have ht := abs_sub x y
  have hs := abs_add_le (x-y) z
  linarith

/-- Removing the disconnected terms before the first-order limit. -/
theorem expansion (a b c d x y z u t : ℝ) :
    (a+t*x)*(b+t*y)-(c+t*z)*(d+t*u)-(a*b-c*d) =
    t*(a*y+b*x-c*u-d*z)+t^2*(x*y-z*u) := by ring

/-- A scalar version of the signed semigroup transfer. -/
theorem denominator {i j p q : ℝ} (hi : i < 0) (hj : j < 0)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (x : ℝ) :
    (p+q-i-j)*(-x/(p+q-i-j)) = -x := by
  have h : 0 < p+q-i-j := by linarith
  field_simp

/-- Three annihilators leave a geometric gain in the largest energy. -/
theorem dyadic {s : ℝ} (hs : 0 < s) (w : ℝ) :
    w/s^2*s^3 = w*s ∧ w/s^2*s^2 = w := by
  constructor <;> field_simp
end ConnectedPairs
#print axioms ConnectedPairs.split
#print axioms ConnectedPairs.pair
#print axioms ConnectedPairs.twice
#print axioms ConnectedPairs.bracket
#print axioms ConnectedPairs.damping
#print axioms ConnectedPairs.product_error
#print axioms ConnectedPairs.distance
#print axioms ConnectedPairs.expansion
#print axioms ConnectedPairs.denominator
#print axioms ConnectedPairs.dyadic
