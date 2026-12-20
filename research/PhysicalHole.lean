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

/-! Selected identities from Physical-Hole.tex. The continuum estimates,
spectral counting, regularity and asymptotics are outside these checks. -/

noncomputable section
namespace PhysicalHole
open Finset

/-- Cancellation of the centrifugal barrier in the turning test. -/
theorem turning {r : ℝ} (hr : 0 < r) (U dU a : ℝ) :
    2*(U+a/r^2)+r*(dU-2*a/r^3) = 2*U+r*dU := by
  field_simp
  ring

/-- Cross product for the phase of (λ u', k u). -/
theorem phase {l : ℝ} (hl : 0 < l) (u v k d : ℝ) :
    l*v*(d*u+k*v)-k*u*(-k^2*u/l) =
      k/l*((l*v)^2+(k*u)^2)+d*l*u*v := by
  field_simp
  ring

/-- Reversing a block costs a positive term from just its first end. -/
theorem orientation {x y p q : ℝ} (h : y-x = p-q) (hq : 0 ≤ q) :
    y ≤ x+p := by linarith

/-- Normal ordering the same-sign block after particle-hole exchange. -/
theorem particle_hole {A : Type*} [Ring A] (x y s : A) (h : x*y+y*x = s) :
    x*y-s = -(y*x) := by rw [← h]; noncomm_ring

/-- The integrated kinetic product rule places the derivative on the weight. -/
theorem weight_rule (b db u du : ℝ) :
    (db*u+b*du)^2-(db*u)^2 = du*(2*b*db*u+b^2*du) := by ring

/-- Cofactor sign for an ordered kernel with two detections and one probe. -/
theorem cofactor (a b c d e f g h j : ℝ) :
    (a*(d*j-f*h)-b*(c*j-f*g)+e*(c*h-d*g)) - j*(a*d-b*c) =
    -(d*e*g-c*e*h-b*f*g+a*f*h) := by ring

/-- The mean is always subtracted in the original sector. -/
theorem centered {ι : Type*} (s : Finset ι) (x y z : ι → ℝ)
    (g : ℝ) :
    ∑ i ∈ s, z i*(x i-y i*g) =
      (∑ i ∈ s, z i*x i)-(∑ i ∈ s, z i*y i)*g := by
  simp_rw [mul_sub, ← mul_assoc, sum_sub_distrib, sum_mul]

/-- Active-coordinate difference of the full Coulomb field. -/
theorem field_difference (v w z g a b : ℝ) :
    -(v-z-(w-z))*g-(a-v*g)+(b-w*g) = -(a-b) := by ring

/-- Derivatives in the two focal variables. -/
theorem focal {p p' a b : ℝ} (h : a+b = -p) (d : 2*b = p') (c : ℝ) :
    (1+c)*a+(1-c)*b = -p+c*(-p-p') := by
  linear_combination (1+c)*h - c*d

/-- Latitude integral of the dipole, with 0 < r ≤ s. -/
theorem dipole {s r : ℝ} (hs : 0 < s) (hr : 0 < r) :
    ((s^2+r^2)*((s+r)-(s-r))-((s+r)^3-(s-r)^3)/3)/(4*s^2*r^2) =
    r/(3*s^2) := by
  field_simp
  ring

/-- The radial and dipole terms have different signs. -/
theorem response (p ip : ℝ) :
    4*p^2/3-(2*p^2/3-4*(p^2/2-ip)/3) = 4*(p^2-ip)/3 := by ring

/-- Strict lower bound after splitting the radial integral at one. -/
theorem positive {p a b : ℝ} (hp : 0 < p)
    (ha : a ≤ 49*p^2/75) (hb : b ≤ p^2/4) :
    0 < 4*(p^2-(a+b))/3 ∧
    (29:ℝ)/225*p^2 ≤ 4*(p^2-(a+b))/3 := by
  constructor <;> nlinarith [sq_pos_of_pos hp]

/-- The unbounded positive tail and the last bounded scale have
the same annular variance power, with x² = S and z³ = Z. -/
theorem last_scale {x z : ℝ} (hx : 0 < x) (hz : 0 < z) :
    x^3*(x^2/z)*(z/x) = (x^2)^2 ∧
    z^3*(x^2/z)/(z^2/x^2) = (x^2)^2 := by
  constructor <;> field_simp

/-- The pointwise replacement has room for a fixed power of log Z. -/
theorem margin {j : ℝ} (hj : 1 ≤ j) :
    1/(72*(3*j+4)) < 1/(18*(3*j+2)) := by
  have hj' : 0 < j := by linarith
  exact one_div_lt_one_div_of_lt (by positivity) (by linarith)
end PhysicalHole
#print axioms PhysicalHole.turning
#print axioms PhysicalHole.phase
#print axioms PhysicalHole.orientation
#print axioms PhysicalHole.particle_hole
#print axioms PhysicalHole.weight_rule
#print axioms PhysicalHole.cofactor
#print axioms PhysicalHole.centered
#print axioms PhysicalHole.field_difference
#print axioms PhysicalHole.focal
#print axioms PhysicalHole.dipole
#print axioms PhysicalHole.response
#print axioms PhysicalHole.positive
#print axioms PhysicalHole.last_scale
#print axioms PhysicalHole.margin
