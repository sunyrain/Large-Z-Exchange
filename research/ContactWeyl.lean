import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite checks in Contact-Weyl.tex. The spectral limits and analytic
estimates are not formalized here. -/
namespace ContactWeyl

theorem kinetic_pole (r : ℝ) :
    -(1/r+1/r)/2 = -(1/r) := by ring

theorem flux (r a : ℝ) (hr : r ≠ 0) :
    4*a*r^2*(-1/r^2) = -4*a := by
  field_simp

theorem removal (n : ℕ) : (n+1)*n = n+n*n := by ring

theorem marked_order (n : ℕ) :
    (n+2)^2 = (n+2)+(n+2)*(n+1) := by ring

theorem label_normalization (n : ℕ) :
    (n+2)*(n+1)*n.factorial = (n+2).factorial := by
  rw [Nat.factorial_succ, Nat.factorial_succ, mul_assoc]

theorem spin_sum (a b : ℝ) :
    (a*b)^2+(-(a*b))^2 = 2*(a*b)^2 := by ring

theorem spectral_cut (x y z : ℝ) :
    (x-y)+(y-z) = x-z := by ring

theorem source_split {A : Type*} [Ring A] (p r f g : A) :
    -r*(f+g)+p*g = -p*f-(r-p)*(f+g) := by
  noncomm_ring

theorem cusp_product {A : Type*} [Ring A] (k u l : A) :
    k*u-k*l = k*(u-l) := by
  noncomm_ring

theorem gram_split {A : Type*} [Ring A] (x y a b k h : A) :
    h*((x+y)-(a+b))*k = h*(x-a)*k+h*(y-b)*k := by
  noncomm_ring

theorem gram_difference {A : Type*} [Ring A] (a b c d : A) :
    a*b-c*d = (a-c)*b+c*(b-d) := by
  noncomm_ring

theorem singular_product {A : Type*} [Ring A] (a b x y : A) :
    a*b-(x*b+(a-x)*y) = (a-x)*(b-y) := by
  noncomm_ring

theorem square_root_error (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ |a^2-b^2| := by
  rcases le_total a b with h | h
  · rw [abs_of_nonpos (by nlinarith : a^2-b^2 ≤ 0)]
    nlinarith
  · rw [abs_of_nonneg (by nlinarith : 0 ≤ a^2-b^2)]
    nlinarith

theorem stable_index (j k : ℕ) (hk : 1 ≤ k) (hle : k ≤ j) :
    (j-k+1)+k-1 = j ∧ j+k-1 ≥ j := by omega

theorem cross_order : (8/3 : ℝ) < 4/3+1/2+4/3 := by norm_num

theorem spectral_mass (r : ℝ) (hr : r ≠ 0) :
    r^3/(r^4)^2 = (r^5)⁻¹ := by
  field_simp

theorem lattice_constant (p l a : ℝ) (hp : 0 < p) :
    (4*p/3)*(l/(2*p))^3*a = l^3*a/(6*p^2) := by
  field_simp
  ring

theorem cube_scaling (m h : ℝ) (hm : m ≠ 0) :
    (h/m)^5/m^3 = h^5/m^8 := by
  field_simp

theorem contact_power : (1/2 : ℝ)*(3/4) = 3/8 := by norm_num

theorem eigenvalue_order : (4/3 : ℝ) * 2 = 8/3 := by norm_num

theorem threshold_power (a : ℝ) :
    2+3*(a-2)/8*(8/3)=a := by ring

theorem discarded_coefficient : (1 : ℝ)/(8/3-1)=3/5 := by norm_num

end ContactWeyl
#print axioms ContactWeyl.kinetic_pole
#print axioms ContactWeyl.flux
#print axioms ContactWeyl.removal
#print axioms ContactWeyl.marked_order
#print axioms ContactWeyl.label_normalization
#print axioms ContactWeyl.spin_sum
#print axioms ContactWeyl.spectral_cut
#print axioms ContactWeyl.source_split
#print axioms ContactWeyl.cusp_product
#print axioms ContactWeyl.gram_split
#print axioms ContactWeyl.gram_difference
#print axioms ContactWeyl.singular_product
#print axioms ContactWeyl.square_root_error
#print axioms ContactWeyl.stable_index
#print axioms ContactWeyl.cross_order
#print axioms ContactWeyl.spectral_mass
#print axioms ContactWeyl.lattice_constant
#print axioms ContactWeyl.cube_scaling
#print axioms ContactWeyl.contact_power
#print axioms ContactWeyl.eigenvalue_order
#print axioms ContactWeyl.threshold_power
#print axioms ContactWeyl.discarded_coefficient
