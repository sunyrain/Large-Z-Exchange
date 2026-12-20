import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Selected finite algebra of Natural-Orbitals.tex. The physical and
operator-theoretic estimates are not formalized by this supplement. -/
namespace NaturalOrbitals

/-- The iteration exponent taking the mean of the enlarged cube back to the inner one. -/
theorem moment_fixed_point :
    (3/5 : ℝ)*(1+3/2) = 3/2 := by norm_num

theorem higher_count (q : ℝ) :
    1+(3/2)*(q+1) = (3/2)*(q+5/3) := by ring

theorem annular_weight (s : ℝ) (hs : s ≠ 0) :
    s^3/(s^2)^2 = s⁻¹ := by
  field_simp

theorem far_field_cancel (x y z : ℝ) : (x-z)-(y-z)=x-y := by ring

def comm {A : Type*} [Ring A] (x y : A) := x*y-y*x

theorem product_rule {A : Type*} [Ring A] (h a b : A) :
    comm h (a*b) = comm h a*b + a*comm h b := by
  unfold comm
  noncomm_ring

theorem connected_hierarchy {A : Type*} [Ring A] (h m a b w v u t : A)
    (hm : comm h m = -(comm w m)-v)
    (ha : comm h a = -u) (hb : comm h b = -t) :
    h*(m-a*b) = (m-a*b)*h-w*m+(m*w-v+u*b+a*t) := by
  have he : comm h (m-a*b) = comm h m-comm h (a*b) := by
    unfold comm
    noncomm_ring
  rw [hm, product_rule, ha, hb] at he
  unfold comm at he
  calc
    h*(m-a*b) = (h*(m-a*b)-(m-a*b)*h)+(m-a*b)*h := by abel
    _ = _ := by rw [he]; noncomm_ring

theorem wedge_count_convention (u v : ℝ) :
    2*((u-v)/2)=u-v := by ring

theorem local_pole_difference (r s : ℝ) (hr : r ≠ 0) (hs : s ≠ 0) :
    1/r-1/s=(s-r)/(r*s) := by
  field_simp

theorem matrix_bad_count (c h b : ℝ) (hb : b*(c*h^4/2)^2 ≤ h^6) (hh : 0 < h) :
    b*c^2*h^2 ≤ 4 := by
  apply le_of_mul_le_mul_right _ (pow_pos hh 6)
  nlinarith

theorem array_index (n j : ℕ) (h : 4*j ≤ n) :
    2*j-1 ≤ n/2 := by omega

theorem two_compressions (j : ℕ) :
    2*(j-1) < 2*j-1 ∨ j = 0 := by omega

theorem row_squaring (j z : ℝ) (hj : j ≠ 0) (hz : z ≠ 0) :
    (1/(z*j^4))^2 = 1/(z^2*j^8) := by
  field_simp

theorem smooth_partition (a b : ℝ) :
    (1-a)+(a-b)+b = 1 := by ring

theorem product_commutator {A : Type*} [Ring A] (h w u : A) :
    h*(w*u) = w*(h*u)+comm h w*u := by
  unfold comm
  noncomm_ring

theorem band_barrier (a s r : ℝ) (hs : 0 < s) (hsa : s ≤ a) (hr : 0 < r)
    (hsmall : 4*r ≤ a*s) :
    20/s^2-(8*a/s-2)/r ≤ 0 := by
  rw [sub_nonpos, le_div_iff₀ hr]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hsa hs.le]

theorem angular_degree (l m : ℕ) (h : l ≤ m) :
    2*m ≤ 2*l+4*((m-l)/2+1) := by omega

theorem shell_cutoff (l m : ℕ) (h : l ≤ m) :
    l+((m-l)/2+1) ≤ m+1 := by omega

theorem deletion_average (z h w : ℝ) (hz : 0 < z) :
    h+w-(z*h+(z-1)*w)/z=w/z := by
  field_simp
  ring

theorem addition_shift (z e : ℝ) (hz : 0 < z) :
    (1-1/z)*(1+1/z)*e-e = -e/z^2 := by
  field_simp
  ring

theorem hole_gap (e c : ℝ) (hc : c ≤ e/4) :
    e/4 ≤ e/2-c := by linarith

theorem spectral_budget (d r : ℕ) (hr : 0 < r) :
    d+2*(r/3) < d+r := by omega

theorem orbital_budget (n m : ℕ) (h : n ≤ m) :
    n^2 ≤ m^2 := by
  exact Nat.pow_le_pow_left h 2

theorem endpoint_constant (x : ℝ) :
    (1/3)*((2/4)*x)^3=x^3/24 := by ring

theorem index_threshold (a : ℝ) :
    -2 - (8/3)*(3*(a-2)/8) = -a := by ring

theorem transition_margin (e t : ℝ) (he : 0 < e) (ht : 0 < t) :
    (1+t)*e > e := by nlinarith

theorem summability_threshold (p : ℝ) :
    1 < (8/3)*p ↔ 3/8 < p := by
  constructor <;> intro h <;> linarith

end NaturalOrbitals
#print axioms NaturalOrbitals.moment_fixed_point
#print axioms NaturalOrbitals.higher_count
#print axioms NaturalOrbitals.annular_weight
#print axioms NaturalOrbitals.far_field_cancel
#print axioms NaturalOrbitals.product_rule
#print axioms NaturalOrbitals.connected_hierarchy
#print axioms NaturalOrbitals.wedge_count_convention
#print axioms NaturalOrbitals.local_pole_difference
#print axioms NaturalOrbitals.matrix_bad_count
#print axioms NaturalOrbitals.array_index
#print axioms NaturalOrbitals.two_compressions
#print axioms NaturalOrbitals.row_squaring
#print axioms NaturalOrbitals.smooth_partition
#print axioms NaturalOrbitals.product_commutator
#print axioms NaturalOrbitals.band_barrier
#print axioms NaturalOrbitals.angular_degree
#print axioms NaturalOrbitals.shell_cutoff
#print axioms NaturalOrbitals.deletion_average
#print axioms NaturalOrbitals.addition_shift
#print axioms NaturalOrbitals.hole_gap
#print axioms NaturalOrbitals.spectral_budget
#print axioms NaturalOrbitals.orbital_budget
#print axioms NaturalOrbitals.endpoint_constant
#print axioms NaturalOrbitals.index_threshold
#print axioms NaturalOrbitals.transition_margin
#print axioms NaturalOrbitals.summability_threshold
