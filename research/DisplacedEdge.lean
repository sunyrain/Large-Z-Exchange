import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities for Displaced-Edge.tex. This verifies selected
algebraic comparisons, without formalizing any analytic limit. -/
namespace DisplacedEdge

theorem theta_identity (a b : ℝ) :
    a^2*(1-b^2)+b^2=a^2+(1-a^2)*b^2 := by ring

theorem transverse_bound (a b : ℝ) (ha : a ≤ 1) (hn : 0 ≤ a) :
    a^2 ≤ a^2+(1-a^2)*b^2 := by
  have hh : 0 ≤ 1-a^2 := by nlinarith
  exact le_add_of_nonneg_right (mul_nonneg hh (sq_nonneg b))

theorem angular_primitive (a s v t l : ℝ) (h : a*v=s) (hv : v ≠ 0) (hs : s ≠ 0) :
    t/v-l-a*t/s = -l := by
  field_simp
  rw [←h]
  ring

theorem root_derivative (a b l x : ℝ) (h : (2*l+2*a+2-b)*x=1) :
    2*l*x+2*a*x+2*x-b*x-1=0 := by linarith

theorem cusp_shift (r t a u : ℝ) (ht : t ≠ 0) :
    -2*r*a-2*a/t*(u-r*t-1)=2*a/t*(1-u) := by
  field_simp
  ring

theorem scaled_cross_section (r h t : ℝ) (hr : r ≠ 0) (ht : t ≠ 0) :
    2*(3/4)*(2*h/t)*(h^3/r) = 3*h^4/(r*t) := by
  field_simp
  ring

theorem axial_identity (a b c : ℝ) (hc : c^2=a^2+(1-a^2)*b^2) :
    (c-a)*(c+a)=(1-a^2)*b^2 := by linarith

theorem rationalization (x y d u : ℝ)
    (h : d^2=x^2+u*y^2) (hu : u ≠ 0) (hd : d+x ≠ 0) :
    (d-x)/u=y^2/(d+x) := by
  field_simp
  linarith

theorem inverse_layer (x y d u : ℝ) (h : (x+u*d)^2=x^2+u*y^2)
    (hu : u ≠ 0) :
    y^2=2*x*d+u*d^2 := by
  apply mul_left_cancel₀ hu
  linarith

theorem layer_monotone (x t d u : ℝ)
    (hx : 0 ≤ x) (hu : 0 < u) (hd : 0 ≤ d) (h : d < t) :
    2*x*d+u*d^2 < 2*x*t+u*t^2 := by
  have h₁ := mul_le_mul_of_nonneg_left h.le hx
  have h₂ : d^2 < t^2 := by nlinarith
  have h₃ := mul_lt_mul_of_pos_left h₂ hu
  linarith

theorem peak_disk (r : ℝ) (h : r^2=2) :
    2*(r^2/2-r^4/8)=1 := by
  rw [show r^4=(r^2)^2 by ring,h]
  norm_num

theorem axial_integral (r x t : ℝ) (h : r^2=2*x*t) (hx : x ≠ 0) :
    2*(r*t-r^3/(6*x))=4*r*t/3 := by
  rw [show r^3=r^2*r by ring,h]
  field_simp
  ring

theorem far_constant (p s : ℝ) (hp : p ≠ 0) :
    (4*s/p)*(3*p/128)=3*s/32 := by field_simp; ring

theorem scaled_tail (q x y : ℝ) (h : q=x*y) : x^5*q^3*y^5=q^8 := by
  rw [h]
  ring

theorem outer_integral (d u : ℝ) (hd : d ≠ 0) :
    u*(u/d)^3/3-d*(u/d)^4/4=u^4/(12*d^3) := by
  field_simp
  ring

theorem positive_slope (r q c : ℝ)
    (hr : 0 < r) (hq : 0 ≤ q) (h : q < 4*r) (hc : c ≤ 1) :
    0 < 2-q*c/(2*r) := by
  apply sub_pos.mpr
  apply (div_lt_iff₀ (by linarith : 0 < 2*r)).mpr
  nlinarith

theorem critical_constant (s : ℝ) (hs : s^2=2) :
    (16/(3*s/32))^2*(3/8)^5=6^2*3 := by
  have hn : s ≠ 0 := by intro h; rw [h] at hs; norm_num at hs
  field_simp
  linarith

theorem measured_radius (r : ℝ) : 4*r < 3/17 ↔ r < 3/68 := by
  constructor <;> intro h <;> linarith

theorem profile_zero_ratio (u s p q : ℝ) (hq : q ≠ 0) (hu : u ≠ 0) (hs : s ≠ 0)
    (hp : p ≠ 0) :
    (3*s*u^4/(32*p))/(s*u^3/(q*p))=3*q*u/32 := by
  field_simp

theorem first_moment : (1/2 : ℝ)*(3/2)/8=3/32 := by norm_num

theorem second_moment : ((1/2 : ℝ)*(-1/2)/2)*(3/2)*(5/2)/8^2 =
    -15/2048 := by norm_num

theorem first_displacement (b v : ℝ) :
    3*b/2+3*(16*v)/32=3*(b+v)/2 := by ring

theorem next_displacement (b v : ℝ) :
    3*(b^2-b)/2 + (3*b/2)*(3*(16*v)/32) +
      3*(16*v)/32*(b/2-1) - 15*(16*v)^2/2048 =
      3/2*((b+v)^2-(b+v)-9*v^2/4) := by ring

theorem displacement_sign (t v : ℝ) (ht : 0 < t) (h : t < v) :
    0 < 3*t/2 ∧ 3/2*(t^2-t-9*v^2/4) < 0 := by
  constructor
  · linarith
  · nlinarith [sq_nonneg v]

theorem exponential_lower_bound (x : ℝ) (hx : x=41/12) :
    272/9 < 1+x+x^2/2+x^3/6+x^4/24+x^5/120+x^6/720+x^7/5040+
             x^8/40320+x^9/362880 := by
  rw [hx]
  norm_num

theorem index_bracket (x d a c : ℝ) (ha : 0 < a) (hc : 0 < c) (hd : d ≠ 0) :
    x-a*(-d/a+c*|d|) < x+d ∧ x+d < x-a*(-d/a-c*|d|) := by
  have ht := mul_pos (mul_pos ha hc) (abs_pos.mpr hd)
  have hv : a*(-d/a) = -d := by field_simp
  constructor <;> linarith

end DisplacedEdge
#print axioms DisplacedEdge.theta_identity
#print axioms DisplacedEdge.transverse_bound
#print axioms DisplacedEdge.angular_primitive
#print axioms DisplacedEdge.root_derivative
#print axioms DisplacedEdge.cusp_shift
#print axioms DisplacedEdge.scaled_cross_section
#print axioms DisplacedEdge.axial_identity
#print axioms DisplacedEdge.rationalization
#print axioms DisplacedEdge.inverse_layer
#print axioms DisplacedEdge.layer_monotone
#print axioms DisplacedEdge.peak_disk
#print axioms DisplacedEdge.axial_integral
#print axioms DisplacedEdge.far_constant
#print axioms DisplacedEdge.scaled_tail
#print axioms DisplacedEdge.outer_integral
#print axioms DisplacedEdge.positive_slope
#print axioms DisplacedEdge.critical_constant
#print axioms DisplacedEdge.measured_radius
#print axioms DisplacedEdge.profile_zero_ratio
#print axioms DisplacedEdge.first_moment
#print axioms DisplacedEdge.second_moment
#print axioms DisplacedEdge.first_displacement
#print axioms DisplacedEdge.next_displacement
#print axioms DisplacedEdge.displacement_sign
#print axioms DisplacedEdge.exponential_lower_bound
#print axioms DisplacedEdge.index_bracket
