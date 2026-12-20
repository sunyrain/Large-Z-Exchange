import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Elementary consequences used in Finite-Exchange.tex.
   This is not a formalization of the asymptotic estimates or of quadrature. -/
namespace FiniteExchange

theorem radial_normalization (k r x : ℝ) :
    (r^2*k)*(k*x)=r^2*k^2*x := by ring

theorem log_cancellation :
    (7:ℝ)/48-3*(5/144)=1/24 := by ring

theorem angular_coefficient :
    (2:ℝ)*(7/48-3*(5/144))=1/12 := by ring

theorem cutoff_split (f b l r y : ℝ) :
    f*(l+y)-3*b*(l+y)^2/2-b*r*(l+y) =
    f*l-3*b*l^2/2-b*r*l+(f-3*b*l-b*r)*y-3*b*y^2/2 := by ring

theorem cutoff_sum (x y z t : ℝ) :
    x+(y-z)+(z-t)=x+y-t := by ring

theorem charge_log (x : ℝ) :
    (17:ℝ)/108*(3*x)=17*x/36 := by ring

theorem phase_midpoint (s h a b v : ℝ) :
    (s+h*v+a*v^2/2+b*v^3/6)-(s-h*v+a*v^2/2-b*v^3/6)
      =2*h*v+b*v^3/3 := by ring

theorem cubic_adjustment (h a b x : ℝ) (hx : 8*h*x = -a) :
    h*(b/24+a*x)=h*b/24-a^2/8 := by
  linarith [congrArg (fun t : ℝ => a*t) hx]

theorem midpoint_primitive (a b x : ℝ) :
    -2*(b/24-a/8)*x=(a/4-b/12)*x := by ring

theorem chord_difference (a b y : ℝ) :
    (a-b)^2+4*a*b*y=a^2+b^2-2*a*b*(1-2*y) := by ring

theorem endpoint_square (a b : ℝ) : (a+b)^2-(a-b)^2=4*a*b := by ring

theorem reversed_return (x y : ℝ) :
    (-x-y)^2=(x+y)^2 := by ring

theorem tail_remainder (n x : ℝ) :
    (n+x)^2-n^2=x*(2*n+x) := by ring

theorem tail_lower (n x : ℝ) (hn : 2 ≤ n) (hx : -1 ≤ x) :
    n/2 ≤ n+x := by linarith

theorem triangle_weight (u v d : ℝ) :
    (u+v)*((u+d)^2-u^2)/2-((u+d)^3-u^3)/3 =
      d*(u*v+d*((v-u)/2-d/3)) := by ring

theorem full_weight (u v : ℝ) :
    (v-u)*(u*v+(v-u)*((v-u)/2-(v-u)/3)) =
      (v-u)*(u*v+(v-u)^2/6) := by ring

theorem mass_tail (x y v s m q : ℝ)
    (h : (v-s)*(x-y) ≤ 2*(m-q)) (hvs : s < v) :
    x-y ≤ 2*(m-q)/(v-s) := by
  apply (le_div_iff₀ (sub_pos.mpr hvs)).mpr
  rw [mul_comm]
  exact h

theorem midpoint_radius (f e x : ℝ) (h : f ≤ x) (he : x ≤ f+e) :
    -(e/2) ≤ x-(f+e/2) ∧ x-(f+e/2) ≤ e/2 := by
  constructor <;> linarith

theorem shell_update (a b c d t : ℝ) :
    a*(d-t*b)-(c-t*a)*b=a*d-c*b := by ring

theorem shell_increment (a b c d u v : ℝ) :
    (a+u*c)*d-c*(b+v*d)-(a*d-c*b)=(u-v)*c*d := by ring

theorem shell_diagonal (a b c : ℝ) : b*b-a*(c*a)=b^2-c*a^2 := by ring

theorem polynomial_disk (x : ℝ) :
    (2+x)^2-(2-x)^2=8*x := by ring

theorem harmonic_step (a b : ℝ) :
    (a+b)^2-4*a*b=(a-b)^2 := by ring

theorem rational_upper (x : ℝ) : x*(1-x) ≤ 1/4 := by
  linarith [sq_nonneg (x-1/2)]

theorem geometric_tail (x t : ℝ) (hx : x ≤ 1/4) (ht : 0 ≤ t) :
    t ≤ (4/3)*t*(1-x) := by
  linarith [mul_le_mul_of_nonneg_left hx ht]

theorem midpoint_inverse_square (m : ℝ) :
    (3*m)^2+2*(-3*m^2/2-7/6) = 6*m^2-7/3 := by ring

theorem log_moment (l : ℝ) :
    5*((6*l-4)-3*(2*l-16/9))/192=5/144 := by ring

theorem log_second (l : ℝ) :
    5*(2*l-16/9)/48=5*l/24-5/27 := by ring

theorem cutoff_adjustment (l : ℝ) :
    3*(2*l-16/9)/2-7*(6*l-4)/12+2+10*l/9=5/3+11*l/18 := by ring

theorem boundary_value : (1:ℝ)/2-44/27 = -61/54 := by ring

theorem combine_constants (l a z : ℝ) :
    ((-61/54+4*l-22/9-2*a/9-80*z/27)+(5/3+11*l/18))/4
    -3*(5*l/24-5/27)-2*l*(5/144)=11*l/24+17/216-a/18-20*z/27 := by ring

theorem positive_tail (a x y : ℝ) (ha : 0 ≤ a) (h : x ≤ y) :
    a*x ≤ a*y := mul_le_mul_of_nonneg_left h ha

#print axioms radial_normalization
#print axioms log_cancellation
#print axioms angular_coefficient
#print axioms cutoff_split
#print axioms cutoff_sum
#print axioms charge_log
#print axioms phase_midpoint
#print axioms cubic_adjustment
#print axioms midpoint_primitive
#print axioms chord_difference
#print axioms endpoint_square
#print axioms reversed_return
#print axioms tail_remainder
#print axioms tail_lower
#print axioms triangle_weight
#print axioms full_weight
#print axioms mass_tail
#print axioms midpoint_radius
#print axioms shell_update
#print axioms shell_increment
#print axioms shell_diagonal
#print axioms polynomial_disk
#print axioms harmonic_step
#print axioms rational_upper
#print axioms geometric_tail
#print axioms midpoint_inverse_square
#print axioms log_moment
#print axioms log_second
#print axioms cutoff_adjustment
#print axioms boundary_value
#print axioms combine_constants
#print axioms positive_tail

end FiniteExchange
