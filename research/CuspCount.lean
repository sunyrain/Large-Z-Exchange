import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities from Cusp-Count.tex. The PDE and operator estimates
are analytic arguments. This file verifies selected reductions in ℝ. -/
namespace CuspCount

theorem hardy_pair (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : a^2 ≤ 2*a*b) : a ≤ 2*b := by
  by_cases hz : a = 0
  · linarith
  exact le_of_mul_le_mul_left (by linarith : a*a ≤ a*(2*b))
    (lt_of_le_of_ne ha (Ne.symm hz))

theorem hardy_twice (a b c : ℝ)
    (h : a ≤ 4*b) (k : b ≤ 4*c) : a ≤ 16*c := by linarith

theorem pole_gain (x r : ℝ) (hr : 0 < r) (hx : x ≤ r) :
    x/r^2 ≤ 1/r := by
  rw [div_le_div_iff₀ (pow_pos hr 2) hr]
  nlinarith

theorem dyadic_ratio (a b d : ℝ) (ha : 0 ≤ a) (hd : 0 < d)
    (hl : 2*d ≤ 3*b) (hr : 3*b ≤ 4*d) :
    |(d-b)/(a+d)| ≤ 1/3 := by
  rw [abs_div, abs_of_pos (by linarith : 0 < a+d)]
  apply (div_le_iff₀ (by linarith : 0 < a+d)).mpr
  apply abs_le.mpr
  constructor <;> linarith

theorem geometric_step (a b d r : ℝ) (hab : a+b ≠ 0) (had : a+d ≠ 0) :
    r/(a+b) = r/(a+d)+(r*((d-b)/(a+d)))/(a+b) := by
  field_simp
  ring

theorem resolvent_bound (a b : ℝ) (ha : 0 ≤ a) (hb : 1 ≤ b) :
    2*a/(a+b) ≤ 2 := by
  apply (div_le_iff₀ (by linarith : 0 < a+b)).mpr
  linarith

theorem fixed_source (q q₀ r : ℝ) :
    q/r = q₀/r+(q-q₀)/r := by rw [sub_div]; ring

theorem moving_source (p u v j : ℝ) :
    -p*u+j+p*(u-v) = -p*v+j := by ring

theorem stationary_cancellation (x c c₀ s p l : ℝ) :
    c*(x+p*l)-s-c₀*p*l = c*x-s+(c-c₀)*p*l := by ring

theorem squared_projection (n k t : ℝ) (hk : k ≤ n) (ht : t ≤ k) :
    2*(n-t) = 2*(k-t)+2*(n-k) ∧ 0 ≤ n-t := by
  constructor
  · ring
  · linarith

theorem scalar_angular_bound (a j p : ℝ) (h : p ≤ a*j) :
    (a-j)^2 ≤ a^2+j^2-2*p := by linarith

theorem degree_square (a b e : ℝ) (ha : 1/4 ≤ a) (hb : 0 ≤ b)
    (he : 0 ≤ e) (h : e ≤ |a-b|) : e/4 ≤ |a^2-b^2| := by
  rw [show a^2-b^2=(a-b)*(a+b) by ring, abs_mul,
      abs_of_pos (by linarith : 0 < a+b)]
  nlinarith

theorem two_shifts (x y z : ℝ) : (x-z)^2 ≤ 2*(x-y)^2+2*(y-z)^2 := by
  nlinarith [sq_nonneg (x-2*y+z)]

theorem squared_threshold (t b e : ℝ) (ht : 0 ≤ t) (hb : 0 ≤ b)
    (he : 0 ≤ e) (h : e ≤ |b-t|) : t*e ≤ |b^2-t^2| := by
  rw [show b^2-t^2=(b-t)*(b+t) by ring, abs_mul,
      abs_of_nonneg (by linarith : 0 ≤ b+t)]
  nlinarith

theorem finite_fourier_powers :
    ((-5/3-1)/2 : ℝ) = -4/3 ∧ ((-2-1)/2 : ℝ) = -3/2 := by norm_num

theorem scaled_contact (d : ℝ) :
    4-3/2*(3-d) = -1/2+3*d/2 := by ring

theorem projected_contact (d : ℝ) :
    5-(4/3+1/2)*(3-d) = -1/2+11*d/6 := by ring

theorem sharp_balance (d : ℝ) :
    -1/2+11*d/6 ≤ -d ↔ d ≤ 3/17 := by constructor <;> intro h <;> linarith

theorem error_budget (d : ℝ) (h : d ≤ 3/17) :
    -1/2+3*d/2 ≤ -d ∧ 8*d/3-(3-d)/2 ≤ -d ∧
    4-(4/3+1/2)*(3-d) ≤ -d ∧ -1+4*d ≤ -d := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem leading_root (b s : ℝ) : 2*((b-s)/2)-b+s=0 := by ring

theorem next_root (b s : ℝ) :
    2*((b-2)*(b-s)/4)+(2-b)*((b-s)/2)=0 := by ring

theorem cubed_root (b s : ℝ) :
    3*((b-2)*(b-s)/4)+3*((b-s)/2)^2=3*(b-s)*(2*b-s-2)/4 := by ring

theorem variance_displacement (h h₂ : ℝ) :
    (h₂-(h+2)*h+2*h)+(h₂-2*h*h+h^2)=2*(h₂-h^2) := by ring

theorem log_inversion (s : ℝ) : 3/2*(2/3*s) = s := by ring

end CuspCount
#print axioms CuspCount.hardy_pair
#print axioms CuspCount.hardy_twice
#print axioms CuspCount.pole_gain
#print axioms CuspCount.dyadic_ratio
#print axioms CuspCount.geometric_step
#print axioms CuspCount.resolvent_bound
#print axioms CuspCount.fixed_source
#print axioms CuspCount.moving_source
#print axioms CuspCount.stationary_cancellation
#print axioms CuspCount.squared_projection
#print axioms CuspCount.scalar_angular_bound
#print axioms CuspCount.degree_square
#print axioms CuspCount.two_shifts
#print axioms CuspCount.squared_threshold
#print axioms CuspCount.finite_fourier_powers
#print axioms CuspCount.scaled_contact
#print axioms CuspCount.projected_contact
#print axioms CuspCount.sharp_balance
#print axioms CuspCount.error_budget
#print axioms CuspCount.leading_root
#print axioms CuspCount.next_root
#print axioms CuspCount.cubed_root
#print axioms CuspCount.variance_displacement
#print axioms CuspCount.log_inversion
