import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Algebra used in the infinite-shell and interval arguments in
Shell-Exchange.tex. The integration, regularity, and finite certificate
are outside the scope of this supplement. -/

namespace ShellExchange

/-- Focal variables in the Laguerre generating function. -/
theorem focal {r s z t : ℝ} (ht : t^2 = r^2+s^2-2*r*z) :
    2*r + (s+z) + (s-z) = (r+s-t)+(r+s+t) ∧
    2*r * (s+z) = (r+s-t)*(r+s+t) := by
  constructor <;> nlinarith

/-- The two weights after deleting the inverse distance and before it. -/
theorem rectangle (u v R : ℝ) :
    (v-u)*(u+v-R) = v^2-u^2-R*v+R*u := by
  ring

/-- In the first moving-endpoint identity, x is the boundary integral
and y the interior loss. -/
theorem tail_lower {R b T A d x y : ℝ} (hr : 0 < R) (hb : 0 < b)
    (hx : 0 ≤ x) (hy : y ≤ 2*R*A/b^2)
    (ht : T ≤ 2*A/b) (hi : T+R*d = x-y) :
    -2*A/(R*b)-2*A/b^2 ≤ d := by
  apply le_of_mul_le_mul_left _ hr
  have h : R*(-2*A/(R*b)-2*A/b^2) = -(2*A/b) - 2*R*A/b^2 := by
    field_simp
  rw [h]
  linarith

/-- The second identity bounds x via the corresponding mass moment. -/
theorem tail_upper {R b T A d a x y X Y : ℝ} (hr : 0 < R) (hb : 0 < b)
    (hx : x ≤ 2*X/b) (hy : 0 ≤ y) (ht : 0 ≤ T) (hY : Y ≤ R*A/b)
    (hi : T+R*d = x-y) (hj : A+R*a = X-Y) :
    d ≤ 2/b*((1+R/b)*A/R+a) := by
  apply le_of_mul_le_mul_left _ hr
  have h : R*(2/b*((1+R/b)*A/R+a)) = 2*(A+R*a+R*A/b)/b := by
    field_simp
    ring
  rw [h]
  refine le_trans (show R*d ≤ x by linarith) (hx.trans ?_)
  apply div_le_div_of_nonneg_right _ hb.le
  linarith

/-- Convexity of the generating polynomials is preserved by the recursion. -/
theorem positive_step {i s x y : ℝ} (hi : 0 ≤ i) (hs : 0 ≤ s) (hs' : s ≤ 1)
    (hx : 0 ≤ x) (hx' : x ≤ 1) (hy : 0 ≤ y) (hy' : y ≤ 1) :
    0 ≤ (2*x+i*s*y)/(i+2) ∧ (2*x+i*s*y)/(i+2) ≤ 1 := by
  have ha : i*s ≤ i := by nlinarith
  have hb : 0 ≤ i*s := by positivity
  refine ⟨by positivity, (div_le_iff₀ (by positivity : 0 < i+2)).mpr ?_⟩
  nlinarith [mul_le_mul_of_nonneg_left hy' hb]

/-- Absolute error of the shift recurrence at any degree. -/
theorem shift_error {i L x y : ℝ} (hx : |x| ≤ L) (hy : |y| ≤ (1+2*i)*L) :
    |2*x-y| ≤ (1+2*(i+1))*L := by
  rw [abs_le] at hx hy ⊢
  constructor <;> linarith

/-- Cubing the LDA derivative gives 48 q divided by pi squared. -/
theorem lda_slope {q g p : ℝ} (hq : 0 < q) (hp : 0 < p)
    (h : 4*p^2*g^3 = 81*q^4) :
    (4*g/(3*q))^3 = 48*q/p^2 := by
  field_simp
  linarith

/-- A weighted chord on a padded interval is monotone in its mean. -/
theorem chord {x y a b u v : ℝ} (h : a < b)
    (hu : x ≤ y) (hv : u ≤ v) :
    (u*(b-x)+v*(x-a))/(b-a) ≤ (u*(b-y)+v*(y-a))/(b-a) := by
  apply div_le_div_of_nonneg_right _ (sub_nonneg.mpr h.le)
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv)]

/-- After r=1 the second negative shell cannot erase the accumulated mass. -/
theorem cumulative_positive {m n u : ℝ} (hm : 0.0045 < m) (hn : n < 0.00103)
    (hu : m-n ≤ u) : 0 < u := by
  linarith

/-- The two cusp factors have different radial exponents. -/
theorem derivative {x d l p q : ℝ} (hx : p = d-2*x) (hl : q = -(8/3)*l) :
    p-q = d-2*x+(8/3)*l := by
  linarith

end ShellExchange
#print axioms ShellExchange.focal
#print axioms ShellExchange.rectangle
#print axioms ShellExchange.tail_lower
#print axioms ShellExchange.tail_upper
#print axioms ShellExchange.positive_step
#print axioms ShellExchange.shift_error
#print axioms ShellExchange.lda_slope
#print axioms ShellExchange.chord
#print axioms ShellExchange.cumulative_positive
#print axioms ShellExchange.derivative
