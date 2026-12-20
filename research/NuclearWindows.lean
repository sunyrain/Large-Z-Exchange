import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Algebraic parts of Nuclear-Windows.tex. The analytic inequalities
and their operator domains are not formalized here. -/

namespace NuclearWindows

/-- Removing a mode inside the ball costs exactly the spectator count. -/
theorem count_shift {A : Type*} [Ring A] (N a m : A)
    (hn : N*a = a*N-a) (hm : m*a = a*m) :
    (N-m)*a = a*(N-m)-a := by
  rw [sub_mul, hn, hm, mul_sub]
  noncomm_ring

/-- The single-ball two-body interaction and its annihilation commutator. -/
theorem commutator {A : Type*} [Ring A] (N a : A) (h : a*N = N*a+a) :
    a*(N*(N-1))-(N*(N-1))*a = 2*N*a := by
  have h2 : a*(N*N) = (N*a+a)*N := by rw [← mul_assoc, h]
  have h3 : N*a*N = N*(N*a+a) := by rw [mul_assoc N a N, h]
  rw [mul_sub N N 1, mul_one, mul_sub, h2, add_mul, h3, h]
  noncomm_ring

/-- Orthogonal summation of the two quadratic forms for disjoint odd terms. -/
theorem odd_sum {A : Type*} [Ring A] (a b x y : A)
    (hx : x*b+b*x = 0) (hy : y*a+a*y = 0) :
    (x+y)*(a+b)+(a+b)*(x+y) = x*a+a*x+(y*b+b*y) := by
  calc
    _ = x*a+a*x+(y*b+b*y)+(x*b+b*x)+(y*a+a*y) := by noncomm_ring
    _ = _ := by rw [hx,hy,add_zero,add_zero]

theorem variance (m second : ℝ) :
    second-m-m^2 = (second-m^2)-m := by ring

theorem indirect {m second : ℝ} (h : m^2 ≤ second) (hp : m ≤ second) :
    m^2-(second-m) ≤ min m (m^2) := by
  exact le_min (by linarith) (by linarith)

/-- Removing a uniformly chosen electron from a trial state. -/
theorem energy_removal {Z E H W : ℝ} (hz : 0 < Z) (hw : 0 ≤ W)
    (hm : E ≤ Z/(Z+1)*H+(Z-1)/(Z+1)*W) :
    (1+1/Z)*E ≤ H+W := by
  have hzp : 0 < Z+1 := by linarith
  have h : (Z+1)*E ≤ Z*H+(Z-1)*W := by
    calc
      _ ≤ (Z+1)*(Z/(Z+1)*H+(Z-1)/(Z+1)*W) := mul_le_mul_of_nonneg_left hm hzp.le
      _ = _ := by field_simp
  apply le_of_mul_le_mul_left _ hz
  have h1 : Z*((1+1/Z)*E) = (Z+1)*E := by field_simp
  rw [h1]
  linarith

/-- Uniform count bootstrap with u playing the role of M^(1/3) / sqrt(s). -/
theorem count_bootstrap {u C : ℝ} (hC : 0 < C) (hu : 1 ≤ u)
    (h : u^5 ≤ C*(u^3+1)) : u^2 ≤ 2*C := by
  have hu0 : 0 < u := by linarith
  have h3 : 1 ≤ u^3 := one_le_pow₀ hu
  apply le_of_mul_le_mul_left _ (show 0 < u^3 by positivity)
  nlinarith [mul_le_mul_of_nonneg_left h3 hC.le]

theorem output_gap {t w x : ℝ} (ht : 0 < t)
    (h : t / 2 * x ≤ w) : x ≤ 2*w/t := by
  apply (le_div_iff₀ ht).mpr
  linarith

theorem mixed {w s t : ℝ} (ht : 0 < t) :
    (w/t)^2 * s*t = w^2*(s/t) := by field_simp

/-- Scalar form of the flux derivative. -/
theorem flux {r l E u v a : ℝ} (hr : 0 < r)
    (ha : a = -(2*E+2/r-l*(l+1)/r^2)*u) :
    2*v*a + (-2/r^2+2*l^2/r^3)*u^2 + 2*(2*E+2/r-l^2/r^2)*u*v =
      l*(2*u*v)/r^2+(-2/r^2+2*l^2/r^3)*u^2 := by
  rw [ha]
  field_simp
  ring

/-- Agreement with the telescoping boundary current. -/
theorem tail_boundary {r l : ℝ} (hr : 0 < r) (hl : 0 < l) (U d : ℝ) :
    -2*l/r^2*(-d/2+(-l/r+1/l)*U) =
      l*d/r^2+(-2/r^2+2*l^2/r^3)*U := by
  field_simp
  ring

theorem virial {r : ℝ} (hr : 0 < r) (l E U d V : ℝ) :
    V+(2*E+2/r-l^2/r^2)*U-l*U/r^2 +
      r*(l*d/r^2+(-2/r^2+2*l^2/r^3)*U-l*d/r^2+2*l*U/r^3) =
      V+(2*E+l*(l+1)/r^2)*U := by
  field_simp
  ring

/-- Positivity before the angular turning region. -/
theorem inner_channel {b r l a : ℝ} (hr : 0 < r) (hrb : r ≤ b)
    (hl : 0 ≤ l) (hb : b ≤ 2*l^2) (ha : a*b ≤ 1/8) :
    1/(4*b) ≤ l*(l+1)/r^2 - 2*a := by
  have hb0 : 0 < b := lt_of_lt_of_le hr hrb
  have h : 1/(2*b) ≤ l*(l+1)/r^2 := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have h1 : b ≤ 2*(l*(l+1)) := by linarith
    nlinarith [mul_le_mul_of_nonneg_right h1 hb0.le, mul_self_le_mul_self hr.le hrb]
  have hh : 1/(4*b)+2*a ≤ 1/(2*b) := by
    field_simp
    linarith
  linarith

theorem outer_channel {r l a : ℝ} (hr : 0 < r)
    (hl : 2*l^2 ≤ r) (ha : a*r ≤ 1/8) :
    1/r ≤ 2/r-l^2/r^2-2*a := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right ha hr.le]

/-- Positive lower bound from variation of constants. -/
theorem channel_lower {x c C y : ℝ} (hx : 0 ≤ x) (hc : 0 < c)
    (h : C*x ≤ c/2) (hy : c*x-C*x^2 ≤ y) :
    (c/2)^2*x^2 ≤ y^2 := by
  rw [← mul_pow]
  apply pow_le_pow_left₀ (by positivity)
  nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem eikonal {k r l : ℝ} (h : k^2 = 2*(1/r-l)) :
    k^2/2-1/r+l = 0 := by linarith

theorem hole_projection {a x r : ℝ} (ha : 0 < a)
    (h : a^2/4*x ≤ r^2) : x ≤ (2*r/a)^2 := by
  rw [div_pow, le_div_iff₀ (by positivity)]
  linarith

theorem local_effect {p d : ℝ} (hp : 1-1/20 ≤ p) (hd : 2*p ≤ d) :
    19/10 ≤ d := by linarith

theorem mixture {a d e x : ℝ} (ha : 0 ≤ a) (ha1 : a ≤ 1)
    (hd : 19/10 ≤ d) (he : e ≤ a/10)
    (hx : a*d-(1-a)*e ≤ x) : 9*a/5 ≤ x := by
  nlinarith [mul_le_mul_of_nonneg_left hd ha,
             mul_le_mul_of_nonneg_left he (sub_nonneg.mpr ha1)]

theorem freeze_exchange (T D XX XG K y : ℝ) :
    T+y*(D-K+XG) = T+y*(D-XX)+y*(XX+XG-K) := by ring

theorem minimizer_excess {a b c d e : ℝ}
    (ha : a ≤ b+e) (hc : b ≤ c) (hd : d ≤ a-c) : d ≤ e := by linarith

theorem derivative_balance (j : ℝ) (hj : 0 ≤ j) :
    3/2*(2/(6*j+3)) = 1/(2*j+1) ∧
    1-3*j*(2/(6*j+3)) = 1/(2*j+1) := by
  have h : 0 < 6*j+3 := by positivity
  have h' : 0 < 2*j+1 := by positivity
  constructor <;> field_simp <;> ring

#print axioms count_shift
#print axioms commutator
#print axioms odd_sum
#print axioms variance
#print axioms indirect
#print axioms energy_removal
#print axioms count_bootstrap
#print axioms output_gap
#print axioms mixed
#print axioms flux
#print axioms tail_boundary
#print axioms virial
#print axioms inner_channel
#print axioms outer_channel
#print axioms channel_lower
#print axioms eikonal
#print axioms hole_projection
#print axioms local_effect
#print axioms mixture
#print axioms freeze_exchange
#print axioms minimizer_excess
#print axioms derivative_balance

end NuclearWindows
