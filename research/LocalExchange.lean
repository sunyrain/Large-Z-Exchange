import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Scalar and Hilbert-space steps for Local-Exchange.tex.
All spectral, covariance and measure estimates are hypotheses here.
-/

noncomputable section
namespace LocalExchange
open Finset

/-- The last three arrays need only be paired against the HH array.
There is no upper bound on the norm of their sum. -/
theorem four_arrays {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (hh hl lh ll : E) :
    ‖hh‖^2 - ‖hh + hl + lh + ll‖^2 ≤
      -2 * (inner ℝ hh hl + inner ℝ hh lh + inner ℝ hh ll) := by
  rw [add_assoc, add_assoc, norm_add_sq_real, inner_add_right, inner_add_right]
  linarith [sq_nonneg ‖hl + (lh + ll)‖]

/-- The scalar mixed two-block cap with u = sqrt n and s = sqrt b.
Here x, y bound the two mixed inner products in absolute value and z
bounds the HH against LL product. -/
theorem mixed_cap {m u s x y z D : ℝ}
    (hm : 0 ≤ m) (hu : 0 ≤ u) (hs : 0 ≤ s)
    (hs1 : s ≤ 1) (hm1 : m ≤ 2*u^2)
    (hx : x^2 ≤ m^3*s^2) (hy : y^2 ≤ m^3*s^2)
    (hz : z^2 ≤ m^2*s^2*(1+s^2))
    (gain : D ≤ 6*u^2*s^2 + 5*m*s^2 + 2*(x+y+z)) :
    D ≤ 22*u^2*(1+u)*s := by
  have cross (v : ℝ) (hv : v^2 ≤ m^3*s^2) : v ≤ 3*u^3*s := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by positivity)
    calc
      _ ≤ _ := hv
      _ ≤ (2*u^2)^3*s^2 := mul_le_mul_of_nonneg_right
        (pow_le_pow_left₀ hm hm1 _) (sq_nonneg s)
      _ ≤ _ := by nlinarith [show 0 ≤ u^6*s^2 by positivity]
  have h2 : s^2 ≤ s := by nlinarith
  have low : z ≤ 3*u^2*s := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by positivity)
    calc
      _ ≤ _ := hz
      _ ≤ (2*u^2)^2*s^2*2 := by
        refine mul_le_mul ?_ (by linarith) (by positivity) (by positivity)
        exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hm hm1 _) (sq_nonneg s)
      _ ≤ _ := by nlinarith [show 0 ≤ u^4*s^2 by positivity]
  linarith [cross x hx, cross y hy, mul_le_mul_of_nonneg_right hm1 (sq_nonneg s),
    mul_le_mul_of_nonneg_left h2 (sq_nonneg u), show 0 ≤ u^3*s by positivity]

/-- Upper bounds for a weighted test and its complement, plus an integral
bound on the unweighted discrepancy, imply an absolute bound. -/
theorem complement {D x y e : ℝ}
    (hx : x ≤ e) (hy : y ≤ e) (sum : x+y = D) :
    |x| ≤ |D| + e := by
  rw [abs_le]
  constructor <;> linarith [neg_le_abs D,abs_nonneg D]

/-- Localize the commutator through a larger cutoff v. The support
conditions are vw = w at the variable point and at the ball centre. -/
theorem nested_identity {v w V W : ℝ} (hp : v*w = w) (hc : V*W = W) :
    w-W = v*(w-W) + W*(v-V) := by
  linarith

/-- A bound on the square after localizing the fluctuation is applied
before the multiplicity of nested scales is estimated. -/
theorem iterative_control (C E : ℝ) (hC : 0 ≤ C) (J : ℕ → ℝ) (n : ℕ)
    (step : ∀ j < n, J j ≤ E+C*J (j+1)) :
    J 0 ≤ (∑ j ∈ range n, C^j * E) + C^n * J n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have prev := ih (fun j hj => step j (by omega))
    have next := mul_le_mul_of_nonneg_left (step n (by omega)) (pow_nonneg hC n)
    rw [sum_range_succ,pow_succ]
    linarith

theorem bounded_depth :
    (7/6:ℝ)^44 < 1000 ∧ (1000:ℝ) < (7/6:ℝ)^45 := by norm_num


/-- The pair covariance and weighted Hilbert--Schmidt products are
estimated separately on retained balls. -/
theorem retained {D q v Q R V W E : ℝ}
    (hd : D = q-v) (he : 0 ≤ E)
    (hq : q^2 ≤ Q*R) (hv : v^2 ≤ V*W)
    (hR : 0 ≤ R) (hW : 0 ≤ W)
    (h₁ : Q ≤ E) (h₂ : R ≤ E) (h₃ : V ≤ E) (h₄ : W ≤ E) :
    |D| ≤ 2*E := by
  have hq' := hq.trans (mul_le_mul h₁ h₂ hR he)
  have hv' := hv.trans (mul_le_mul h₃ h₄ hW he)
  rw [hd,abs_le]
  constructor <;> nlinarith [sq_nonneg (q+v)]

/-- The adverse n^(3/2) factor in the mixed cap is absorbed by the
charge bound. Use k = t^2 and b = s². -/
theorem local_charge {n t s x : ℝ} (ht : 1 ≤ t) (hs : 0 ≤ s) (hn : 0 ≤ n)
    (hm : n ≤ t^6) (hx : x ≤ 22*n*(1+√n)*s) :
    x ≤ 44*t^3*s*n := by
  have ht' : 0 < t := by linarith
  have hl : 1 ≤ t^3 := one_le_pow₀ ht
  have hu : √n ≤ t^3 := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by positivity)
    rw [Real.sq_sqrt hn]
    convert hm using 1
    ring
  linarith [mul_le_mul_of_nonneg_right (show 1+√n ≤ 2*t^3 by linarith)
    (show 0 ≤ n*s by positivity)]

/-! A signed multiplier at relative size μ may lose both signs in
the pair and exchange terms, but their sum at the positive envelope
is the direct square minus the deficit. -/
theorem residual {V Q X P R μ x p q v m : ℝ}
    (h : Q-V = R-X-P) (hp : q-v = m^2-x-p) (hq : 0 ≤ q)
    (hr : 0 ≤ R) (hx : X ≤ μ^2*x) (ha : P ≤ μ^2*p) :
    V ≤ Q + μ^2*(m^2+v) := by
  have hb : x+p ≤ m^2+v := by linarith
  linarith [mul_le_mul_of_nonneg_left hb (sq_nonneg μ)]

/-- The truncated ball symbol has no zeros, even on shells near the
zeros of the sine. Put a = sin(y), b = cos(y), d = sin(y) / y. -/
theorem truncated_tail {a b d : ℝ} (hu : a^2+b^2=1) (hd : d^2 ≤ a^2) :
    1/3 ≤ (d-b)^2+a^2 ∧ (d-b)^2+a^2 ≤ 3 := by
  constructor <;> nlinarith [sq_nonneg (d+b), sq_nonneg (2*d-b),
                               sq_nonneg a, sq_nonneg b, sq_nonneg (d-b)]

/-- Site energies add to zero despite a signed jump at the first site. -/
theorem step_rows (c s : ℝ) :
    ((1/2-c)*s/8 + (c-1/2)*s/8 + (1/2-1/2)*s/8 + (c-c)*s/8) = 0 := by
  ring

end LocalExchange
#print axioms LocalExchange.four_arrays
#print axioms LocalExchange.mixed_cap
#print axioms LocalExchange.complement
#print axioms LocalExchange.nested_identity
#print axioms LocalExchange.iterative_control
#print axioms LocalExchange.bounded_depth
#print axioms LocalExchange.retained
#print axioms LocalExchange.local_charge
#print axioms LocalExchange.residual
#print axioms LocalExchange.truncated_tail
#print axioms LocalExchange.step_rows
