import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite algebra for Transition-Weyl.tex. The atomic estimates,
singular-value limits and radial ODE analysis are not formalized. -/
namespace TransitionWeyl

open Finset

theorem band_split {A : Type*} [Ring A] (p u v : A) :
    p+v+(1-u-p)+(u-v) = 1 := by noncomm_ring

theorem deleted_block {A : Type*} [Ring A] (p x y : A) (hp : p*p = p) :
    x*(1-p)*((1-p)*y) = x*y-x*p*(p*y) := by
  calc
    x*(1-p)*((1-p)*y) = x*((1-p)*(1-p))*y := by noncomm_ring
    _ = x*(1-p)*y := by rw [show (1-p)*(1-p) = 1-p by
                                calc
                                  _ = 1-p-p+p*p := by noncomm_ring
                                  _ = _ := by rw [hp]; abel]
    _ = _ := by rw [mul_assoc x p (p*y), ← mul_assoc p p y, hp]; noncomm_ring

theorem deep_bound (v w a e : ℝ) (h : v^2+w^2 = a^2)
    (hw : w^2 ≤ e*a^2) : (1-e)*a^2 ≤ v^2 := by nlinarith

theorem lower_threshold (x y t e : ℝ) (h : |y-x| ≤ e*x+e)
    (ht : t+e < (1-e)*x) : t < y := by
  have h' := (abs_le.mp h).1
  nlinarith

theorem upper_threshold (x y t e : ℝ) (h : |y-x| ≤ e*x+e)
    (ht : (1+e)*x+e < t) : y < t := by
  have h' := (abs_le.mp h).2
  nlinarith

theorem interpolation_scale (m : ℝ) (h : m ≠ 0) :
    (1/m^2)/m^2 = 1/m^4 := by
  field_simp

theorem gram_product_order : (8/3 : ℝ) = 4/3+4/3 := by norm_num

theorem output_order : (4/3 : ℝ) < 4/3+1/2 := by norm_num

theorem nested_inputs {A : Type*} [Ring A] (p q t : A) :
    t - t*p = t*(q-p) + t*(1-q) := by noncomm_ring

theorem orthogonal_inputs {A : Type*} [Ring A] (p x y : A) (hp : p*p = p) :
    (x*p)*((1-p)*y) = 0 := by
  have he : p*(1-p) = 0 := by rw [mul_sub, mul_one, hp, sub_self]
  rw [mul_assoc, ← mul_assoc p, he, zero_mul, mul_zero]

theorem wronskian (u v e f q : ℝ) :
    u*(2*(q-f)*v)-v*(2*(q-e)*u) = -2*(f-e)*u*v := by ring

theorem radius_integration (a j : ℕ) :
    2*a+2*j+1 = 2*a+2*(j+1)-1 := by omega

theorem interlacing_log (r s t v : ℝ)
    (h₁ : |r-s| ≤ v) (h₂ : |t-s| ≤ v) :
    |r+t-2*s| ≤ 2*v := by
  rw [show r+t-2*s = (r-s)+(t-s) by ring]
  exact (abs_add_le _ _).trans (by linarith)

theorem interlacing_sum (r s t : ℕ → ℝ) (n : ℕ) :
    (∑ i ∈ range (n+1), r i) + (∑ i ∈ range n, t i)
      - 2*(∑ i ∈ range n, s i) =
    r 0 + (∑ i ∈ range n, (r (i+1)-s i)) + (∑ i ∈ range n, (t i-s i)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ r (n+1), sum_range_succ t, sum_range_succ s,
        sum_range_succ (fun i => r (i+1)-s i), sum_range_succ (fun i => t i-s i)]
    linarith

theorem projection_angle (b : ℝ) :
    2*(1-b^2) ≤ 4*(1-b) := by nlinarith [sq_nonneg (1-b)]

theorem weighted_channels (m : ℕ) :
    2*(∑ l ∈ range (m+1), (l+1)) = (m+1)*(m+2) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ, mul_add, ih]
    ring

theorem top_degree (n : ℝ) :
    n^2+3*n = n*(n+3) := by ring

theorem beam_symbol (r x y z a b c : ℝ) :
    (r^2-x^2)*a^2+(r^2-y^2)*b^2+(r^2-z^2)*c^2
    -2*(x*y*a*b+x*z*a*c+y*z*b*c) =
    r^2*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2 := by ring

theorem removed_section (u v : ℝ) :
    1 + max (u-v) 0 = u+(1-v)+max (v-u) 0 := by
  rcases le_total u v with h | h
  · rw [max_eq_right (by linarith : u-v ≤ 0), max_eq_left (by linarith : 0 ≤ v-u)]
    ring
  · rw [max_eq_left (by linarith : 0 ≤ u-v), max_eq_right (by linarith : v-u ≤ 0)]
    ring

theorem angular_normalization (p : ℝ) (hp : p ≠ 0) :
    6/(2*p)^3*(4*p/3) = 1/p^2 := by field_simp; ring

theorem upper_edge (e : ℝ) :
    3*(e*(e/2)^3/3-(e/2)^4/2) = e^4/32 := by ring

theorem fine_edge (u : ℝ) (hu : u ≠ 0) :
    2/u-u^3*(1/u^2)^2/2 = 3/(2*u) := by field_simp; ring

theorem edge_integral (p : ℝ) (hp : p ≠ 0) :
    (4*p)^2/(2*p)^3/5 = 2/(5*p) := by field_simp; ring

theorem discarded_scale (m : ℝ) (hm : m ≠ 0) :
    m^8/m^3 = m^5 := by field_simp

theorem summable_threshold (q : ℝ) : 1 < 8*q/3 ↔ 3/8 < q := by
  constructor <;> intro h <;> linarith

end TransitionWeyl
#print axioms TransitionWeyl.band_split
#print axioms TransitionWeyl.deleted_block
#print axioms TransitionWeyl.deep_bound
#print axioms TransitionWeyl.lower_threshold
#print axioms TransitionWeyl.upper_threshold
#print axioms TransitionWeyl.interpolation_scale
#print axioms TransitionWeyl.gram_product_order
#print axioms TransitionWeyl.output_order
#print axioms TransitionWeyl.nested_inputs
#print axioms TransitionWeyl.orthogonal_inputs
#print axioms TransitionWeyl.wronskian
#print axioms TransitionWeyl.radius_integration
#print axioms TransitionWeyl.interlacing_log
#print axioms TransitionWeyl.interlacing_sum
#print axioms TransitionWeyl.projection_angle
#print axioms TransitionWeyl.weighted_channels
#print axioms TransitionWeyl.top_degree
#print axioms TransitionWeyl.beam_symbol
#print axioms TransitionWeyl.removed_section
#print axioms TransitionWeyl.angular_normalization
#print axioms TransitionWeyl.upper_edge
#print axioms TransitionWeyl.fine_edge
#print axioms TransitionWeyl.edge_integral
#print axioms TransitionWeyl.discarded_scale
#print axioms TransitionWeyl.summable_threshold
