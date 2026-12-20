import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
Finite implications in Measured-Modes.tex. The spectral inputs, Fock
construction and uniformity of the constants are assumptions on paper.
-/
namespace MeasuredModes

theorem odds_factor {A : Type*} [Ring A] (b p l : A) (hl : (1-b)*l = 1) :
    (1-b)*(1+l*b*p)=1-b+b*p := by
  rw [mul_add, mul_one, ← mul_assoc, ← mul_assoc, hl, one_mul]

theorem determinant_minor (a b c d s t : ℝ) :
    (1+s*a)*(1+t*d)-(s*b)*(t*c)=1+s*a+t*d+s*t*(a*d-b*c) := by
  ring

theorem rank_two_wedge {K : Type*} [CommRing K] (a b c d e f g h : K) :
    (a*f-b*e)*(c*h-d*g)-(a*g-c*e)*(b*h-d*f)+(a*h-d*e)*(b*g-c*f)=0 := by
  ring

theorem odds_to_covariance {A : Type*} [Ring A] (r l : A) (h : (1+r)*l=1) :
    r*l=1-l := by
  rw [add_mul,one_mul] at h
  exact eq_sub_of_add_eq (by rw [add_comm,h])

theorem occupation_budget (t a b c : ℝ) (hm : t ≤ a+b+c)
    (ha : a≤b) (hb : c≤2*b) : t≤4*b := by linarith

theorem lost_rank (z n q u : ℕ) (hq : q ≤ 4*n) (hu : u≤4*n)
    (hz : z ≤ 2*q+u) : z ≤ 12*n := by omega

theorem mixture_rank (n r : ℕ) :
    n+4*r+6≤4*(n+r)+6 := by omega

theorem surviving_interval (n : ℕ) : 13*n-12*n=n := by omega

theorem outside_cutoff (s err c d : ℝ) (hs : c*d ≤ s)
    (he : err ≤ c*d/2) : c*d/2 ≤ s-err := by linarith

theorem spectator_bound (v a b c d : ℝ) (hv : v^2 ≤ a*b)
    (ha : 0≤a) (hb : b≤d^2) (hc : 4*a≤c^2) :
    4*v^2 ≤ (c*d)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left hb ha,
              mul_le_mul_of_nonneg_right hc (sq_nonneg d)]

theorem radial_polar_test (x a b : ℝ) (h : a^2+b^2≤x^2) :
    b^2 ≤ (x-a)*(x+a) := by nlinarith

theorem deficit (x a b : ℝ) (hx : 0 < x)
    (h : a^2+b^2≤x^2) : b^2/(2*x) ≤ x-a := by
  rw [div_le_iff₀ (by linarith : (0:ℝ)<2*x)]
  nlinarith [sq_nonneg (x-a)]

theorem strength (x a b c d : ℝ) (h : a^2+b^2≤x^2)
    (hb : 0<x) (he : c≤b^2/(2*x)-d) :
    c≤x-a-d := by
  have := deficit x a b hb h
  exact le_trans he (sub_le_sub_right this d)

theorem witness_bound (u v e : ℝ) (hu : 0 < u) :
    -e + 2*(v/u)*v - (v/u)^2*u = v^2/u-e := by
  field_simp
  ring

theorem spectral_weight (v c s z : ℝ) (hz : v≤z*s)
    (hc : c/2≤v) (hp : z>0) : c/(2*z)≤s := by
  rw [div_le_iff₀ (by linarith : (0:ℝ)<2*z)]
  linarith

theorem positive_mass (v w c e d : ℝ) (hv : d≤v) (hc : 0≤c)
    (h : c*v-e≤w) (he : e≤c*d/2) : c*d/2≤w := by
  nlinarith [mul_le_mul_of_nonneg_left hv hc]

theorem sign_test (x t a : ℝ) : x + t*(2*a-1) = (x+2*a*t)-t := by ring

theorem pinching (d z a t p w c : ℝ) (h : z+t-p≤d)
    (h₀ : a-p≤z) (h₁ : w+(2*c-1)*t≤a) :
    w+2*c*t-2*p≤d := by linarith

theorem vacuum_loss (d w t p s c : ℝ) (h : w+2*c*t-2*p≤d)
    (hb : d≤w+2*s+2*p) (hs : p≤s) : c*t≤3*s := by linarith

theorem occupancy (q t c s : ℝ) (ht : c*t≤3*s)
    (hc : 0≤c) (hq : q≤2*t) : c*q≤6*s := by
  linarith [mul_le_mul_of_nonneg_left hq hc]

theorem double_count (x y a : ℝ) (hy : 0≤y) (h : a≤(x^2-y)/2) :
    2*a≤x^2 := by linarith

theorem outside_mean (n z d a : ℝ)
    (h : a≤(z*d)^2) (hz : z^2≤n) : a≤n*d^2 := by
  nlinarith [mul_le_mul_of_nonneg_right hz (sq_nonneg d)]

theorem exponent_balance (n z : ℝ) (hn : n ≠ 0) (hz : z ≠ 0) :
    z * ((1/z)*(1/n)^5)^2 = (1/z)*(1/n)^10 := by
  field_simp

theorem strict_margin (a b z v d : ℝ)
    (h : a*z*v-b*v ≤ d) (hv : 0≤v) (hz : 2*b ≤ a*z) :
    a*z*v/2 ≤ d := by
  nlinarith [mul_le_mul_of_nonneg_right hz hv]

theorem absorb (u x y a : ℝ) (hu : x≤a*u+y*x) (hy : y≤1/2)
    (hx : 0≤x) : x≤2*a*u := by
  nlinarith [mul_le_mul_of_nonneg_right hy hx]

#print axioms odds_factor
#print axioms determinant_minor
#print axioms rank_two_wedge
#print axioms odds_to_covariance
#print axioms occupation_budget
#print axioms lost_rank
#print axioms mixture_rank
#print axioms surviving_interval
#print axioms outside_cutoff
#print axioms spectator_bound
#print axioms radial_polar_test
#print axioms deficit
#print axioms strength
#print axioms witness_bound
#print axioms spectral_weight
#print axioms positive_mass
#print axioms sign_test
#print axioms pinching
#print axioms vacuum_loss
#print axioms occupancy
#print axioms double_count
#print axioms outside_mean
#print axioms exponent_balance
#print axioms strict_margin
#print axioms absorb

end MeasuredModes
