import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Finite identities for Implicit-Count.tex. No formal proof of the
spectral asymptotics, differential estimates or variational inputs. -/
namespace ImplicitCount

open Finset

theorem cumulative_increment (m n : ℤ) (x y : ℝ)
    (hm : (m : ℝ) ≤ x+1/2) (hm' : x+1/2 < m+1)
    (hn : (n : ℝ) ≤ y+1/2) (hn' : y+1/2 < n+1)
    (hxy : x ≤ y) (hs : y ≤ x+1) :
    m ≤ n ∧ n ≤ m+1 := by
  have h₁ : (m : ℝ) < n+1 := by linarith
  have h₂ : (n : ℝ) < m+2 := by linarith
  have h₃ : m < n+1 := by exact_mod_cast h₁
  have h₄ : n < m+2 := by exact_mod_cast h₂
  omega

theorem quantile_discrepancy (x y z : ℝ) (h : |x-y| ≤ 1/2)
    (hk : |y-z| ≤ 1) : |x-z| ≤ 3/2 := by
  rw [show x-z=(x-y)+(y-z) by ring]
  exact (abs_add_le _ _).trans (by linarith)

theorem last_node (c n m : ℝ) (hn : 0 < n) (h : 1/2 ≤ c*m/n) :
    n ≤ 2*c*m := by
  have := (le_div_iff₀ hn).mp h
  nlinarith

theorem interval_spacing (a x y : ℝ)
    (ha : 0 ≤ a) (hx : 0 < x) (hy : x ≤ y) :
    a*(y-x)/y^3 ≤ a/x^2-a/y^2 := by
  have hy' : 0 < y := lt_of_lt_of_le hx hy
  have he : a/x^2-a/y^2-a*(y-x)/y^3 =
      a*(y-x)*(y^2+x*y-x^2)/(x^2*y^3) := by field_simp; ring
  apply sub_nonneg.mp
  rw [he]
  apply div_nonneg
  · exact mul_nonneg (mul_nonneg ha (sub_nonneg.mpr hy)) (by nlinarith)
  · exact (mul_pos (pow_pos hx 2) (pow_pos hy' 3)).le

theorem truncation_order : (2 : ℤ) - 10/2 < 0 := by norm_num

theorem weighted_bound (s t b : ℝ)
    (hb : 0 < b) (ht : t ≤ b) (hs : 0 ≤ s) (h : 1 ≤ s*t) :
    1/b ≤ s := by
  apply (div_le_iff₀ hb).mpr
  exact h.trans (mul_le_mul_of_nonneg_left ht hs)

theorem scaled_derivative (a x y l : ℝ) :
    -2*l-2+(l+2+a*x)-a*y = -l+a*(x-y) := by ring

theorem angular_cancellation (a x h : ℝ) (ha : a ≠ 0) :
    1+a-x+a*((x+1)/a-1+h) = 2+a*h := by
  field_simp
  ring

theorem angular_identity (a h u r : ℝ) (ha : a ≠ 0) :
    r+2+a*u-a*(u-h/a)=r+2+h := by field_simp; ring

theorem ladder_product (l : ℕ) :
    (2*l+3).factorial = (2*l+3)*(2*l+2)*(2*l+1).factorial := by
  rw [Nat.factorial_succ, Nat.factorial_succ]
  ring

theorem small_weight :
    (15/2 : ℝ) + 1/2 - 40 = -32 := by norm_num

theorem scaled_nodes :
    (10 : ℤ)-2*40 = -70 := by norm_num

theorem square_difference (i j : ℕ) (hi : i ≤ j) :
    j^2-i^2=(j-i)*(j+i) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hi
  rw [Nat.add_sub_cancel_left]
  apply Nat.sub_eq_of_eq_add
  ring

theorem factorial_bound (i n : ℕ) :
    n.factorial*(n+2*i).factorial ≥ (n+i).factorial^2 := by
  induction i with
  | zero => simp [sq]
  | succ i ih =>
    rw [show n+2*(i+1) = n+2*i+1+1 by omega, Nat.factorial_succ, Nat.factorial_succ,
        show n+(i+1)=n+i+1 by omega, Nat.factorial_succ, mul_pow]
    have h : (n+i+1)^2 ≤ (n+2*i+2)*(n+2*i+1) := by
      rw [sq]
      exact Nat.mul_le_mul (by omega) (by omega)
    calc
      _ ≤ (n+2*i+2)*(n+2*i+1)*(n.factorial*(n+2*i).factorial) :=
        Nat.mul_le_mul h ih
      _ = _ := by ring

theorem near_square_ratio (a b : ℝ) (hb : 0 < b) (h : a ≤ b) :
    2*a/b ≤ 2 := by
  apply (div_le_iff₀ hb).mpr
  linarith

theorem mesh_count (d w a b : ℝ) :
    d*(2*w*a+1)*b = 2*d*w*a*b+d*b := by ring

theorem contact_order (c k l : ℝ)
    (h : c*k < 1/16) (hk : 0 < k) (hk' : k < 1/16) (hl : l < k/16) :
    4*l/3-3*k/2 < -k ∧ -1/2+3*l/2+c*k < -k := by
  constructor <;> linarith

theorem packet_error :
    (15/1000 : ℝ)-1/4+2/32 < 0 ∧ (11/1000 : ℝ)-1 < 0 := by norm_num

theorem cutoff_cost :
    (-1/2 : ℝ)+9/(2*1000) < 0 := by norm_num

theorem rank_budget : (4 : ℤ)-80+2*4 < 0 := by norm_num

theorem maximum_volume (x y : ℝ) :
    x + max (y-x) 0 = max x y := by
  rcases le_total x y with h|h
  · rw [max_eq_left (by linarith : 0 ≤ y-x), max_eq_right h]; ring
  · rw [max_eq_right (by linarith : y-x ≤ 0), max_eq_left h]; ring

theorem logarithmic_shift (u : ℝ) :
    3/2*(2/3*u)=u := by ring

theorem implicit_second (b : ℝ) :
    2*(b*(b-2)/4)+2*(b/2)-b*(b/2)=0 := by ring

theorem volume_second (b : ℝ) :
    3*(b*(b-2)/4)+3*(b/2)^2=3*(b^2-b)/2 := by ring

theorem critical_centre (h h₂ : ℝ) :
    3*((h₂-h)/2-h^2/4)+3*(h/2)^2=3*(h₂-h)/2 := by ring

theorem edge_radius (e : ℝ) : e*(e/2)^3/3-(e/2)^4/2=e^4/96 := by ring

theorem right_constant (g a p r : ℝ) :
    32*p*r^3*(3*(g-a))=96*p*r^3*(g-a) := by ring

end ImplicitCount
#print axioms ImplicitCount.cumulative_increment
#print axioms ImplicitCount.quantile_discrepancy
#print axioms ImplicitCount.last_node
#print axioms ImplicitCount.interval_spacing
#print axioms ImplicitCount.truncation_order
#print axioms ImplicitCount.weighted_bound
#print axioms ImplicitCount.scaled_derivative
#print axioms ImplicitCount.angular_cancellation
#print axioms ImplicitCount.angular_identity
#print axioms ImplicitCount.ladder_product
#print axioms ImplicitCount.small_weight
#print axioms ImplicitCount.scaled_nodes
#print axioms ImplicitCount.square_difference
#print axioms ImplicitCount.factorial_bound
#print axioms ImplicitCount.near_square_ratio
#print axioms ImplicitCount.mesh_count
#print axioms ImplicitCount.contact_order
#print axioms ImplicitCount.packet_error
#print axioms ImplicitCount.cutoff_cost
#print axioms ImplicitCount.rank_budget
#print axioms ImplicitCount.maximum_volume
#print axioms ImplicitCount.logarithmic_shift
#print axioms ImplicitCount.implicit_second
#print axioms ImplicitCount.volume_second
#print axioms ImplicitCount.critical_centre
#print axioms ImplicitCount.edge_radius
#print axioms ImplicitCount.right_constant
