import Mathlib.Data.Real.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Selected finite algebra in Fock-Response.tex. The operator estimates,
spectral inputs and continuum passage are outside this supplement. -/
namespace FockResponse

open Finset

/-- Inclusion-exclusion on the spectator count. Here j = k + d and
the intermediate n = k + i, so this is the sign in the other order of
the two inverse transforms. -/
theorem spectator_inversion (k d : ℕ) :
    (∑ i ∈ range (d+1), (-1 : ℤ)^i *
      ((k+d).choose (k+i) * (k+i).choose k : ℕ)) =
        if d = 0 then 1 else 0 := by
  calc
    _ = ((k+d).choose k : ℤ) *
        ∑ i ∈ range (d+1), ((-1)^i * d.choose i : ℤ) := by
      rw [mul_sum]
      refine sum_congr rfl fun i hi => ?_
      have he := mem_range.mp hi
      rw [Nat.choose_mul (by omega : k+i ≤ k+d) (by omega : k ≤ k+i),
          Nat.add_sub_cancel_left, Nat.add_sub_cancel_left, Nat.cast_mul]
      ring
    _ = _ := by
      rw [Int.alternating_sum_range_choose]
      split
      · subst d
        simp
      · ring

/-- Using the index i = j - n gives the sign in the density inversion. -/
theorem reverse_inversion (k d : ℕ) :
    (∑ i ∈ range (d+1), (-1 : ℤ)^i *
      ((k+d).choose (k+(d-i)) * (k+(d-i)).choose k : ℕ)) =
        if d = 0 then 1 else 0 := by
  rw [← spectator_inversion k d]
  refine sum_congr rfl fun i hi => ?_
  have he := mem_range.mp hi
  rw [Nat.choose_mul (by omega : k+(d-i) ≤ k+d) (by omega : k ≤ k+(d-i)),
      Nat.choose_mul (by omega : k+i ≤ k+d) (by omega : k ≤ k+i)]
  simp only [Nat.add_sub_cancel_left, Nat.choose_symm (by omega : i ≤ d)]

section CAR
variable {A : Type*} [Ring A]

def bracket (x p : A) := x*p+p*x

theorem move_two (x y q : A) (h : x*bracket y q = bracket y q*x) :
    x*y*q = bracket y q*x - bracket x q*y + q*x*y := by
  rw [← h]
  unfold bracket
  noncomm_ring

theorem move_three (x y z p : A)
    (hz : x*y*bracket z p = bracket z p*x*y)
    (hy : x*bracket y p = bracket y p*x) :
    x*y*z*p = bracket z p*x*y - bracket y p*x*z +
      bracket x p*y*z - p*x*y*z := by
  rw [← hz, ← hy]
  unfold bracket
  noncomm_ring

/-- Three hole fields pass through two modulated removals. Every
summand on the right ends in a hole. -/
theorem surviving_hole (x y z p q : A)
    (hpz : x*y*bracket z p = bracket z p*x*y)
    (hpy : x*bracket y p = bracket y p*x)
    (hqz : x*y*bracket z q = bracket z q*x*y)
    (hxy : x*bracket y q = bracket y q*x)
    (hxz : x*bracket z q = bracket z q*x)
    (hyz : y*bracket z q = bracket z q*y) :
    x*y*z*p*q =
      bracket z p*(bracket y q*x - bracket x q*y + q*x*y)
      - bracket y p*(bracket z q*x - bracket x q*z + q*x*z)
      + bracket x p*(bracket z q*y - bracket y q*z + q*y*z)
      - p*(bracket z q*x*y - bracket y q*x*z + bracket x q*y*z - q*x*y*z) := by
  rw [move_three x y z p hpz hpy, ← move_two x y q hxy,
      ← move_two x z q hxz, ← move_two y z q hyz, ← move_three x y z q hqz hxy]
  noncomm_ring

/-- Single commutators go to the left, leaving only pair brackets. -/
theorem product_commutator (w x y z : A) :
    w*(x*y*z)-(x*y*z)*w =
       (w*x-x*w)*y*z - (w*y-y*w)*x*z + (w*z-z*w)*x*y
       + bracket x (w*y-y*w)*z + x*bracket y (w*z-z*w)
       - bracket x (w*z-z*w)*y := by
  unfold bracket
  noncomm_ring

end CAR

def power (a : ℕ) := if a = 0 then 0 else if a = 1 then 2 else if a = 2 then 4 else 5

theorem mixed_power (i j : ℕ) (hi : 0 < i) (hj : 0 < j) (h : 6 ≤ i+j) :
    7 ≤ power i + power j := by
  unfold power
  split_ifs <;> omega

theorem block_even (m n k l : ℕ) (charge : m+k = n+l) :
    m+n+k+l = 2*(m+k) := by omega

theorem no_empty_remainder (m n k l : ℕ) (charge : m+k = n+l)
    (holes : k+l ≤ 3) (degree : 8 ≤ m+n+k+l) :
    0 < m+l ∧ 0 < n+k := by omega

theorem remainder_power (m n k l : ℕ) (charge : m+k = n+l)
    (holes : k+l ≤ 3) (degree : 8 ≤ m+n+k+l) :
    7 ≤ power (m+l) + power (n+k) := by
  have h := no_empty_remainder m n k l charge holes degree
  exact mixed_power _ _ h.1 h.2 (by omega)

theorem only_pure_six (m n k l : ℕ) (charge : m+k = n+l)
    (holes : k+l ≤ 3) (degree : 6 ≤ m+n+k+l) (pure : m+l = 0 ∨ n+k = 0) :
    (m = 0 ∧ l = 0 ∧ n = 3 ∧ k = 3) ∨
    (n = 0 ∧ k = 0 ∧ m = 3 ∧ l = 3) := by omega

theorem shifted_block (a c k l r : ℕ) (charge : a+k = c+l)
    (degree : a+c+k+l = 6) (hm : 0 < a+l) (hn : 0 < c+k) :
    (a+r)+k = (c+r)+l ∧
    7 ≤ power (a+r+l) + power (c+r+k) := by
  exact ⟨by omega, mixed_power _ _ (by omega) (by omega) (by omega)⟩

theorem wick_coordinate (a b c d x y z t m : ℝ) :
    m - (a*d-b*c) - (a*t+x*d-b*z-y*c) =
      m - ((a+x)*(d+t)-(b+y)*(c+z)) + (x*t-y*z) := by ring

/-- Powers use h = Z^(-1/18). -/
theorem hole_pair_cost (h : ℝ) :
    h^18 * h^12 = h^21 * h^9 := by ring

theorem count_crossover (x y : ℝ) :
    (x^3)^2 * (y^3)^2 = ((x*y)^2)^3 := by ring

theorem small_count_power (h s : ℝ) (hs : s ≠ 0) :
    h^18*s^3*s^7*h^4/s^6 = h^22*s^4 := by
  field_simp

theorem initial_split (h : ℝ) (hh : h ≠ 0) :
    h^3 + (1/h^3)^2*h^12 = h^3+h^6 := by
  field_simp

theorem trace_inverse (x y L e : ℝ) (h : x ≤ L*y+e) (he : 2*e ≤ x) :
    x ≤ 2*L*y := by linarith

theorem absorb_quadratic (x c M e : ℝ) (hx : 0 ≤ x)
    (h : c*x ≤ e+M*x^2) (hs : 2*M*x ≤ c) : c*x ≤ 2*e := by
  nlinarith [mul_le_mul_of_nonneg_right hs hx]

theorem competitor_mean (mu L : ℝ) (h : 2*L ≤ mu)
    (hvar : (mu-L)^2 ≤ 2*mu) : mu ≤ 8 := by
  by_contra! hh
  nlinarith [mul_le_mul_of_nonneg_right h (by linarith : 0 ≤ mu),
    sq_nonneg (mu-2*L)]

/-- With one excitation on the opposing side the higher sector
contains at least one hole. -/
theorem mandatory_hole (m n k l : ℕ) (charge : m+k = n+l)
    (one : m+l = 1) (high : 3 ≤ n+k) : 1 ≤ k := by omega

/-- The mixed-sector argument needs at most two positive removals
per side, at least four slots in total, and the powers add to 7/6. -/
theorem thresholds (m n k l : ℕ) (charge : m+k = n+l)
    (holes : k+l ≤ 3) (degree : 6 ≤ m+n+k+l)
    (hm : 0 < m+l) (hn : 0 < n+k) :
    ∃ p q : ℕ, p ≤ m ∧ q ≤ n ∧ p ≤ 2 ∧ q ≤ 2 ∧
       p+l ≤ 3 ∧ q+k ≤ 3 ∧ 4 ≤ p+l+q+k ∧ 7 ≤ power (p+l)+power (q+k) := by
  by_cases h : m+l = 1
  · refine ⟨1-l,3-k,?_⟩
    unfold power
    split_ifs <;> omega
  by_cases g : n+k = 1
  · refine ⟨3-l,1-k,?_⟩
    unfold power
    split_ifs <;> omega
  refine ⟨2-l,2-k,?_⟩
  unfold power
  split_ifs <;> omega

/-- The norm of the one-particle residual dominates the absolute trace. -/
theorem vacuum_lower (t y : ℝ) (hy : |2-t| ≤ y) :
    2 ≤ |t-1| + y + 1 := by
  linarith [le_abs_self (t-1), le_abs_self (2-t)]

theorem vacuum_match : |(0 : ℝ)-1| + |2-0| + 1 = 4 := by norm_num

theorem vacuum_best : |(2 : ℝ)-1| + |2-2| + 1 = 2 := by norm_num

theorem two_spin_trace (a : ℝ) :
    -a + (a+a) - a = 0 ∧ (a+a) - 2*a = 0 := by constructor <;> ring

end FockResponse
#print axioms FockResponse.spectator_inversion
#print axioms FockResponse.reverse_inversion
#print axioms FockResponse.move_two
#print axioms FockResponse.move_three
#print axioms FockResponse.surviving_hole
#print axioms FockResponse.product_commutator
#print axioms FockResponse.mixed_power
#print axioms FockResponse.block_even
#print axioms FockResponse.no_empty_remainder
#print axioms FockResponse.remainder_power
#print axioms FockResponse.only_pure_six
#print axioms FockResponse.shifted_block
#print axioms FockResponse.wick_coordinate
#print axioms FockResponse.hole_pair_cost
#print axioms FockResponse.count_crossover
#print axioms FockResponse.small_count_power
#print axioms FockResponse.initial_split
#print axioms FockResponse.trace_inverse
#print axioms FockResponse.absorb_quadratic
#print axioms FockResponse.competitor_mean
#print axioms FockResponse.mandatory_hole
#print axioms FockResponse.thresholds
#print axioms FockResponse.vacuum_lower
#print axioms FockResponse.vacuum_match
#print axioms FockResponse.vacuum_best
#print axioms FockResponse.two_spin_trace
