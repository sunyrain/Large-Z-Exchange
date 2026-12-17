import LargeZExchange.Contact

/-! The inverse of the minimum curve. We take the contact recurrence
and the variance increments as the input of the scalar reconstruction.
Indices in this module start at zero, so s i denotes s_(i+1). -/

noncomputable section
namespace LargeZExchange.Inverse
open Finset

structure Ladder where
  s : ℕ → ℝ
  pos : ∀ i, 0 < s i

namespace Ladder

def reciprocal (a : Ladder) (n : ℕ) := ∑ i ∈ range n, 1/a.s i

def step (a : Ladder) (n : ℕ) := 1/4+a.s n/2*a.reciprocal n

def width (a : Ladder) (j : ℕ) := a.step (2*j)+a.step (2*j+1)

def curvature (a : Ladder) (j : ℕ) := (a.s (2*j)+a.s (2*j+1))/a.width j

theorem reciprocal_add (a : Ladder) (n : ℕ) :
    a.reciprocal (n+1) = a.reciprocal n + 1/a.s n := by
  rw [reciprocal, sum_range_succ, ← reciprocal]

theorem reciprocal_nonneg (a : Ladder) (n : ℕ) : 0 ≤ a.reciprocal n :=
  sum_nonneg fun i _ => (one_div_pos.mpr (a.pos i)).le

theorem step_pos (a : Ladder) (n : ℕ) : 0 < a.step n :=
  add_pos_of_pos_of_nonneg (by norm_num)
    (mul_nonneg (div_nonneg (a.pos n).le (by norm_num)) (a.reciprocal_nonneg n))

theorem width_pos (a : Ladder) (j : ℕ) : 0 < a.width j :=
  add_pos (a.step_pos _) (a.step_pos _)

theorem curvature_pos (a : Ladder) (j : ℕ) : 0 < a.curvature j :=
  div_pos (add_pos (a.pos _) (a.pos _)) (a.width_pos j)

theorem pair_sum (a : Ladder) (j : ℕ) :
    a.curvature j*a.width j = a.s (2*j)+a.s (2*j+1) :=
  div_mul_cancel₀ _ (a.width_pos j).ne'

theorem pair_identity (a : Ladder) (j : ℕ) :
    2/a.curvature j = a.reciprocal (2*j+1) := by
  have h := a.width_pos j
  have p := a.pos (2*j)
  have q := a.pos (2*j+1)
  rw [curvature, div_div_eq_mul_div, div_eq_iff (add_pos p q).ne',
    width, step, step, reciprocal_add]
  field_simp
  ring

theorem odd_reconstruction (a : Ladder) (j : ℕ) :
    1/(2/a.curvature j-a.reciprocal (2*j)) = a.s (2*j) := by
  rw [pair_identity, reciprocal_add, add_sub_cancel_left, one_div_one_div]

theorem strict_drop (a : Ladder) (j : ℕ) :
    a.curvature (j+1) < a.curvature j := by
  have hp := a.curvature_pos j
  have hq := a.curvature_pos (j+1)
  have h : 2/a.curvature j < 2/a.curvature (j+1) := by
    rw [pair_identity, pair_identity, show 2*(j+1)+1 = 2*j+1+1+1 by omega,
        reciprocal_add (n := 2*j+1+1), reciprocal_add (n := 2*j+1)]
    linarith [one_div_pos.mpr (a.pos (2*j+1)), one_div_pos.mpr (a.pos (2*j+1+1))]
  rw [div_lt_div_iff₀ hp hq] at h
  linarith

theorem determines_prefix (a b : Ladder) (k : ℕ)
    (hl : ∀ j < k, a.width j = b.width j)
    (hc : ∀ j < k, a.curvature j = b.curvature j) :
    ∀ i < 2*k, a.s i = b.s i := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hi := ih (fun j hj => hl j (by omega)) (fun j hj => hc j (by omega))
    have he : a.reciprocal (2*k) = b.reciprocal (2*k) := by
      apply sum_congr rfl
      intro i h
      rw [hi i (mem_range.mp h)]
    have ho : a.s (2*k) = b.s (2*k) := by
      rw [← a.odd_reconstruction k, ← b.odd_reconstruction k, hc k (by omega), he]
    have h₂ := a.pair_sum k
    rw [hl k (by omega), hc k (by omega), ho, pair_sum] at h₂
    intro i h
    rcases lt_trichotomy i (2*k) with h'|h'|h'
    · exact hi i h'
    · exact h' ▸ ho
    rw [show i = 2*k+1 by omega]
    exact (add_left_cancel h₂).symm

end Ladder

def shift (p : ℕ → ℝ) (i : ℕ) := if i = 0 then 0 else p (i-1)

def recurrenceStep (r : ℝ) (p q : ℕ → ℝ) (i : ℕ) :=
  (1+r)*(q i+shift q i)/2-r*shift p i

structure Intervals extends Ladder where
  p : ℕ → ℕ → ℝ
  D : ℕ → ℝ
  base : p 0 = fun i => if i = 0 then 1 else 0
  first : p 1 = fun i => if i ≤ 1 then 1/2 else 0
  recurrence : ∀ n, p (n+2) = recurrenceStep (s (n+1)/s n) (p n) (p (n+1))
  endpoint : ∀ n, 0 < p n n
  potential : ∀ n, ∑ i ∈ range (n+1), p n i*D i = ∑ i ∈ range n, s i

namespace Intervals
variable (a b : Intervals) {m : ℕ}

theorem p_unique (hs : ∀ i < m, a.s i = b.s i) :
    ∀ n ≤ m, a.p n = b.p n := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    match n with
    | 0 => rw [a.base,b.base]
    | 1 => rw [a.first,b.first]
    | n+2 =>
      rw [a.recurrence, b.recurrence, hs (n+1) (by omega), hs n (by omega),
        ih n (by omega) (by omega), ih (n+1) (by omega) (by omega)]

theorem loss_unique (hs : ∀ i < m, a.s i = b.s i) :
    ∀ n ≤ m, a.D n = b.D n := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    have hp := p_unique a b hs n hn
    have hd : ∑ i ∈ range n, a.s i = ∑ i ∈ range n, b.s i :=
      sum_congr rfl fun i hi => hs i (lt_of_lt_of_le (mem_range.mp hi) hn)
    have hl : ∑ i ∈ range n, b.p n i*a.D i = ∑ i ∈ range n, b.p n i*b.D i := by
      refine sum_congr rfl fun i hi => ?_
      rw [ih i (mem_range.mp hi) (le_trans (mem_range.mp hi).le hn)]
    rw [← a.potential n, ← b.potential n, hp, sum_range_succ, sum_range_succ, hl] at hd
    exact mul_left_cancel₀ (b.endpoint n).ne' (add_left_cancel hd)

theorem finite_inverse (k : ℕ)
    (hl : ∀ j < k, a.width j = b.width j)
    (hc : ∀ j < k, a.curvature j = b.curvature j) :
    ∀ i ≤ 2*k, a.D i = b.D i :=
  loss_unique a b (Ladder.determines_prefix a.toLadder b.toLadder k hl hc)

end Intervals
end LargeZExchange.Inverse
