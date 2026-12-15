import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.Powerset
import Mathlib.Algebra.BigOperators.Field

/-! Section S §3. The elementary transfer at fixed occupancy. -/

noncomputable section
namespace LargeZExchange.Rounding
open Finset
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def bit (S : Finset ι) (k : ι) : ℝ := if k ∈ S then 1 else 0

def Box (x : ι → ℝ) := ∀ k, 0 ≤ x k ∧ x k ≤ 1

def fractional (x : ι → ℝ) : Finset ι := univ.filter fun k => 0 < x k ∧ x k < 1

def full (x : ι → ℝ) : Finset ι := univ.filter fun k => x k = 1

def direction (i j k : ι) : ℝ :=
  (if k = i then 1 else 0) - (if k = j then 1 else 0)

def shift (x : ι → ℝ) (i j : ι) (u : ℝ) (k : ι) := x k + u * direction i j k

omit [DecidableEq ι] in
@[simp] theorem mem_fractional {x : ι → ℝ} {k : ι} :
    k ∈ fractional x ↔ 0 < x k ∧ x k < 1 := by simp [fractional]

theorem sum_bits (S : Finset ι) : ∑ k, bit S k = (S.card : ℝ) := by
  simp [bit]

theorem integral_bit {x : ι → ℝ} (hx : Box x) {k : ι} (hk : k ∉ fractional x) :
    bit (full x) k = x k := by
  simp only [bit, full, mem_filter, mem_univ, true_and]
  split
  · exact Eq.symm ‹x k = 1›
  · by_contra h
    exact hk (mem_fractional.mpr ⟨lt_of_le_of_ne (hx k).1 h,
      lt_of_le_of_ne (hx k).2 ‹x k ≠ 1›⟩)

/-- An integer total rules out a unique fractional coordinate. -/
theorem second_fraction {Z : ℕ} {x : ι → ℝ} (hx : Box x) (ht : ∑ k, x k = (Z : ℝ))
    {i : ι} (hi : i ∈ fractional x) : ∃ j ∈ fractional x, i ≠ j := by
  by_contra h
  push_neg at h
  obtain ⟨h₀, h₁⟩ := mem_fractional.mp hi
  have he (k : ι) : x k = bit (full x) k + if k = i then x i else 0 := by
    by_cases hk : k = i
    · subst k
      simp [bit, full, h₁.ne]
    · have hn : k ∉ fractional x := fun hmem => hk (h k hmem).symm
      rw [if_neg hk, add_zero, integral_bit hx hn]
  have hs := sum_congr (s₁ := univ) rfl (fun k _ => he k)
  rw [ht, sum_add_distrib, sum_bits] at hs
  simp only [sum_ite_eq', mem_univ, if_true] at hs
  have hlt : (full x).card < Z := Nat.cast_lt (α := ℝ) |>.mp (by linarith)
  have hle : ((full x).card : ℝ) + 1 ≤ (Z : ℝ) := by exact_mod_cast hlt
  linarith

theorem shift_total (x : ι → ℝ) (i j : ι) (u : ℝ) :
    ∑ k, shift x i j u k = ∑ k, x k := by
  simp [shift, sum_add_distrib, ← mul_sum, direction, sum_sub_distrib]

omit [Fintype ι] in
theorem shift_i (x : ι → ℝ) {i j : ι} (h : i ≠ j) (u : ℝ) :
    shift x i j u i = x i + u := by simp [shift, direction, h]

omit [Fintype ι] in
theorem shift_j (x : ι → ℝ) {i j : ι} (h : i ≠ j) (u : ℝ) :
    shift x i j u j = x j - u := by simp [shift, direction, h.symm, sub_eq_add_neg]

omit [Fintype ι] in
theorem shift_other (x : ι → ℝ) {i j k : ι} (hi : k ≠ i) (hj : k ≠ j) (u : ℝ) :
    shift x i j u k = x k := by simp [shift, direction, hi, hj]

omit [Fintype ι] in
theorem shift_box {x : ι → ℝ} (hx : Box x) {i j : ι} (h : i ≠ j) {u : ℝ}
    (hi : 0 ≤ x i + u ∧ x i + u ≤ 1) (hj : 0 ≤ x j - u ∧ x j - u ≤ 1) :
    Box (shift x i j u) := by
  intro k
  by_cases hki : k = i
  · rwa [hki, shift_i x h]
  by_cases hkj : k = j
  · rwa [hkj, shift_j x h]
  rw [shift_other x hki hkj]
  exact hx k

theorem shift_progress {x : ι → ℝ} {i j : ι} (hi : i ∈ fractional x)
    (hj : j ∈ fractional x) {u : ℝ}
    (he : i ∉ fractional (shift x i j u) ∨ j ∉ fractional (shift x i j u)) :
    (fractional (shift x i j u)).card < (fractional x).card := by
  have hsub : fractional (shift x i j u) ⊆ fractional x := by
    intro k hk
    by_cases hki : k = i
    · exact hki.symm ▸ hi
    by_cases hkj : k = j
    · exact hkj.symm ▸ hj
    rw [mem_fractional, shift_other x hki hkj] at hk
    exact mem_fractional.mpr hk
  apply card_lt_card
  rw [ssubset_iff_of_subset hsub]
  exact he.elim (fun h => ⟨i, hi, h⟩) (fun h => ⟨j, hj, h⟩)

/-- Each of the two extreme displacements is feasible and strictly reduces
the number of fractional orbitals. -/
theorem endpoints {x : ι → ℝ} (hx : Box x) {i j : ι}
    (hi : i ∈ fractional x) (hj : j ∈ fractional x) (h : i ≠ j) :
    ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ Box (shift x i j a) ∧ Box (shift x i j (-b)) ∧
      (fractional (shift x i j a)).card < (fractional x).card ∧
      (fractional (shift x i j (-b))).card < (fractional x).card := by
  obtain ⟨hi₀, hi₁⟩ := mem_fractional.mp hi
  obtain ⟨hj₀, hj₁⟩ := mem_fractional.mp hj
  let a := min (1 - x i) (x j)
  let b := min (x i) (1 - x j)
  have ha : 0 < a := lt_min (by linarith) hj₀
  have hb : 0 < b := lt_min hi₀ (by linarith)
  have ha₁ : a ≤ 1 - x i := min_le_left _ _
  have ha₂ : a ≤ x j := min_le_right _ _
  have hb₁ : b ≤ x i := min_le_left _ _
  have hb₂ : b ≤ 1 - x j := min_le_right _ _
  refine ⟨a, b, ha, hb, shift_box hx h ?_ ?_, shift_box hx h ?_ ?_,
    shift_progress hi hj ?_, shift_progress hi hj ?_⟩
  · constructor <;> linarith
  · constructor <;> linarith
  · constructor <;> linarith
  · constructor <;> linarith
  · rw [mem_fractional, mem_fractional, shift_i x h, shift_j x h]
    rcases show a = 1 - x i ∨ a = x j from min_choice _ _ with he | he
    · left; intro hh; linarith
    · right; intro hh; linarith
  · rw [mem_fractional, mem_fractional, shift_i x h, shift_j x h]
    rcases show b = x i ∨ b = 1 - x j from min_choice _ _ with he | he
    · left; intro hh; linarith
    · right; intro hh; linarith

end LargeZExchange.Rounding
