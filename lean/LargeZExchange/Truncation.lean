import LargeZExchange.Rounding
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Topology.Algebra.InfiniteSum.NatInt
import Mathlib.Topology.Sequences

/-!
Countably many orbitals, S §3. A truncated distribution lives on finite
subsets of ℕ. A uniform tail bound prevents loss of probability in a limit.
-/

noncomputable section
namespace LargeZExchange.Rounding
open Finset Filter
open scoped Topology

abbrev Weights := Finset ℕ → ℝ

/-- Partial sums only, so each constraint is closed for coordinatewise convergence. -/
def Upper (p f : Weights) (c : ℝ) := ∀ F : Finset (Finset ℕ), ∑ T ∈ F, p T * f T ≤ c

structure Approx (Z : ℕ) (x : ℕ → ℝ) (n : ℕ) (p : Weights) : Prop where
  box : ∀ T, p T ∈ Set.Icc (0:ℝ) 1
  size : ∀ T : Finset ℕ, T.card ≠ Z → p T = 0
  mass : ∀ F : Finset (Finset ℕ), ∑ T ∈ F, p T ≤ 1
  present : ∀ i < n, Upper p (fun T => bit T i) (x i)
  absent : ∀ i < n, Upper p (fun T => 1 - bit T i) (1 - x i)
  pair : ∀ i < n, ∀ j < n, i ≠ j → Upper p (fun T => bit T i * bit T j) (x i * x j)
  tight : ∀ k ≤ n, (∑ i ∈ range k, x i) + 1 - Z ≤ ∑ T ∈ (range k).powerset, p T

theorem bit_bounds (T : Finset ℕ) (i : ℕ) : 0 ≤ bit T i ∧ bit T i ≤ 1 := by
  unfold bit
  split <;> norm_num

section
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def project (e : ι ↪ ℕ) (p : Finset ι → ℝ) (T : Finset ℕ) :=
  ∑ S, if S.map e = T then p S else 0

omit [DecidableEq ι] in
theorem project_sum (e : ι ↪ ℕ) (p : Finset ι → ℝ) (F : Finset (Finset ℕ)) (f : Weights) :
    ∑ T ∈ F, project e p T * f T =
    ∑ S, if S.map e ∈ F then p S * f (S.map e) else 0 := by
  simp only [project, sum_mul, ite_mul, zero_mul]
  rw [sum_comm]
  exact sum_congr rfl (fun S _ => sum_ite_eq F (S.map e) (fun T => p S * f T))

theorem projected_upper {Z : ℕ} {y : ι → ℝ} {p : Finset ι → ℝ}
    (h : Law Z y p) (e : ι ↪ ℕ) (f : Weights) (hf : ∀ T, 0 ≤ f T) :
    Upper (project e p) f (expect p fun S => f (S.map e)) := by
  intro F
  rw [project_sum]
  apply sum_le_sum
  intro S _
  split
  · exact le_rfl
  · exact mul_nonneg (h.nonneg _) (hf _)

private theorem counts (T : Finset ℕ) (k : ℕ) :
    (∑ i ∈ range k, bit T i) + 1 - T.card ≤
      if T ∈ (range k).powerset then (1:ℝ) else 0 := by
  have h : (∑ i ∈ range k, bit T i) = ((range k ∩ T).card : ℝ) := by
    simp [bit, sum_ite_mem]
  simp only [h, mem_powerset]
  split
  · rename_i hs
    rw [inter_eq_right.mpr hs]
    linarith
  · rename_i hs
    have hl : (range k ∩ T).card < T.card :=
      card_lt_card ((ssubset_iff_subset_ne).mpr ⟨inter_subset_right,
        fun hh => hs (inter_eq_right.mp hh)⟩)
    have : ((range k ∩ T).card : ℝ) + 1 ≤ T.card := by exact_mod_cast hl
    linarith

theorem projected_tight {Z : ℕ} {y : ι → ℝ} {p : Finset ι → ℝ}
    (h : Law Z y p) (e : ι ↪ ℕ) (k : ℕ) :
    (∑ i ∈ range k, expect p (fun S => bit (S.map e) i)) + 1 - Z ≤
      ∑ T ∈ (range k).powerset, project e p T := by
  have hsum : ∑ T ∈ (range k).powerset, project e p T =
      ∑ S, if S.map e ∈ (range k).powerset then p S else 0 := by
    simpa using project_sum e p (range k).powerset (fun _ => 1)
  rw [hsum]
  calc
    _ = ∑ S, p S * ((∑ i ∈ range k, bit (S.map e) i) + 1 - Z) := by
      simp only [expect, mul_sub, mul_add, mul_one, mul_sum, sum_sub_distrib, sum_add_distrib]
      rw [sum_comm, h.total, ← sum_mul, h.total, one_mul]
    _ ≤ _ := by
      apply sum_le_sum
      intro S _
      by_cases hs : S.card = Z
      · have hcnt := counts (S.map e) k
        rw [card_map, hs] at hcnt
        simpa only [mul_ite, mul_one, mul_zero] using
          mul_le_mul_of_nonneg_left hcnt (h.nonneg S)
      · simp [h.support S hs]

theorem approximate_of_law {Z n : ℕ} {y : ι → ℝ} {p : Finset ι → ℝ}
    (h : Law Z y p) (e : ι ↪ ℕ) (x : ℕ → ℝ) (he : ∀ i < n, ∃ k, e k = i ∧ y k = x i) :
    Approx Z x n (project e p) := by
  have hm (F : Finset (Finset ℕ)) : ∑ T ∈ F, project e p T ≤ 1 := by
    simpa [expect, h.total] using projected_upper h e (fun _ => 1) (by simp) F
  have hmean (i : ℕ) (hi : i < n) : expect p (fun S => bit (S.map e) i) = x i := by
    obtain ⟨k, hk, hy⟩ := he i hi
    rw [← hy, ← h.mean, ← hk]
    simp only [bit, Finset.mem_map']
  constructor
  · intro T
    constructor
    · exact sum_nonneg (fun S _ => by split; exact h.nonneg _; exact le_rfl)
    · simpa using hm {T}
  · intro T hT
    apply sum_eq_zero
    intro S _
    split
    · rename_i hh
      apply h.support
      rwa [← card_map e (s := S), hh]
    · rfl
  · exact hm
  · intro i hi
    rw [← hmean i hi]
    exact projected_upper h e _ (fun T => (bit_bounds T i).1)
  · intro i hi
    have hh := projected_upper h e (fun T => 1 - bit T i)
      (fun T => sub_nonneg.mpr (bit_bounds T i).2)
    have hx : expect p (fun S => 1 - bit (S.map e) i) = 1 - x i := by
      rw [← hmean i hi]
      simp only [expect, mul_sub, mul_one, sum_sub_distrib, h.total]
    rwa [hx] at hh
  · intro i hi j hj hij F
    refine (projected_upper h e (fun T => bit T i * bit T j)
      (fun T => mul_nonneg (bit_bounds T i).1 (bit_bounds T j).1) F).trans ?_
    obtain ⟨a, ha, hya⟩ := he i hi
    obtain ⟨b, hb, hyb⟩ := he j hj
    have hab : a ≠ b := fun hab => hij (ha.symm.trans ((congrArg e hab).trans hb))
    rw [← hya, ← hyb, ← ha, ← hb]
    simpa only [bit, Finset.mem_map'] using h.pair a b hab
  · intro k hk
    have ht := projected_tight h e k
    rwa [sum_congr (s₂ := range k) (g := x) rfl (fun i hi => hmean i
      (lt_of_lt_of_le (mem_range.mp hi) hk))] at ht

end

/-- Replace the tail by a single dummy coordinate m, retaining all data below n. -/
theorem truncation {Z : ℕ} {x : ℕ → ℝ} (hx : Box x) (ht : HasSum x (Z : ℝ)) (n : ℕ) :
    ∃ p, Approx Z x n p := by
  obtain ⟨m, hmn, htail⟩ := ((eventually_ge_atTop n).and
    (ht.tendsto_sum_nat.eventually (lt_mem_nhds (by linarith : (Z:ℝ)-1 < Z)))).exists
  let t := (Z : ℝ) - ∑ i ∈ range m, x i
  have ht₀ : 0 ≤ t := by
    apply sub_nonneg.mpr
    rw [← ht.tsum_eq]
    exact ht.summable.sum_le_tsum _ (fun i _ => (hx i).1)
  have ht₁ : t ≤ 1 := by
    change (Z:ℝ)-1 < ∑ i ∈ range m, x i at htail
    unfold t
    linarith
  let f (i : ℕ) := if i = m then t else x i
  let A := range (m+1)
  let e : ↥A ↪ ℕ := Function.Embedding.subtype (· ∈ A)
  let y (k : ↥A) := f k.val
  have hbox : Box y := by
    intro k
    unfold y f
    split
    · exact ⟨ht₀, ht₁⟩
    · exact hx _
  have hy : ∑ k, y k = (Z:ℝ) := by
    have hpre : ∑ i ∈ range m, f i = ∑ i ∈ range m, x i :=
      sum_congr rfl (fun i hi => if_neg (mem_range.mp hi).ne)
    rw [show ∑ k, y k = ∑ i ∈ A, f i from sum_coe_sort A f]
    unfold A
    rw [sum_range_succ, hpre]
    simp [f, t]
  obtain ⟨p, hp⟩ := fixed_number hbox hy
  refine ⟨_, approximate_of_law hp e x ?_⟩
  intro i hi
  have hil : i < m := lt_of_lt_of_le hi hmn
  exact ⟨⟨i, mem_range.mpr (Nat.lt_succ_of_lt hil)⟩, rfl, if_neg hil.ne⟩

end LargeZExchange.Rounding
