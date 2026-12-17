import LargeZExchange.StrictLoss

/-! The cutoff energy T is strictly positive on differences with
vanishing zeroth and first moments. The proof uses finite summation
by parts twice and the angular integral, with no spectral assumption. -/

noncomputable section
namespace LargeZExchange.Shells
open Finset

def cost (k : ℤ) := triangular (fun i => loss i) k.natAbs

theorem cost_even (k : ℤ) : cost (-k) = cost k := by simp [cost]

theorem triangular_diff (d : ℕ → ℝ) (n : ℕ) :
    triangular d (n+1) - triangular d n = ∑ i ∈ range n, d (i+1) := by
  unfold triangular
  rw [sum_range_succ, Nat.cast_succ, sub_self, zero_mul, add_zero, ← sum_sub_distrib]
  exact sum_congr rfl fun i _ => by ring

theorem cost_succ (n : ℕ) :
    cost (↑(n+1:ℕ)+1) - 2*cost ↑(n+1:ℕ) + cost (↑(n+1:ℕ)-1) =
      loss ↑(n+1:ℕ) := by
  let d : ℕ → ℝ := fun i => loss i
  rw [← Nat.cast_succ, show (↑(n+1:ℕ):ℤ)-1 = n by omega]
  simp only [cost, Int.natAbs_natCast]
  have h := triangular_diff d (n+1)
  rw [sum_range_succ] at h
  change triangular d (n+1+1) - 2*triangular d (n+1) + triangular d n = d (n+1)
  linarith only [h, triangular_diff d n]

theorem cost_second (k : ℤ) :
    cost (k+1)-2*cost k+cost (k-1) = loss k := by
  cases k with
  | ofNat n =>
    cases n with
    | zero => simp [cost, triangular, loss_zero]
    | succ n => simpa using cost_succ n
  | negSucc n =>
    rw [Int.negSucc_eq, ← Nat.cast_succ, Int.cast_neg, loss_even, cost_even,
      show -(↑(n+1:ℕ):ℤ)+1 = -(↑(n+1:ℕ)-1) by omega,
      show -(↑(n+1:ℕ):ℤ)-1 = -(↑(n+1:ℕ)+1) by omega, cost_even, cost_even]
    push_cast
    have h := cost_succ n
    push_cast at h
    linarith

def cumulative (z : ℕ → ℝ) (n : ℕ) := ∑ i ∈ range n, z i

variable {n : ℕ} {z : ℕ → ℝ}

theorem by_parts (h : ∑ i ∈ range n, z i = 0) (f : ℤ → ℝ) :
    ∑ i ∈ range n, z i*f i =
    ∑ i ∈ range n, cumulative z i * (f (i-1)-f i) := by
  rw [← sub_eq_zero, ← sum_sub_distrib]
  let g (i : ℕ) := cumulative z i*f (i-1)
  have e : g n - g 0 = 0 := by simp [g,cumulative,h]
  rw [← e, ← sum_range_sub]
  apply sum_congr rfl
  intro i _
  simp only [g, cumulative, sum_range_succ, Nat.cast_succ, add_sub_cancel_right]
  ring

theorem cumulative_zero (h : ∑ i ∈ range n, z i = 0)
    (hm : ∑ i ∈ range n, z i*i = 0) :
    ∑ i ∈ range n, cumulative z i = 0 := by
  have e := by_parts h (fun k => k)
  simp only [Int.cast_natCast, Int.cast_sub, Int.cast_one, show ∀ x : ℝ, x-1-x = -1 from fun x => by ring,
     mul_neg, mul_one, sum_neg_distrib, hm] at e
  exact neg_eq_zero.mp e.symm

theorem cumulative_nonzero (h : ∑ i ∈ range n, z i = 0)
    (hn : ∃ i ∈ range n, z i ≠ 0) :
    ∃ i ∈ range n, cumulative z i ≠ 0 := by
  by_contra! he
  obtain ⟨i,hi,hz⟩ := hn
  have hx : cumulative z (i+1) = 0 := by
    by_cases h' : i+1 = n
    · rw [h']; exact h
    exact he _ (mem_range.mpr (by have := mem_range.mp hi; omega))
  have hy := he i hi
  rw [cumulative, sum_range_succ, ← cumulative, hy, zero_add] at hx
  exact hz hx

theorem double_parts (h : ∑ i ∈ range n, z i = 0) :
    (∑ i ∈ range n, ∑ j ∈ range n, z i*z j*cost ((i:ℤ)-j)) =
    -(∑ i ∈ range n, ∑ j ∈ range n,
          cumulative z i*cumulative z j*loss ((i:ℝ)-j)) := by
  let f (k : ℤ) := ∑ j ∈ range n, z j*cost (k-j)
  have ht : (∑ i ∈ range n, ∑ j ∈ range n, z i*z j*cost ((i:ℤ)-j)) =
      ∑ i ∈ range n, z i*f i := by simp only [f, mul_sum, mul_assoc]
  rw [ht, by_parts h f, ← sum_neg_distrib]
  apply sum_congr rfl
  intro i _
  let g (k : ℤ) := cost ((i:ℤ)-1-k)-cost ((i:ℤ)-k)
  have hg : f (i-1)-f i = ∑ j ∈ range n, z j * g j := by
    simp only [f, g, mul_sub, sum_sub_distrib]
  rw [hg, by_parts h g, mul_sum, ← sum_neg_distrib]
  apply sum_congr rfl
  intro j _
  have e : g (j-1)-g j = -loss ((i:ℝ)-j) := by
    have he := cost_second ((i:ℤ)-j)
    rw [Int.cast_sub, Int.cast_natCast, Int.cast_natCast] at he
    unfold g
    rw [show (i:ℤ)-1-(j-1) = i-j by omega,
        show (i:ℤ)-(j-1) = i-j+1 by omega, show (i:ℤ)-1-j = i-j-1 by omega]
    linarith
  rw [e]
  ring

theorem cost_strict (h : ∑ i ∈ range n, z i = 0)
    (hm : ∑ i ∈ range n, z i*i = 0) (hn : ∃ i ∈ range n, z i ≠ 0) :
    0 < ∑ i ∈ range n, ∑ j ∈ range n, z i*z j*cost ((i:ℤ)-j) := by
  rw [double_parts h, neg_pos]
  let a (i : Fin n) := cumulative z i
  let x (i : Fin n) : ℤ := i.val
  have hi : Function.Injective x := by
    intro i j e
    exact Fin.ext (by exact_mod_cast (show (i.val:ℤ) = j.val from e))
  have ha : ∑ i, a i = 0 := by
    unfold a
    rw [Fin.sum_univ_eq_sum_range]
    exact cumulative_zero h hm
  obtain ⟨k,hk,he⟩ := cumulative_nonzero h hn
  have ht := strict_integral x hi ha ⟨⟨k,mem_range.mp hk⟩,he⟩
  simp only [x, a, Int.cast_natCast] at ht
  rw [← Fin.sum_univ_eq_sum_range]
  simp_rw [← Fin.sum_univ_eq_sum_range]
  exact ht

end LargeZExchange.Shells
