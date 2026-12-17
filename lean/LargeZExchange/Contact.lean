import LargeZExchange.Curvature

/-! A quadratic lower contact certifies the unique law of least cost
at fixed first two moments. Finite supports may be translated into a
common natural interval before applying the theorem. -/

noncomputable section
namespace LargeZExchange.Shells
open Finset

def potential (n : ℕ) (p : ℕ → ℝ) (i : ℕ) :=
  ∑ j ∈ range n, p j * cost ((i:ℤ)-j)

def energy (n : ℕ) (p : ℕ → ℝ) :=
  ∑ i ∈ range n, p i * potential n p i

theorem expansion (n : ℕ) (p z : ℕ → ℝ) :
    energy n (p+z) - energy n p =
    2 * (∑ i ∈ range n, z i * potential n p i) +
    ∑ i ∈ range n, ∑ j ∈ range n, z i*z j*cost ((i:ℤ)-j) := by
  have hs : (∑ i ∈ range n, ∑ j ∈ range n, p i*z j*cost ((i:ℤ)-j)) =
      ∑ i ∈ range n, z i * potential n p i := by
    rw [sum_comm]
    unfold potential
    apply sum_congr rfl
    intro j _
    rw [mul_sum]
    apply sum_congr rfl
    intro i _
    rw [← cost_even ((i:ℤ)-j), neg_sub]
    ring
  rw [two_mul, ← hs]
  unfold energy potential
  simp only [Pi.add_apply, mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
  have ht : (∑ i ∈ range n, ∑ j ∈ range n, z i*p j*cost ((i:ℤ)-j)) =
      ∑ i ∈ range n, ∑ j ∈ range n, p i*z j*cost ((i:ℤ)-j) := by
    rw [hs]
    simp only [potential, mul_sum, mul_assoc]
  simp only [sum_sub_distrib, sum_add_distrib]
  rw [sum_congr rfl (fun i (_ : i ∈ range n) =>
    sum_congr rfl (fun j (_ : j ∈ range n) =>
      show (p i+z i)*((p j+z j)*cost ((i:ℤ)-j)) =
        p i*(p j*cost ((i:ℤ)-j)) + p i*z j*cost ((i:ℤ)-j) +
        z i*p j*cost ((i:ℤ)-j) + z i*z j*cost ((i:ℤ)-j) by ring))]
  simp only [sum_add_distrib, ht]
  ring

variable {p z : ℕ → ℝ} {n : ℕ}

theorem contact_unique (A B C : ℝ)
    (hc : ∀ i ∈ range n, A+B*i+C*(i:ℝ)^2 ≤ potential n p i)
    (he : ∀ i ∈ range n, p i ≠ 0 → potential n p i = A+B*i+C*(i:ℝ)^2)
    (hp : ∀ i ∈ range n, 0 ≤ p i + z i)
    (h : ∑ i ∈ range n, z i = 0)
    (hm : ∑ i ∈ range n, z i*i = 0)
    (hv : ∑ i ∈ range n, z i*(i:ℝ)^2 = 0)
    (hn : ∃ i ∈ range n, z i ≠ 0) :
    energy n p < energy n (p+z) := by
  have hq : (∑ i ∈ range n, z i*(A+B*i+C*(i:ℝ)^2)) = 0 := by
    simp only [mul_add, mul_left_comm (z _) B, mul_left_comm (z _) C,
      sum_add_distrib, ← mul_sum, ← sum_mul, h, hm, hv]
    ring
  have hl : 0 ≤ ∑ i ∈ range n, z i * potential n p i := by
    rw [← hq]
    apply sum_le_sum
    intro i hi
    by_cases hz : p i = 0
    · exact mul_le_mul_of_nonneg_left (hc i hi) (by simpa [hz] using hp i hi)
    rw [he i hi hz]
  rw [← sub_pos, expansion]
  exact add_pos_of_nonneg_of_pos (by positivity) (cost_strict h hm hn)

theorem contact_mix {p q : ℕ → ℝ} {f g : ℕ → ℝ} {s : ℝ}
    (hs : 0 ≤ s) (hu : s ≤ 1)
    (hp : ∀ i ∈ range n, f i ≤ potential n p i)
    (hq : ∀ i ∈ range n, g i ≤ potential n q i)
    (he : ∀ i ∈ range n, p i ≠ 0 ∨ q i ≠ 0 →
      potential n p i = f i ∧ potential n q i = g i) :
    let r := fun i => (1-s)*p i+s*q i
    let b := fun i => (1-s)*f i+s*g i
    ∀ i ∈ range n, b i ≤ potential n r i ∧ (r i ≠ 0 → potential n r i = b i) := by
  intro r b i hi
  have eq : potential n r i = (1-s)*potential n p i+s*potential n q i := by
    simp only [potential, r, add_mul, sum_add_distrib, mul_assoc, mul_sum]
  rw [eq]
  refine ⟨add_le_add (mul_le_mul_of_nonneg_left (hp i hi) (sub_nonneg.mpr hu))
      (mul_le_mul_of_nonneg_left (hq i hi) hs), ?_⟩
  intro hr
  have hh : p i ≠ 0 ∨ q i ≠ 0 := by
    by_contra! h
    simp [r, h.1, h.2] at hr
  rw [(he i hi hh).1, (he i hi hh).2]

end LargeZExchange.Shells
