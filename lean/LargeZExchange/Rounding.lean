import LargeZExchange.Transfers

/-!
The finite part of S §3, for every finite index type. The probabilities below
are over subsets of orbitals. The cost inequality uses only nonnegativity of
the off-diagonal coefficients, not any operator or Coulomb estimates.
-/

noncomputable section
namespace LargeZExchange.Rounding
open Finset
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

def expect (p f : Finset ι → ℝ) : ℝ := ∑ S, p S * f S

/-- An exact fixed-particle-number distribution with prescribed marginals and
pairwise negative correlation. -/
structure Law (Z : ℕ) (x : ι → ℝ) (p : Finset ι → ℝ) : Prop where
  nonneg : ∀ S, 0 ≤ p S
  total : ∑ S, p S = 1
  support : ∀ S : Finset ι, S.card ≠ Z → p S = 0
  mean : ∀ i, expect p (fun S => bit S i) = x i
  pair : ∀ i j, i ≠ j → expect p (fun S => bit S i * bit S j) ≤ x i * x j

def mix (a b : ℝ) (p q : Finset ι → ℝ) (S : Finset ι) :=
  b/(a+b)*p S + a/(a+b)*q S

omit [DecidableEq ι] in
theorem expect_mix (a b : ℝ) (p q f : Finset ι → ℝ) :
    expect (mix a b p q) f = b/(a+b)*expect p f + a/(a+b)*expect q f := by
  simp only [expect, mix, add_mul, mul_assoc, sum_add_distrib, mul_sum]

omit [Fintype ι] in
theorem direction_pair (i j k l : ι) (h : k ≠ l) :
    direction i j k * direction i j l ≤ 0 := by
  unfold direction
  split_ifs <;> norm_num
  all_goals grind

omit [Fintype ι] in
theorem mean_step {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (x : ι → ℝ) (i j k : ι) :
    b/(a+b)*shift x i j a k + a/(a+b)*shift x i j (-b) k = x k := by
  unfold shift
  field_simp
  ring

omit [Fintype ι] in
theorem pair_step {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (x : ι → ℝ)
    (i j k l : ι) (hkl : k ≠ l) :
    b/(a+b)*(shift x i j a k * shift x i j a l) +
    a/(a+b)*(shift x i j (-b) k * shift x i j (-b) l) ≤ x k * x l := by
  calc
    _ = x k * x l + (a*b) * (direction i j k * direction i j l) := by
      unfold shift
      field_simp
      ring
    _ ≤ _ := add_le_of_nonpos_right
      (mul_nonpos_of_nonneg_of_nonpos (mul_pos ha hb).le (direction_pair i j k l hkl))

theorem mix_law {a b : ℝ} {Z : ℕ} {x : ι → ℝ} {i j : ι} {p q : Finset ι → ℝ}
    (ha : 0 < a) (hb : 0 < b)
    (hp : Law Z (shift x i j a) p) (hq : Law Z (shift x i j (-b)) q) :
    Law Z x (mix a b p q) := by
  constructor
  · intro S
    exact add_nonneg (mul_nonneg (by positivity) (hp.nonneg S))
      (mul_nonneg (by positivity) (hq.nonneg S))
  · unfold mix
    rw [sum_add_distrib, ← mul_sum, ← mul_sum, hp.total, hq.total]
    field_simp
    ring
  · intro S hS
    simp [mix, hp.support S hS, hq.support S hS]
  · intro k
    rw [expect_mix, hp.mean, hq.mean]
    exact mean_step ha hb x i j k
  · intro k l hkl
    rw [expect_mix]
    apply le_trans _ (pair_step ha hb x i j k l hkl)
    exact add_le_add (mul_le_mul_of_nonneg_left (hp.pair k l hkl) (by positivity))
      (mul_le_mul_of_nonneg_left (hq.pair k l hkl) (by positivity))

theorem deterministic {Z : ℕ} {x : ι → ℝ} (hx : Box x) (ht : ∑ k, x k = (Z : ℝ))
    (h : ¬(fractional x).Nonempty) : ∃ p, Law Z x p := by
  have he (k : ι) : bit (full x) k = x k := integral_bit hx (fun hk => h ⟨k, hk⟩)
  have hc : (full x).card = Z := by
    apply Nat.cast_injective (R := ℝ)
    rw [← sum_bits, ← ht]
    exact sum_congr rfl (fun k _ => he k)
  refine ⟨fun S => if S = full x then 1 else 0, ?_⟩
  constructor
  · intro S; split <;> norm_num
  · simp
  · intro S hS
    have hne : S ≠ full x := by intro h'; subst S; exact hS hc
    exact if_neg hne
  · intro i
    simp [expect, ite_mul, he]
  · intro i j _
    simp [expect, ite_mul, he]

/-- S §3 for any finite number of orbitals and any real occupations in [0,1]
with integer sum. Every supported configuration contains exactly Z orbitals. -/
theorem fixed_number {Z : ℕ} {x : ι → ℝ} (hx : Box x) (ht : ∑ k, x k = (Z : ℝ)) :
    ∃ p, Law Z x p := by
  generalize hn : (fractional x).card = n
  induction n using Nat.strong_induction_on generalizing x with
  | h n ih =>
    by_cases he : (fractional x).Nonempty
    · obtain ⟨i, hi⟩ := he
      obtain ⟨j, hj, hij⟩ := second_fraction hx ht hi
      obtain ⟨a, b, ha, hb, hp, hq, hp', hq'⟩ := endpoints hx hi hj hij
      obtain ⟨p, hP⟩ := ih _ (hp'.trans_eq hn) hp ((shift_total x i j a).trans ht) rfl
      obtain ⟨q, hQ⟩ := ih _ (hq'.trans_eq hn) hq ((shift_total x i j (-b)).trans ht) rfl
      exact ⟨_, mix_law ha hb hP hQ⟩
    · exact deterministic hx ht he

/-- Expected pair energy is bounded by the independent-marginal expression. -/
theorem pair_cost {Z : ℕ} {x : ι → ℝ} {p : Finset ι → ℝ} (h : Law Z x p)
    (c : ι → ι → ℝ) (hc : ∀ i j, 0 ≤ c i j) (hd : ∀ i, c i i = 0) :
    expect p (fun S => ∑ i, ∑ j, c i j * (bit S i * bit S j)) ≤
      ∑ i, ∑ j, c i j * (x i * x j) := by
  unfold expect
  simp only [mul_sum]
  rw [sum_comm]
  apply sum_le_sum
  intro i _
  rw [sum_comm]
  apply sum_le_sum
  intro j _
  by_cases hij : i = j
  · subst j; simp [hd]
  · refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_left (h.pair i j hij) (hc i j))
    rw [expect, mul_sum]
    exact sum_congr rfl (fun S _ => by ring)

end LargeZExchange.Rounding
