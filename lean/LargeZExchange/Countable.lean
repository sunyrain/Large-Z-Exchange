import LargeZExchange.Truncation
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Topology.Algebra.InfiniteSum.ENNReal

/-!
S §3 for a countable family. Compactness gives a subsequence of distributions
that converges at every finite configuration. The estimate in Truncation
ensures the limiting weights still sum to one.
-/

noncomputable section
namespace LargeZExchange.Rounding
open Finset Filter
open scoped Topology

/-- Probability weights over finite subsets of ℕ, with no auxiliary tail orbital. -/
structure CountableLaw (Z : ℕ) (x : ℕ → ℝ) (p : Weights) : Prop where
  nonneg : ∀ T, 0 ≤ p T
  total : HasSum p 1
  support : ∀ T : Finset ℕ, T.card ≠ Z → p T = 0
  mean : ∀ i, HasSum (fun T => p T * bit T i) (x i)
  pair : ∀ i j, i ≠ j → ∃ c ≤ x i * x j, HasSum (fun T => p T * (bit T i * bit T j)) c

private theorem upper_limit {p : Weights} {q : ℕ → Weights} {f : Weights} {c : ℝ}
    (hp : Tendsto q atTop (𝓝 p)) (hb : ∀ᶠ n in atTop, Upper (q n) f c) : Upper p f c := by
  intro F
  have hv (T : Finset ℕ) : Tendsto (fun n => q n T * f T) atTop (𝓝 (p T * f T)) :=
    (tendsto_pi_nhds.mp hp T).mul_const _
  exact le_of_tendsto (tendsto_finset_sum F (fun T _ => hv T)) (hb.mono fun _ h => h F)

private theorem universal_approximation {Z : ℕ} {x : ℕ → ℝ}
    (hx : Box x) (ht : HasSum x (Z : ℝ)) : ∃ p, ∀ n, Approx Z x n p := by
  choose q hq using truncation hx ht
  have hc : IsCompact {p : Weights | ∀ T, p T ∈ Set.Icc (0:ℝ) 1} :=
    isCompact_pi_infinite (fun _ => isCompact_Icc)
  obtain ⟨p, hp, φ, hφ, hconv⟩ :=
    hc.tendsto_subseq (x := q) (fun n => (hq n).box)
  have hv := tendsto_pi_nhds.mp hconv
  have hsum (F : Finset (Finset ℕ)) :
      Tendsto (fun n => ∑ T ∈ F, q (φ n) T) atTop (𝓝 (∑ T ∈ F, p T)) :=
    tendsto_finset_sum F (fun T _ => hv T)
  use p
  intro n
  have hlarge := hφ.tendsto_atTop.eventually (eventually_ge_atTop n)
  constructor
  · exact hp
  · intro T hT
    exact tendsto_nhds_unique (hv T) (tendsto_const_nhds.congr'
      (Eventually.of_forall fun k => ((hq (φ k)).size T hT).symm))
  · intro F
    exact le_of_tendsto (hsum F) (Eventually.of_forall fun k => (hq (φ k)).mass F)
  · intro i hi
    apply upper_limit hconv
    filter_upwards [hlarge] with k hk
    exact (hq (φ k)).present i (lt_of_lt_of_le hi hk)
  · intro i hi
    apply upper_limit hconv
    filter_upwards [hlarge] with k hk
    exact (hq (φ k)).absent i (lt_of_lt_of_le hi hk)
  · intro i hi j hj hij
    apply upper_limit hconv
    filter_upwards [hlarge] with k hk
    exact (hq (φ k)).pair i (lt_of_lt_of_le hi hk) j (lt_of_lt_of_le hj hk) hij
  · intro k hk
    apply ge_of_tendsto (hsum (range k).powerset)
    filter_upwards [hlarge] with m hm
    exact (hq (φ m)).tight k (hk.trans hm)

/-- The expected number of particles outside each prefix controls all mass
outside its powerset, so the limit cannot be a strict subprobability. -/
theorem no_mass_loss {Z : ℕ} {x : ℕ → ℝ} {p : Weights} (ht : HasSum x (Z : ℝ))
    (h : ∀ n, Approx Z x n p) : HasSum p 1 := by
  have hpos : 0 ≤ p := fun T => ((h 0).box T).1
  have hs := summable_of_sum_le hpos (h 0).mass
  have hle := hs.tsum_le_of_sum_le (h 0).mass
  have hlim : Tendsto (fun n => (∑ i ∈ range n, x i) + 1 - Z) atTop (𝓝 1) := by
    simpa using (ht.tendsto_sum_nat.add_const 1).sub_const (Z:ℝ)
  have hge : 1 ≤ ∑' T, p T := by
    apply le_of_tendsto hlim
    apply Eventually.of_forall
    intro n
    exact ((h n).tight n le_rfl).trans
      (hs.sum_le_tsum (range n).powerset (fun T _ => hpos T))
  exact (hle.antisymm hge) ▸ hs.hasSum

private theorem upper_sum {p f : Weights} {c : ℝ} (hp : 0 ≤ p) (hf : 0 ≤ f)
    (h : Upper p f c) : ∃ v ≤ c, HasSum (fun T => p T * f T) v := by
  have hs := summable_of_sum_le (f := fun T => p T * f T)
    (fun T => mul_nonneg (hp T) (hf T)) h
  exact ⟨_, hs.tsum_le_of_sum_le h, hs.hasSum⟩

/-- The rounding statement for an arbitrary summable sequence of real
occupations. Every configuration with positive probability has exactly Z elements. -/
theorem fixed_number_countable {Z : ℕ} {x : ℕ → ℝ} (hx : Box x)
    (ht : HasSum x (Z : ℝ)) : ∃ p, CountableLaw Z x p := by
  obtain ⟨p, h⟩ := universal_approximation hx ht
  have hp : 0 ≤ p := fun T => ((h 0).box T).1
  have hmass := no_mass_loss ht h
  refine ⟨p, hp, hmass, (h 0).size, ?_, ?_⟩
  · intro i
    have h₁ := (h (i+1)).present i (Nat.lt_succ_self i)
    have h₀ := (h (i+1)).absent i (Nat.lt_succ_self i)
    obtain ⟨a, ha, hsa⟩ := upper_sum hp (fun T => (bit_bounds T i).1) h₁
    obtain ⟨b, hb, hsb⟩ := upper_sum hp (fun T => sub_nonneg.mpr (bit_bounds T i).2) h₀
    have hadd : HasSum p (a+b) := by
      convert hsa.add hsb using 1
      funext T
      ring
    have heq : a = x i := by linarith [hadd.unique hmass]
    exact heq ▸ hsa
  · intro i j hij
    have hpair := (h (max i j + 1)).pair i (by omega) j (by omega) hij
    exact upper_sum hp (fun T => mul_nonneg (bit_bounds T i).1 (bit_bounds T j).1) hpair

open scoped ENNReal

/-- S §3: interchange nonnegative sums and apply the pairwise bounds.
The extended nonnegative reals allow an infinite total on the right. -/
theorem countable_pair_cost {Z : ℕ} {x : ℕ → ℝ} {p : Weights}
    (h : CountableLaw Z x p) (c : ℕ → ℕ → ℝ≥0∞) (hd : ∀ i, c i i = 0) :
    ∑' T : Finset ℕ, ENNReal.ofReal (p T) *
        (∑' i, ∑' j, c i j * ENNReal.ofReal (bit T i * bit T j)) ≤
      ∑' i, ∑' j, c i j * ENNReal.ofReal (x i * x j) := by
  simp only [← ENNReal.tsum_mul_left]
  rw [ENNReal.tsum_comm]
  apply ENNReal.tsum_le_tsum
  intro i
  rw [ENNReal.tsum_comm]
  apply ENNReal.tsum_le_tsum
  intro j
  by_cases hij : i = j
  · subst j; simp [hd]
  obtain ⟨v, hv, hs⟩ := h.pair i j hij
  have hp (T : Finset ℕ) : 0 ≤ p T * (bit T i * bit T j) :=
    mul_nonneg (h.nonneg T) (mul_nonneg (bit_bounds T i).1 (bit_bounds T j).1)
  calc
    _ = ∑' T, c i j * ENNReal.ofReal (p T * (bit T i * bit T j)) := by
      apply tsum_congr
      intro T
      rw [ENNReal.ofReal_mul (h.nonneg T), mul_left_comm]
    _ = c i j * ENNReal.ofReal v := by
      rw [ENNReal.tsum_mul_left, ← ENNReal.ofReal_tsum_of_nonneg hp hs.summable, hs.tsum_eq]
    _ ≤ _ := mul_le_mul_of_nonneg_left (ENNReal.ofReal_le_ofReal hv) bot_le

end LargeZExchange.Rounding
