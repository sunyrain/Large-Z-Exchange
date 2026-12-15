import LargeZExchange.Coefficient

/-!
The final implication (B), (T), (G) ⇒ (I). The admissible families may
vary with Z. No compactness, maximizers, or uniform rates are assumed.
This module does not establish the three asymptotic inputs.
-/

noncomputable section
namespace LargeZExchange
open Set Real Filter
open scoped Topology

variable {A : ℕ → Type*} [∀ n, Nonempty (A n)]

/-- If the limit holds for every selection, it holds uniformly. To avoid
assuming an extremum is attained, choose a violating point whenever one exists. -/
theorem uniform_of_selections (f : (n : ℕ) → A n → ℝ) (c : ℝ)
    (h : ∀ s : (n : ℕ) → A n, Tendsto (fun n => f n (s n)) atTop (𝓝 c)) :
    Tendsto (fun n => ⨆ a : A n, |f n a - c|) atTop (𝓝 0) := by
  classical
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  let bad (n : ℕ) := ∃ a : A n, ε/2 ≤ |f n a - c|
  let s (n : ℕ) : A n :=
    if hb : bad n then Classical.choose hb else Classical.arbitrary (A n)
  have hh := Metric.tendsto_nhds.mp (h s) (ε/2) (by linarith)
  filter_upwards [hh] with n hn
  rw [Real.dist_eq] at hn
  have hbound (a : A n) : |f n a - c| ≤ ε/2 := by
    by_contra! hlt
    have hb : bad n := ⟨a, hlt.le⟩
    have he : s n = Classical.choose hb := dif_pos hb
    rw [he] at hn
    exact (not_le.mpr hn) (Classical.choose_spec hb)
  change dist (sSup (range (fun a : A n => |f n a - c|))) (0 : ℝ) < ε
  have hp : 0 ≤ sSup (range (fun a : A n => |f n a - c|)) := by
    apply Real.sSup_nonneg
    rintro _ ⟨a, rfl⟩
    exact abs_nonneg _
  rw [Real.dist_eq, sub_zero, abs_of_nonneg hp]
  refine lt_of_le_of_lt (Real.sSup_le ?_ (show 0 ≤ ε/2 by linarith)) (by linarith)
  rintro _ ⟨a, rfl⟩
  exact hbound a

/-- The normalization is used only in a limit at infinity. -/
def scale (Z : ℕ) : ℝ := (Z : ℝ) * log (Z : ℝ)

/-- Equation (II) with the physical sign restored and E_LDA = -L. -/
theorem decomposition (E L X Q t : ℝ) :
    (E - (-L)) / t =
      -(Q / t + ((X - L) - Q) / t + (-E - X) / t) := by ring

/-- Q denotes D(Q), X denotes X[γ], and L is the positive LDA magnitude.
The last two hypotheses quantify over arbitrary choices of densities. -/
theorem uniform_exchange_of_B_T_G
    (E L X : (Z : ℕ) → A Z → ℝ) (Q : ℕ → ℝ)
    (hB : Tendsto (fun Z => Q Z / scale Z) atTop (𝓝 (scaled (1/16))))
    (hT : ∀ s : (Z : ℕ) → A Z, Tendsto (fun Z =>
      ((X Z (s Z) - L Z (s Z)) - Q Z) / scale Z) atTop (𝓝 0))
    (hG : ∀ s : (Z : ℕ) → A Z, Tendsto (fun Z =>
      (-E Z (s Z) - X Z (s Z)) / scale Z) atTop (𝓝 0)) :
    Tendsto (fun Z => ⨆ a : A Z,
      |(E Z a - (-L Z a)) / scale Z + 17/(108*π^2)|) atTop (𝓝 0) := by
  have h : ∀ s : (Z : ℕ) → A Z, Tendsto (fun Z =>
      (E Z (s Z) - (-L Z (s Z))) / scale Z) atTop (𝓝 (-(17/(108*π^2)))) := by
    intro s
    have ht := ((hB.add (hT s)).add (hG s)).neg
    rw [scaled_exact, add_zero, add_zero] at ht
    exact ht.congr' (Eventually.of_forall fun Z => (decomposition _ _ _ (Q Z) _).symm)
  simpa only [sub_neg_eq_add] using
    uniform_of_selections (fun Z a => (E Z a - (-L Z a)) / scale Z) _ h

end LargeZExchange
