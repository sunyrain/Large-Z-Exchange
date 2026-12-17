import LargeZExchange.Annuli
import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Order.Filter.Curry

/-! L §4. Take large charge at fixed window parameter, then narrow the
window. All inputs are scalar annular estimates. H and E are normalized
by Z, while the full remainder is normalized by Z log Z. -/

noncomputable section
namespace LargeZExchange.Replacement
open Filter Real
open scoped Topology BigOperators

abbrev Pair := ℕ × ℕ

/-- Coordinates are (window parameter, charge). -/
def iterated : Filter Pair := (atTop : Filter ℕ).curry atTop

theorem charge_limit : Tendsto (fun p : Pair => p.2) iterated atTop := by
  exact tendsto_snd.mono_left curry_le_prod

theorem ignore_window {f : ℕ → ℝ}
    (h : Tendsto (fun p : Pair => f p.2) iterated (𝓝 0)) :
    Tendsto f atTop (𝓝 0) := by
  intro s hs
  have h' : ∀ᶠ t : ℕ in atTop, ∀ᶠ Z : ℕ in atTop, f Z ∈ s :=
    eventually_curry_iff.mp (h.eventually hs)
  exact h'.exists.choose_spec

theorem dominated {ι J : Type*} {l : Filter ι} {w : ι → J → ℝ} {d : J → ℝ}
    (hd : Summable d) (hlim : ∀ j, Tendsto (fun i => w i j) l (𝓝 0))
    (hbd : ∀ᶠ i in l, ∀ j, |w i j| ≤ d j) :
    Tendsto (fun i => ∑' j, w i j) l (𝓝 0) := by
  have h : ∀ᶠ i in l, ∀ j, ‖w i j‖ ≤ d j := by simpa [Real.norm_eq_abs] using hbd
  simpa using (tendsto_tsum_of_dominated_convergence (f := w) (g := fun _ => 0) hd hlim h)

def ell (Z : ℕ) := log (Z:ℝ)
def budget (σ : ℝ) (p : Pair) := ((p.1 : ℝ) + ell p.2) / (p.2 : ℝ)^(σ/5)

theorem budget_limit {σ : ℝ} (hs : 0 < σ) :
    Tendsto (budget σ) iterated (𝓝 0) := by
  have hp : 0 < σ/5 := by positivity
  have hlog := (isLittleO_log_rpow_atTop hp).tendsto_div_nhds_zero
  intro s hs'
  apply eventually_curry_iff.mpr
  apply Eventually.of_forall
  intro t
  have hc : Tendsto (fun x : ℝ => (t:ℝ)/x^(σ/5)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_rpow_atTop hp)
  have h := (hc.add hlog).comp (tendsto_natCast_atTop_atTop (R := ℝ))
  rw [add_zero] at h
  filter_upwards [h.eventually hs'] with Z hz
  rw [budget, add_div]
  exact hz

theorem product_limit {σ : ℝ} (hs : 0 < σ) :
    Tendsto (fun p => ell p.2 * budget σ p) iterated (𝓝 0) := by
  have hp : 0 < σ/5 := by positivity
  have hlog := (isLittleO_log_rpow_atTop hp).tendsto_div_nhds_zero
  have h2 := (isLittleO_log_rpow_rpow_atTop 2 hp).tendsto_div_nhds_zero
  simp only [Real.rpow_two] at h2
  intro s hs'
  apply eventually_curry_iff.mpr
  apply Eventually.of_forall
  intro t
  have h := ((hlog.mul_const (t:ℝ)).add h2).comp (tendsto_natCast_atTop_atTop (R := ℝ))
  rw [zero_mul, add_zero] at h
  filter_upwards [h.eventually hs'] with Z hz
  rw [show ell Z * budget σ (t, Z) =
    log (Z:ℝ) / (Z:ℝ)^(σ/5) * (t:ℝ) + log (Z:ℝ)^2 / (Z:ℝ)^(σ/5) by
      unfold budget ell
      dsimp
      ring]
  exact hz

/-- The same bound covers an energy error and its Cauchy–Schwarz term. -/
theorem error_estimate {J : Type*} (s : Finset J) (H E : J → ℝ)
    (hh : ∀ j, 0 ≤ H j) (he : ∀ j, 0 ≤ E j)
    {A B : ℝ} (ha : ∑ j ∈ s, H j ≤ A) (hb : ∑ j ∈ s, E j ≤ B) :
    (∑ j ∈ s, (E j + √(H j * E j))) ≤ B + √(A * B) := by
  rw [Finset.sum_add_distrib]
  apply add_le_add hb
  simp_rw [Real.sqrt_mul (hh _)]
  refine (Real.sum_sqrt_mul_sqrt_le s hh he).trans ?_
  rw [← Real.sqrt_mul (Finset.sum_nonneg (fun i _ => hh i))]
  exact Real.sqrt_le_sqrt (mul_le_mul ha hb (Finset.sum_nonneg (fun i _ => he i))
    ((Finset.sum_nonneg (fun i _ => hh i)).trans ha))

/-- The window terms can use disjoint indices for inner and outer annuli.
Extend them by zero outside the active range. The scalar bounds arise from
(W1), (W5), (W6) and (L1) after removing the common dimensional factors. -/
structure Inputs (r : ℕ → ℝ) where
  C : ℝ
  σ : ℝ
  σpos : 0 < σ
  w : Pair → ℤ → ℝ
  d : ℤ → ℝ
  summable : Summable d
  fixed : ∀ j, Tendsto (fun p => w p j) iterated (𝓝 0)
  bound : ∀ᶠ p in iterated, ∀ j, |w p j| ≤ d j
  shells : Pair → Finset ℤ
  H : Pair → ℤ → ℝ
  E : Pair → ℤ → ℝ
  estimates : ∀ᶠ p in iterated,
    (∀ j, 0 ≤ H p j) ∧ (∀ j, 0 ≤ E p j) ∧
    (∑ j ∈ shells p, H p j) ≤ C * ell p.2 ∧
    (∑ j ∈ shells p, E p j) ≤ C * budget σ p ∧
    |r p.2| ≤ C/ell p.2 + (∑' j, w p j) +
      ∑ j ∈ shells p, (E p j + √(H p j * E p j))

theorem replacement_of_local {r : ℕ → ℝ} (I : Inputs r) :
    Tendsto r atTop (𝓝 0) := by
  have hw := dominated I.summable I.fixed I.bound
  have hc : Tendsto (fun p : Pair => I.C / ell p.2) iterated (𝓝 0) :=
    tendsto_const_nhds.div_atTop (Annuli.log_charge.comp charge_limit)
  have hb := (budget_limit I.σpos).const_mul I.C
  have hp := ((product_limit I.σpos).const_mul (I.C^2)).sqrt
  have hu := (hc.add hw).add (hb.add hp)
  simp only [zero_add, mul_zero, Real.sqrt_zero] at hu
  apply ignore_window
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ hu
  filter_upwards [I.estimates] with p h
  obtain ⟨hh, he, ha, hb', hr⟩ := h
  rw [sub_zero, Real.norm_eq_abs]
  refine hr.trans (add_le_add_left ?_ _)
  have ht := error_estimate _ _ _ hh he ha hb'
  rw [show I.C * ell p.2 * (I.C * budget I.σ p) =
    I.C^2 * (ell p.2 * budget I.σ p) by ring] at ht
  exact ht

end LargeZExchange.Replacement
