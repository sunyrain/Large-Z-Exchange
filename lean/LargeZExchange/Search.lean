import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Topology.Semicontinuous
import Mathlib.Topology.Sequences
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! S §2: an abstract right derivative for a constrained infimum. The hypotheses
on the admissible set are explicit. Positive-coupling minimizers are not needed. -/

noncomputable section
namespace LargeZExchange.Search
open Set Filter
open scoped Topology
variable {X : Type*}

/-- The type X indexes admissible states at one fixed density. -/
def energy (T W : X → ℝ) (t : ℝ) := sInf (range fun x => T x + t * W x)

variable {T W : X → ℝ} {b : X}

/-- A state first minimizes T, then minimizes W among all minimizers of T. -/
structure GroundPair (T W : X → ℝ) (b : X) : Prop where
  kinetic : ∀ x, T b ≤ T x
  repulsion : ∀ x, T x = T b → W b ≤ W x

theorem energy_bounds (hb : GroundPair T W b) (hpos : ∀ x, 0 ≤ W x) {t : ℝ} (ht : 0 ≤ t) :
    T b ≤ energy T W t ∧ energy T W t ≤ T b + t * W b := by
  have hlo : ∀ y ∈ range (fun x => T x + t * W x), T b ≤ y := by
    rintro _ ⟨x, rfl⟩
    exact (hb.kinetic x).trans (le_add_of_nonneg_right (mul_nonneg ht (hpos x)))
  exact ⟨le_csInf ⟨_, b, rfl⟩ hlo, csInf_le ⟨T b, hlo⟩ ⟨b, rfl⟩⟩

variable [TopologicalSpace X] [FirstCountableTopology X]

/-- A uniform lower bound for W on a sufficiently small kinetic sublevel. -/
theorem kinetic_gap (hb : GroundPair T W b)
    (hc : IsCompact {x | T x ≤ T b + 1})
    (hT : LowerSemicontinuous T) (hW : LowerSemicontinuous W)
    {ε : ℝ} (hε : 0 < ε) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ x, T x ≤ T b + δ → W b - ε < W x := by
  by_contra hn
  push_neg at hn
  choose u hu hv using (fun n : ℕ => hn (1/((n:ℝ)+1)) (by positivity))
  have hm (n : ℕ) : u n ∈ {x | T x ≤ T b + 1} :=
    (hu n).trans (add_le_add (le_refl (T b)) (show 1/((n:ℝ)+1) ≤ 1 from div_le_self (by norm_num) (by simp)))
  obtain ⟨a, _, φ, hφ, ha⟩ := hc.tendsto_subseq hm
  have heq : T a = T b := by
    refine le_antisymm (le_of_forall_pos_le_add ?_) (hb.kinetic a)
    intro η hη
    apply (hT.isClosed_preimage (T b + η)).mem_of_tendsto ha
    have hlim := tendsto_one_div_add_atTop_nhds_zero_nat.comp hφ.tendsto_atTop
    filter_upwards [hlim.eventually (gt_mem_nhds hη)] with n hn'
    exact (hu (φ n)).trans (add_le_add (le_refl (T b)) (le_of_lt hn'))
  have hw : W a ≤ W b - ε :=
    (hW.isClosed_preimage _).mem_of_tendsto ha (Eventually.of_forall fun n => hv (φ n))
  linarith [hb.repulsion a heq]

/-- S2 for real-valued functionals. The derivative at 0 from the right equals
the least repulsion on the kinetic ground set. -/
theorem right_derivative (hb : GroundPair T W b) (hpos : ∀ x, 0 ≤ W x)
    (hc : IsCompact {x | T x ≤ T b + 1})
    (hT : LowerSemicontinuous T) (hW : LowerSemicontinuous W) :
    HasDerivWithinAt (energy T W) (W b) (Ici 0) 0 := by
  have hzero : energy T W 0 = T b := by
    have h := energy_bounds hb hpos (le_refl (0:ℝ))
    linarith [h.1, h.2]
  rw [hasDerivWithinAt_iff_tendsto_slope, Ici_diff_left]
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  obtain ⟨δ, hδ, hgap⟩ := kinetic_gap hb hc hT hW (show 0 < ε/2 by linarith)
  have hsmall : ∀ᶠ t in 𝓝[>] (0:ℝ), t * W b < δ := by
    have hlim : Tendsto (fun t : ℝ => t * W b) (𝓝[>] 0) (𝓝 0) := by
      simpa using (tendsto_id.mono_left nhdsWithin_le_nhds :
        Tendsto (fun t : ℝ => t) (𝓝[>] 0) (𝓝 0)).mul_const (W b)
    exact hlim.eventually (gt_mem_nhds hδ)
  filter_upwards [self_mem_nhdsWithin, hsmall] with t ht hs
  change 0 < t at ht
  have lo : T b + (W b - ε/2)*t ≤ energy T W t := by
    unfold energy
    refine le_csInf ⟨_, b, rfl⟩ ?_
    rintro _ ⟨x, rfl⟩
    by_cases hx : T x ≤ T b + δ
    · rw [mul_comm _ t]
      exact add_le_add (hb.kinetic x) (mul_le_mul_of_nonneg_left (hgap x hx).le ht.le)
    · nlinarith [mul_nonneg ht.le (hpos x)]
  have hi := (energy_bounds hb hpos ht.le).2
  rw [Real.dist_eq, slope_def_field, hzero, sub_zero, abs_lt]
  constructor
  · rw [lt_sub_iff_add_lt, lt_div_iff₀ ht]
    nlinarith
  · rw [sub_lt_iff_lt_add, div_lt_iff₀ ht]
    nlinarith

end LargeZExchange.Search
