import LargeZExchange.Enhancement

/-! Hydrogen calibration as an integral against the probability law of p
under the normalized spin-scaled local exchange weight. This argument
separates the existence and uniqueness proof from numerical bracketing. -/

noncomputable section
namespace LargeZExchange.GGA
open Set Filter MeasureTheory Real
open scoped Topology

def meanFactor (ν : Measure ℝ) (μ κ b : ℝ) := ∫ p, factor μ κ b p ∂ν

variable {ν : Measure ℝ} [IsProbabilityMeasure ν]
variable {μ κ b : ℝ}

theorem factor_measurable (μ κ b : ℝ) : Measurable (factor μ κ b) := by
  unfold factor
  fun_prop

omit [IsProbabilityMeasure ν] in
theorem factor_dominated (hν : ∀ᵐ p ∂ν, 0 < p)
    (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) :
    ∀ᵐ p ∂ν, ‖factor μ κ b p‖ ≤ 1 + κ := by
  filter_upwards [hν] with p hp
  obtain ⟨hl, hu⟩ := factor_range hμ hκ hb hp.le
  rw [norm_eq_abs, abs_of_nonneg (zero_le_one.trans hl)]
  exact hu.le

theorem factor_integrable (hν : ∀ᵐ p ∂ν, 0 < p)
    (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b) :
    Integrable (factor μ κ b) ν :=
  (integrable_const (1+κ)).mono' (factor_measurable _ _ _).aestronglyMeasurable
    (factor_dominated hν hμ hκ hb)

theorem mean_continuous (hν : ∀ᵐ p ∂ν, 0 < p) (hμ : 0 < μ) (hκ : 0 < κ) :
    ContinuousOn (meanFactor ν μ κ) (Ici 0) := by
  unfold meanFactor
  apply continuousOn_of_dominated (bound := fun _ => 1+κ) (F := factor μ κ)
    (fun b _ => (factor_measurable μ κ b).aestronglyMeasurable)
    (fun _ hb => factor_dominated hν hμ hκ hb) (integrable_const _)
  filter_upwards [hν] with p hp
  intro b hb
  have : 0 ≤ b := hb
  apply ContinuousAt.continuousWithinAt
  unfold factor
  fun_prop (disch := positivity)

theorem mean_increasing (hν : ∀ᵐ p ∂ν, 0 < p) (hμ : 0 < μ) (hκ : 0 < κ) :
    StrictMonoOn (meanFactor ν μ κ) (Ici 0) := by
  intro b hb c hc hbc
  have hi := factor_integrable hν hμ hκ hb
  have hj := factor_integrable hν hμ hκ hc
  let diff := factor μ κ c - factor μ κ b
  have h : ∀ᵐ p ∂ν, 0 < diff p := by
    filter_upwards [hν] with p hp
    exact sub_pos.mpr (factor_strict_curvature hμ hκ hp hb hbc)
  have hs : Function.support diff =ᵐ[ν] univ := by
    filter_upwards [h] with p hp
    exact propext (iff_of_true (show p ∈ Function.support diff from hp.ne') (mem_univ p))
  have hm : 0 < ν (Function.support diff) := by rw [measure_congr hs]; simp
  have hn : 0 ≤ᶠ[ae ν] diff := h.mono fun _ hp => hp.le
  have hd := (integral_pos_iff_support_of_nonneg_ae hn (hj.sub hi)).mpr hm
  unfold meanFactor
  rw [← sub_pos, ← integral_sub hj hi]
  exact hd

theorem mean_limit (hν : ∀ᵐ p ∂ν, 0 < p) (hμ : 0 < μ) (hκ : 0 < κ) :
    Tendsto (meanFactor ν μ κ) atTop (𝓝 (1+κ)) := by
  have h : Tendsto (meanFactor ν μ κ) atTop (𝓝 (∫ _ : ℝ, (1+κ) ∂ν)) := by
    unfold meanFactor
    apply tendsto_integral_filter_of_dominated_convergence (fun _ => 1+κ)
      (Eventually.of_forall fun b => (factor_measurable μ κ b).aestronglyMeasurable)
      _ (integrable_const _)
    · filter_upwards [hν] with p hp
      have ht : Tendsto (fun b : ℝ => 1+μ*p/κ+b*(μ*p/κ)^2) atTop atTop :=
        tendsto_atTop_add_const_left _ _ (tendsto_id.atTop_mul_const (by positivity))
      have hi := (tendsto_const_nhds (x := (1:ℝ))).div_atTop ht
      simpa only [sub_zero, mul_one] using ((hi.const_sub 1).const_mul κ).const_add 1
    filter_upwards [eventually_ge_atTop (0:ℝ)] with b hb
    exact factor_dominated hν hμ hκ hb
  simpa using h

theorem calibration_unique (hν : ∀ᵐ p ∂ν, 0 < p) (hμ : 0 < μ) (hκ : 0 < κ)
    {goal : ℝ} (hlo : meanFactor ν μ κ 0 ≤ goal) (hhi : goal < 1+κ) :
    ∃! b, 0 ≤ b ∧ meanFactor ν μ κ b = goal := by
  obtain ⟨B, hb, hB⟩ := ((eventually_ge_atTop (0:ℝ)).and
    ((mean_limit hν hμ hκ).eventually (lt_mem_nhds hhi))).exists
  obtain ⟨b, h, he⟩ := intermediate_value_Icc hb
    ((mean_continuous hν hμ hκ).mono Icc_subset_Ici_self)
    (show goal ∈ Icc (meanFactor ν μ κ 0) (meanFactor ν μ κ B) from ⟨hlo, hB.le⟩)
  exact ⟨b, ⟨h.1, he⟩, fun c hc => (mean_increasing hν hμ hκ).injOn hc.1 h.1
    (hc.2.trans he.symm)⟩

end LargeZExchange.GGA
