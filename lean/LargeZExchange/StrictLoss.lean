import LargeZExchange.Occupation
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! Strict negativity on distinct integer shell offsets. We first
integrate the oscillatory polynomial along the central line u = 0.
Orthogonality supplies a witness in the open panel. -/

noncomputable section
namespace LargeZExchange.Shells
open Real Set MeasureTheory Filter

theorem central_cos {k : ℤ} (hk : k ≠ 0) :
    ∫ t in (0:ℝ)..(π/2), cos ((k:ℝ)*(2*t)) = 0 := by
  let f (t : ℝ) := sin ((k:ℝ)*(2*t))/(2*(k:ℝ))
  have hd (t : ℝ) : HasDerivAt f (cos ((k:ℝ)*(2*t))) t := by
    have e : (k:ℝ) ≠ 0 := by exact_mod_cast hk
    convert ((((hasDerivAt_id' t).const_mul 2).const_mul (k:ℝ)).sin.div_const (2*(k:ℝ))) using 1
    field_simp
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t)
    ((by fun_prop : Continuous fun t : ℝ => cos ((k:ℝ)*(2*t))).intervalIntegrable _ _)]
  simp [f, show 2*(π/2)=π by ring, sin_int_mul_pi]

variable {ι : Type} [Fintype ι]

theorem central_integral (x : ι → ℤ) (hx : Function.Injective x)
    {a : ι → ℝ} (ha : ∑ i, a i = 0) :
    (∫ t in (0:ℝ)..π/2, quadratic a (fun i => x i) (2*t)) =
      -(π/2) * ∑ i, (a i)^2 := by
  classical
  let f (i j : ι) (t : ℝ) := a i*a j*cos (((x i:ℝ)-x j)*(2*t))
  have h (t : ℝ) : quadratic a (fun i => x i) (2*t) = -(∑ i, ∑ j, f i j t) := by
    simp only [quadratic, f, mul_sub, mul_one, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ha, mul_zero, Finset.sum_neg_distrib, zero_sub]
  have hi (i j : ι) : Continuous (f i j) := by unfold f; fun_prop
  have hs (i : ι) : Continuous (fun t => ∑ j, f i j t) :=
    continuous_finset_sum _ (fun j _ => hi i j)
  simp_rw [h]
  rw [intervalIntegral.integral_neg,
      intervalIntegral.integral_finset_sum (fun i _ => (hs i).intervalIntegrable _ _),
      neg_mul, Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  rw [intervalIntegral.integral_finset_sum (fun j _ => (hi i j).intervalIntegrable _ _),
    Finset.sum_eq_single i]
  · simp [f, intervalIntegral.integral_const]
    ring
  · intro j _ hji
    have e : x i - x j ≠ 0 := sub_ne_zero.mpr fun e => hji (hx e.symm)
    unfold f
    rw [intervalIntegral.integral_const_mul, ← Int.cast_sub, central_cos e, mul_zero]
  simp

theorem central_witness (x : ι → ℤ) (hx : Function.Injective x)
    {a : ι → ℝ} (ha : ∑ i, a i = 0) (hn : ∃ i, a i ≠ 0) :
    ∃ t ∈ Ioo (0:ℝ) (π/2), quadratic a (fun i => x i) (2*t) < 0 := by
  have hp : 0 < ∑ i, (a i)^2 := by
    obtain ⟨i,hi⟩ := hn
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _) ⟨i,Finset.mem_univ _, sq_pos_of_ne_zero hi⟩
  by_contra! h
  have ht : 0 ≤ ∫ t in (0:ℝ)..π/2, quadratic a (fun i => x i) (2*t) := by
    rw [intervalIntegral.integral_of_le (by positivity), integral_Ioc_eq_integral_Ioo]
    exact setIntegral_nonneg measurableSet_Ioo h
  rw [central_integral x hx ha] at ht
  exact (not_lt.mpr ht) (mul_neg_of_neg_of_pos (by linarith [pi_pos]) hp)

theorem strict_integral (x : ι → ℤ) (hx : Function.Injective x)
    {a : ι → ℝ} (ha : ∑ i, a i = 0) (hn : ∃ i, a i ≠ 0) :
    ∑ i, ∑ j, a i*a j*loss ((x i:ℝ)-x j) < 0 := by
  let μ := (volume : Measure (ℝ × ℝ)).restrict panel
  let f (i j : ι) (z : ℝ × ℝ) := a i*a j*lossDensity ((x i:ℝ)-x j) z
  let F (z : ℝ × ℝ) := ∑ i, ∑ j, f i j z
  have hf (i j : ι) : Integrable (f i j) μ :=
    (show Integrable (lossDensity ((x i:ℝ)-x j)) μ from loss_integrable _).const_mul _
  have hi : IntegrableOn (fun z => -F z) panel :=
    (integrable_finset_sum _ (fun i _ => integrable_finset_sum _ (fun j _ => hf i j))).neg
  have hc : ContinuousOn (fun z => -F z) panel := by
    apply ContinuousOn.neg
    apply continuousOn_finset_sum
    intro i _
    apply continuousOn_finset_sum
    intro j _
    exact continuousOn_const.mul (loss_continuous _)
  have he : (∫ z in panel, F z) = ∑ i, ∑ j, a i*a j*loss ((x i:ℝ)-x j) := by
    unfold F
    rw [integral_finset_sum _ (fun i _ => integrable_finset_sum _ (fun j _ => hf i j))]
    refine Finset.sum_congr rfl ?_
    intro i _
    rw [integral_finset_sum _ (fun j _ => hf i j)]
    exact Finset.sum_congr rfl fun j _ => integral_const_mul _ _
  have hv (z) : F z = weight z.1 z.2 / (8*sin z.1) *
      quadratic a (fun i => x i) (wave z) := by
    unfold F f lossDensity quadratic
    simp only [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have h : 0 ≤ᶠ[ae (volume.restrict panel)] (fun z => -F z) := by
    filter_upwards [ae_restrict_mem panel_open.measurableSet] with z hz
    have hp := panel_sine hz
    change 0 ≤ -F z
    rw [hv]
    exact neg_nonneg.mpr (mul_nonpos_of_nonneg_of_nonpos
      (div_nonneg (weight_nonneg _ _) (by positivity)) (zero_mass_sign _ _ ha))
  rw [← he, ← neg_pos, ← integral_neg, setIntegral_pos_iff_support_of_nonneg_ae h hi]
  obtain ⟨t,ht,ht'⟩ := central_witness x hx ha hn
  have hz : (t,(0:ℝ)) ∈ panel := ⟨ht,by norm_num⟩
  have hw : 0 < weight t 0 := by
    rw [weight_decomposition]
    simp only [zero_mul, sub_zero]
    positivity
  have hs := panel_sine hz
  have hm : 0 < -F (t,0) := by
    rw [hv, show wave (t,0) = 2*t by simp [wave]]
    exact neg_pos.mpr (mul_neg_of_pos_of_neg (div_pos hw (mul_pos (by norm_num) hs)) ht')
  have ho := hc.isOpen_inter_preimage panel_open (isOpen_Ioi (a := 0))
  apply lt_of_lt_of_le (ho.measure_pos volume ⟨(t,0),hz,hm⟩)
  exact measure_mono fun z h' => ⟨(show 0 < -F z from h'.2).ne',h'.1⟩

end LargeZExchange.Shells
