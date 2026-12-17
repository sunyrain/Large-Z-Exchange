import LargeZExchange.Radial

/-! The kinetic indicator in the exploratory exchange model can vary with
charge and position. A measurable convex interpolation between factors at the
same slope has the same leading coefficient on every admissible profile. -/

noncomputable section
namespace LargeZExchange.GGA
open Set Filter Real MeasureTheory
open scoped Topology

/-- The endpoint response functions are ordered, including the common slope at zero. -/
theorem curvature_order {μ κ b c p : ℝ} (hμ : 0 < μ) (hκ : 0 < κ) (hb : 0 ≤ b)
    (hbc : b ≤ c) (hp : 0 ≤ p) : response μ κ b p ≤ response μ κ c p := by
  rcases hp.eq_or_lt with rfl | hp
  · simp [response_zero]
  rcases hbc.eq_or_lt with rfl | hbc
  · exact le_rfl
  have h := factor_strict_curvature hμ hκ hp hb hbc
  rw [factor_eq hμ hκ hb hp.le, factor_eq hμ hκ (hb.trans hbc.le) hp.le] at h
  exact (lt_of_mul_lt_mul_left (lt_of_add_lt_add_left h) hp.le).le

/-- A direct expression for the interpolation increment, avoiding cancellation
in the numerical implementation for very small p. -/
theorem increment_formula {μ κ b p : ℝ} (hμ : 0 < μ) (hκ : 0 < κ)
    (hb : 0 ≤ b) (hp : 0 ≤ p) :
    factor μ κ b p - factor μ κ 0 p =
      κ*b*(μ*p/κ)^2 / ((1+μ*p/κ) * (1+μ*p/κ+b*(μ*p/κ)^2)) := by
  unfold factor
  rw [zero_mul, add_zero]
  have h : 0 < 1+μ*p/κ := by positivity
  have hi : 0 < 1+μ*p/κ+b*(μ*p/κ)^2 := by positivity
  field_simp
  ring

structure Indicator where
  z : ℝ → ℝ → ℝ
  measurable : ∀ Z, Measurable (z Z)
  range : ∀ Z x, x ∈ Ioi (0:ℝ) → z Z x ∈ Icc (0:ℝ) 1

def mix (P : Profile) (R S : Response) (I : Indicator) (Z x : ℝ) :=
  (1-I.z Z x) * radialIntegrand P R (2*log Z/3) x +
    I.z Z x * radialIntegrand P S (2*log Z/3) x

theorem radial_nonnegative (P : Profile) (R : Response) (L : ℝ) {x : ℝ} (hx : 0 < x) :
    0 ≤ radialIntegrand P R L x := by
  have hs := (P.positive _ hx).trans (P.screen _ hx)
  have ha := A_pos
  exact div_nonneg (mul_nonneg (P.positive _ hx) (R.positive _ (by positivity))) hx.le

theorem mix_bounds (P : Profile) (R S : Response) (I : Indicator)
    (hrs : ∀ p, 0 ≤ p → R.g p ≤ S.g p) (Z : ℝ) {x : ℝ} (hx : 0 < x) :
    radialIntegrand P R (2*log Z/3) x ≤ mix P R S I Z x ∧
      mix P R S I Z x ≤ radialIntegrand P S (2*log Z/3) x := by
  have hs := (P.positive _ hx).trans (P.screen _ hx)
  have ha := A_pos
  have he : radialIntegrand P R (2*log Z/3) x ≤ radialIntegrand P S (2*log Z/3) x :=
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left (hrs _ (by positivity))
      (P.positive _ hx)) hx.le
  have hz := I.range Z x hx
  unfold mix
  constructor
  · linarith [mul_le_mul_of_nonneg_left he hz.1]
  linarith [mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hz.2)]

theorem mix_integrable (P : Profile) (R S : Response) (I : Indicator)
    (hrs : ∀ p, 0 ≤ p → R.g p ≤ S.g p) {Z : ℝ} (hZ : 1 ≤ 2*log Z/3) :
    IntegrableOn (mix P R S I Z) (Ioi 0) := by
  refine (radial_integrable P S hZ).mono' ?_ ?_
  · have hw := P.continuousW.measurable
    have hs := P.continuousS.measurable
    have hr := R.continuous.measurable
    have ht := S.continuous.measurable
    have hz := I.measurable Z
    unfold mix radialIntegrand
    apply Measurable.aestronglyMeasurable
    fun_prop
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
  have h := mix_bounds P R S I hrs Z (show 0 < x from hx)
  rw [Real.norm_eq_abs, abs_of_nonneg ((radial_nonnegative P R _ hx).trans h.1)]
  exact h.2

def mixedCorrection (P : Profile) (R S : Response) (I : Indicator) (Z : ℝ) :=
  (243/2:ℝ) * ∫ x in Ioi (0:ℝ), mix P R S I Z x

theorem interpolation_limit (P : Profile) (R S : Response) (I : Indicator)
    (hrs : ∀ p, 0 ≤ p → R.g p ≤ S.g p) (h0 : R.g 0 = S.g 0) :
    Tendsto (fun Z => mixedCorrection P R S I Z / log Z) atTop (𝓝 (81*R.g 0)) := by
  have h := radial_limit P S
  rw [← h0] at h
  have bounds : ∀ᶠ Z : ℝ in atTop, correction P R Z / log Z ≤
      mixedCorrection P R S I Z / log Z ∧
      mixedCorrection P R S I Z / log Z ≤ correction P S Z / log Z := by
    filter_upwards [Real.tendsto_log_atTop.eventually (eventually_ge_atTop 2)] with Z hz
    have hl : 1 ≤ 2*log Z/3 := by linarith
    have hn : 0 ≤ log Z := by linarith
    have hi := mix_integrable P R S I hrs hl
    constructor
    · apply div_le_div_of_nonneg_right _ hn
      apply mul_le_mul_of_nonneg_left _ (by norm_num : (0:ℝ) ≤ 243/2)
      apply integral_mono_ae (radial_integrable P R hl) hi
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
      exact (mix_bounds P R S I hrs Z hx).1
    apply div_le_div_of_nonneg_right _ hn
    apply mul_le_mul_of_nonneg_left _ (by norm_num : (0:ℝ) ≤ 243/2)
    apply integral_mono_ae hi (radial_integrable P S hl)
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with x hx
    exact (mix_bounds P R S I hrs Z hx).2
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le' (radial_limit P R) h
    (bounds.mono fun _ h => h.1) (bounds.mono fun _ h => h.2)

theorem kinetic_target (P : Profile) (I : Indicator) {κ b : ℝ} (hk : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun Z => mixedCorrection P
      (pade (by norm_num : (0:ℝ) < 17/81) hk (le_refl 0))
      (pade (by norm_num : (0:ℝ) < 17/81) hk hb) I Z / log Z) atTop (𝓝 17) := by
  have hm : (0:ℝ) < 17/81 := by norm_num
  have h := interpolation_limit P (pade hm hk (le_refl 0)) (pade hm hk hb) I
    (fun _ hp => curvature_order hm hk (le_refl 0) hb hp) (by simp [pade, response_zero])
  norm_num [pade, response_zero] at h
  exact h

end LargeZExchange.GGA
