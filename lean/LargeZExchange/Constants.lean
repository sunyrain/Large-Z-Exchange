import LargeZExchange.Regularity
import Mathlib.MeasureTheory.Group.Integral

/-! Convergence of the two independent constants in (F). Both are
written in log coordinates with the split fixed at zero. -/

noncomputable section
namespace LargeZExchange.GGA
open Set Real MeasureTheory Filter
open scoped Topology

/-- The extra estimates used for the order-Z term. The product W S is
D⁴, so its large-radius bound needs no lower estimate on H. -/
structure Core (P : Profile) where
  K : ℝ
  pos : 0 < K
  W : ∀ x, 0 < x → x ≤ 1 → |P.W x - 1| ≤ K*x
  S : ∀ x, 0 < x → x ≤ 1 → 1 ≤ P.S x ∧ P.S x - 1 ≤ K*x
  tail : ∀ x, 1 < x → P.W x * P.S x ≤ K

def kernel (u : ℝ) := A * exp (-u)
def shape (P : Profile) (v : ℝ) :=
  P.W (exp v) - (Iic (0:ℝ)).indicator (fun _ => (1:ℝ)) v
def remainder (R : Response) (u : ℝ) :=
  R.g (kernel u) - (Ioi (0:ℝ)).indicator (fun _ => R.g 0) u

def shapeConstant (P : Profile) := ∫ v, shape P v
def responseConstant (R : Response) := ∫ u, remainder R u
def offset (P : Profile) (R : Response) :=
  (243/2:ℝ) * (R.g 0 * shapeConstant P + responseConstant R)

def envelope (a b t : ℝ) :=
  a * (Iic (0:ℝ)).indicator exp t +
  b * (Ioi (0:ℝ)).indicator (fun u => exp (-u)) t

theorem envelope_integrable (a b : ℝ) : Integrable (envelope a b) := by
  have h₁ := (integrable_indicator_iff measurableSet_Iic).mpr (integrableOn_exp_Iic 0)
  have h₂ := (integrable_indicator_iff measurableSet_Ioi).mpr (integrableOn_exp_neg_Ioi 0)
  exact (h₁.const_mul a).add (h₂.const_mul b)

theorem envelope_left (a b : ℝ) {v : ℝ} (hv : v ≤ 0) : envelope a b v = a*exp v := by
  simp [envelope, hv, not_lt.mpr hv]

theorem envelope_right (a b : ℝ) {v : ℝ} (hv : 0 < v) : envelope a b v = b*exp (-v) := by
  simp [envelope, hv, not_le.mpr hv]

theorem kernel_pos (u : ℝ) : 0 < kernel u := mul_pos A_pos (exp_pos _)

variable {P : Profile} {R : Response}

theorem shape_integrable (H : Core P) : Integrable (shape P) := by
  have hm : Measurable (shape P) :=
    (P.continuousW.measurable.comp Real.measurable_exp).sub
      (measurable_const.indicator measurableSet_Iic)
  refine (envelope_integrable H.K P.C).mono' hm.aestronglyMeasurable ?_
  apply Eventually.of_forall
  intro v
  rw [Real.norm_eq_abs, shape]
  rcases le_or_gt v 0 with hv | hv
  · rw [envelope_left _ _ hv, indicator_of_mem (mem_Iic.mpr hv)]
    exact H.W _ (exp_pos v) (Real.exp_le_one_iff.mpr hv)
  rw [envelope_right _ _ hv, indicator_of_notMem (show v ∉ Iic 0 from not_le.mpr hv),
    sub_zero, abs_of_nonneg (P.positive _ (exp_pos _)), exp_neg, ← div_eq_mul_inv,
    le_div_iff₀ (exp_pos _)]
  exact P.decay _ (exp_pos _)

theorem remainder_integrable (T : Regular R) : Integrable (remainder R) := by
  have hc : Continuous kernel := by unfold kernel; fun_prop
  have hm : Measurable (remainder R) :=
    (R.continuous.comp hc).measurable.sub (measurable_const.indicator measurableSet_Ioi)
  refine (envelope_integrable (R.M/A) (T.K*A)).mono' hm.aestronglyMeasurable ?_
  apply Eventually.of_forall
  intro u
  rw [Real.norm_eq_abs, remainder]
  have hu := (kernel_pos u).le
  rcases le_or_gt u 0 with h | h
  · rw [envelope_left _ _ h, indicator_of_notMem (show u ∉ Ioi 0 from not_lt.mpr h),
      sub_zero, abs_of_nonneg (R.positive _ hu), ← div_inv_eq_mul, div_div, ← exp_neg,
      ← kernel, le_div_iff₀ (kernel_pos u), mul_comm]
    exact R.saturated _ hu
  rw [envelope_right _ _ h, indicator_of_mem (mem_Ioi.mpr h), mul_assoc]
  exact T.origin hu

/-- The integrand in logarithmic radius, with L = (2/3) log Z. -/
def densityRow (P : Profile) (R : Response) (L v : ℝ) :=
  P.W (exp v) * R.g (kernel (v+L) * P.S (exp v))

theorem log_integral (P : Profile) (R : Response) (L : ℝ) :
    (∫ x in Ioi (0:ℝ), radialIntegrand P R L x) = ∫ v, densityRow P R L v := by
  have him : exp '' univ = Ioi 0 := by
    ext x
    constructor
    · rintro ⟨v, _, rfl⟩
      exact exp_pos _
    intro hx
    exact ⟨log x, mem_univ _, exp_log hx⟩
  rw [← him, integral_image_eq_integral_abs_deriv_smul MeasurableSet.univ
    (fun v _ => (Real.hasDerivAt_exp v).hasDerivWithinAt) Real.exp_injective.injOn,
    setIntegral_univ]
  congr 1
  ext v
  have he : A*exp (-L)/exp v = kernel (v+L) := by
    rw [mul_div_assoc, ← exp_sub, kernel, show -L-v = -(v+L) by ring]
  rw [smul_eq_mul, abs_of_pos (exp_pos _), radialIntegrand, he, densityRow,
    mul_div_cancel₀ _ (exp_pos _).ne']

end LargeZExchange.GGA
