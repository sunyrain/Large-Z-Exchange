import LargeZExchange.Enhancement
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! Change of variable from the radial integral in (F) to the real line.
The absolute Jacobian matters because increasing t decreases the radius. -/

noncomputable section
namespace LargeZExchange.GGA
open Set Real MeasureTheory Filter
open scoped Topology

def radius (L t : ℝ) := exp (-(t*L))
def radialIntegrand (P : Profile) (R : Response) (L x : ℝ) :=
  P.W x * R.g (A * exp (-L) / x * P.S x) / x
def correction (P : Profile) (R : Response) (Z : ℝ) :=
  (243/2 : ℝ) * ∫ x in Ioi (0:ℝ), radialIntegrand P R (2*log Z/3) x

theorem radius_deriv (L t : ℝ) :
    HasDerivAt (radius L) (radius L t * (-L)) t := by
  exact ((hasDerivAt_id' t).mul_const L).neg.exp.congr_deriv (by simp [radius])

theorem radius_inj {L : ℝ} (hL : 0 < L) : InjOn (radius L) univ := by
  intro t _ u _ h
  exact mul_right_cancel₀ hL.ne' (neg_injective (Real.exp_injective h))

theorem radius_image {L : ℝ} (hL : 0 < L) : radius L '' univ = Ioi 0 := by
  ext x
  constructor
  · rintro ⟨t, _, rfl⟩
    exact exp_pos _
  intro hx
  refine ⟨-log x/L, mem_univ _, ?_⟩
  rw [radius, div_mul_cancel₀ _ hL.ne', neg_neg, exp_log hx]

theorem radial_jacobian (P : Profile) (R : Response) {L : ℝ} (hL : 0 < L) :
    (fun t => |radius L t * (-L)| • radialIntegrand P R L (radius L t)) =
      fun t => L * row P R L t := by
  ext t
  have hp : 0 < radius L t := exp_pos _
  have he : A*exp (-L) / radius L t = A*exp (-((1-t)*L)) := by
    rw [mul_div_assoc, radius, ← Real.exp_sub, show -L - -(t*L) = -((1-t)*L) by ring]
  rw [smul_eq_mul, abs_mul, abs_neg, abs_of_pos hp, abs_of_pos hL, radialIntegrand, he]
  change radius L t * L * (row P R L t / radius L t) = _
  field_simp

theorem radial_integrable (P : Profile) (R : Response) {L : ℝ} (hL : 1 ≤ L) :
    IntegrableOn (radialIntegrand P R L) (Ioi 0) := by
  have hl : 0 < L := by linarith
  have hc : Continuous (row P R L) := by
    have hw := P.continuousW
    have hs := P.continuousS
    have hg := R.continuous
    unfold row argument
    fun_prop
  have hi : Integrable (row P R L) :=
    (integrable_majorant P R).mono' hc.aestronglyMeasurable
      (Eventually.of_forall (uniform_bound _ _ hL))
  rw [← radius_image hl, integrableOn_image_iff_integrableOn_abs_deriv_smul
      MeasurableSet.univ (fun t _ => (radius_deriv L t).hasDerivWithinAt) (radius_inj hl),
    radial_jacobian P R hl, integrableOn_univ]
  exact hi.const_mul L

theorem radial_eq (P : Profile) (R : Response) {Z : ℝ} (hZ : 1 < Z) :
    correction P R Z / log Z = coefficient P R (2*log Z/3) := by
  have hz := Real.log_pos hZ
  let L := 2*log Z/3
  have hl : 0 < L := by unfold L; positivity
  rw [correction, ← radius_image hl, integral_image_eq_integral_abs_deriv_smul
      MeasurableSet.univ (fun t _ => (radius_deriv L t).hasDerivWithinAt) (radius_inj hl),
      setIntegral_univ]
  change (243/2:ℝ) * (∫ t, |radius L t * (-L)| • radialIntegrand P R L (radius L t)) /
    log Z = coefficient P R L
  rw [radial_jacobian P R hl, integral_const_mul, coefficient]
  unfold L
  field_simp
  ring

theorem radial_limit (P : Profile) (R : Response) :
    Tendsto (fun Z => correction P R Z / log Z) atTop (𝓝 (81 * R.g 0)) := by
  have h : Tendsto (fun Z => 2*log Z/3) atTop atTop :=
    (tendsto_log_atTop.const_mul_atTop (by norm_num : (0:ℝ) < 2)).atTop_div_const (by norm_num)
  apply ((coefficient_limit P R).comp h).congr'
  filter_upwards [eventually_gt_atTop (1:ℝ)] with Z hz
  exact (radial_eq P R hz).symm

theorem integer_target (P : Profile) {κ b : ℝ} (hk : 0 < κ) (hb : 0 ≤ b) :
    Tendsto (fun Z : ℕ => correction P (pade (by norm_num : (0:ℝ) < 17/81) hk hb) Z /
      log (Z:ℝ)) atTop (𝓝 17) := by
  have h := (radial_limit P (pade (by norm_num : (0:ℝ) < 17/81) hk hb)).comp
    (tendsto_natCast_atTop_atTop (R := ℝ))
  norm_num [pade, response_zero] at h
  exact h

end LargeZExchange.GGA
