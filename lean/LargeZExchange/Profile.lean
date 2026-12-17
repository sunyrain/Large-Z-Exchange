import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith

/-! The leading term of (F) in logarithmic coordinates. The profile need
only satisfy explicit inequalities. No shell density or spectral estimate
is used. The result applies to more than the Padé family. -/

noncomputable section
namespace LargeZExchange.GGA
open Filter Set MeasureTheory Real
open scoped Topology

/-- With x the TF radius, W = H D² and S = D²/H. Only x > 0 is
sampled. One can extend both functions by 1 to the negative half-line. -/
structure Profile where
  W : ℝ → ℝ
  S : ℝ → ℝ
  continuousW : Continuous W
  continuousS : Continuous S
  W0 : W 0 = 1
  S0 : S 0 = 1
  C : ℝ
  Cpos : 0 < C
  positive : ∀ x, 0 < x → 0 ≤ W x
  bound : ∀ x, 0 < x → W x ≤ C
  decay : ∀ x, 0 < x → W x * x ≤ C
  screen : ∀ x, 0 < x → W x ≤ S x

/-- g(p) = (F(p)-1)/p with its continuous extension at zero. -/
structure Response where
  g : ℝ → ℝ
  continuous : Continuous g
  M : ℝ
  Mpos : 0 < M
  positive : ∀ p, 0 ≤ p → 0 ≤ g p
  bounded : ∀ p, 0 ≤ p → g p ≤ M
  saturated : ∀ p, 0 ≤ p → p*g p ≤ M

def A : ℝ := 9/32

theorem A_pos : 0 < A := by norm_num [A]

/-- L = (2/3) log Z, x = exp(-t L). -/
def argument (P : Profile) (L t : ℝ) :=
  A * exp (-((1-t)*L)) * P.S (exp (-(t*L)))

def row (P : Profile) (R : Response) (L t : ℝ) :=
  P.W (exp (-(t*L))) * R.g (argument P L t)

theorem arg_nonneg (P : Profile) (L t : ℝ) : 0 ≤ argument P L t := by
  have ha := A_pos
  have hx := exp_pos (-(t*L))
  exact mul_nonneg (by positivity) ((P.positive _ hx).trans (P.screen _ hx))

theorem row_nonneg (P : Profile) (R : Response) (L t : ℝ) : 0 ≤ row P R L t :=
  mul_nonneg (P.positive _ (exp_pos _)) (R.positive _ (arg_nonneg P L t))

theorem row_bounded (P : Profile) (R : Response) (L t : ℝ) : row P R L t ≤ P.C*R.M :=
  mul_le_mul (P.bound _ (exp_pos _)) (R.bounded _ (arg_nonneg P L t))
    (R.positive _ (arg_nonneg P L t)) P.Cpos.le

theorem left_bound (P : Profile) (R : Response) (L t : ℝ) :
    row P R L t ≤ P.C*R.M*exp (t*L) := by
  have h : P.W (exp (-(t*L))) ≤ P.C*exp (t*L) := by
    rw [← div_inv_eq_mul P.C (exp (t*L)), ← exp_neg, le_div_iff₀ (exp_pos _)]
    exact P.decay _ (exp_pos _)
  apply (mul_le_mul h (R.bounded _ (arg_nonneg P L t))
    (R.positive _ (arg_nonneg P L t)) (mul_nonneg P.Cpos.le (exp_pos _).le)).trans_eq
  ring

theorem right_bound (P : Profile) (R : Response) (L t : ℝ) :
    row P R L t ≤ (R.M/A)*exp ((1-t)*L) := by
  have h := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left
    (P.screen _ (exp_pos (-(t*L)))) (mul_pos A_pos (exp_pos (-((1-t)*L)))).le)
    (R.positive _ (arg_nonneg P L t))
  have hs := h.trans (R.saturated _ (arg_nonneg P L t))
  rw [← div_inv_eq_mul, div_div, ← exp_neg, le_div_iff₀ (mul_pos A_pos (exp_pos _))]
  unfold row
  exact le_trans (le_of_eq (by ring)) hs

def majorant (P : Profile) (R : Response) (t : ℝ) :=
  (P.C*R.M) * (Iic (0:ℝ)).indicator exp t +
  ((P.C*R.M + R.M/A)*exp 1) * (Ioi (0:ℝ)).indicator (fun a => exp (-a)) t

theorem integrable_majorant (P : Profile) (R : Response) : Integrable (majorant P R) := by
  have h₁ := (integrable_indicator_iff measurableSet_Iic).mpr (integrableOn_exp_Iic 0)
  have h₂ := (integrable_indicator_iff measurableSet_Ioi).mpr (integrableOn_exp_neg_Ioi 0)
  exact (h₁.const_mul _).add (h₂.const_mul _)

theorem uniform_bound (P : Profile) (R : Response) {L : ℝ} (hL : 1 ≤ L) (t : ℝ) :
    ‖row P R L t‖ ≤ majorant P R t := by
  have ha := A_pos
  have hc := P.Cpos
  have hm := R.Mpos
  rw [Real.norm_eq_abs, abs_of_nonneg (row_nonneg _ _ _ _), majorant]
  by_cases ht : t ≤ 0
  · rw [indicator_of_mem (mem_Iic.mpr ht), indicator_of_notMem
      (show t ∉ Ioi (0:ℝ) by exact not_lt.mpr ht), mul_zero, add_zero]
    exact (left_bound P R L t).trans (mul_le_mul_of_nonneg_left
      (exp_le_exp.mpr (by nlinarith)) (by positivity))
  rw [indicator_of_notMem (show t ∉ Iic (0:ℝ) from ht),
    indicator_of_mem (mem_Ioi.mpr (lt_of_not_ge ht)), mul_zero, zero_add, mul_assoc,
    ← exp_add]
  by_cases ht' : t ≤ 1
  · refine (row_bounded P R L t).trans ?_
    exact le_mul_of_one_le_right (by positivity)
      (Real.one_le_exp_iff.mpr (by linarith : 0 ≤ 1 + -t)) |>.trans'
        (le_add_of_nonneg_right (by positivity))
  refine (right_bound P R L t).trans ?_
  exact mul_le_mul (le_add_of_nonneg_left (by positivity)) (exp_le_exp.mpr (by nlinarith))
    (exp_pos _).le (by positivity)

theorem left_limit (P : Profile) (R : Response) {t : ℝ} (ht : t < 0) :
    Tendsto (fun L => row P R L t) atTop (𝓝 0) := by
  have h : Tendsto (fun L : ℝ => exp (t*L)) atTop (𝓝 0) := by
    simpa only [Function.comp_def, id_eq, neg_mul, neg_neg] using
      (tendsto_exp_neg_atTop_nhds_zero.comp
        (tendsto_id.const_mul_atTop (neg_pos.mpr ht)))
  exact squeeze_zero' (Eventually.of_forall fun L => row_nonneg P R L t)
    (Eventually.of_forall fun L => left_bound P R L t)
    (by simpa using h.const_mul (P.C*R.M))

theorem right_limit (P : Profile) (R : Response) {t : ℝ} (ht : 1 < t) :
    Tendsto (fun L => row P R L t) atTop (𝓝 0) := by
  have h : Tendsto (fun L : ℝ => exp ((1-t)*L)) atTop (𝓝 0) := by
    simpa only [Function.comp_def, id_eq, neg_mul, neg_neg] using
      (tendsto_exp_neg_atTop_nhds_zero.comp
        (tendsto_id.const_mul_atTop (neg_pos.mpr (sub_neg.mpr ht))))
  exact squeeze_zero' (Eventually.of_forall fun L => row_nonneg P R L t)
    (Eventually.of_forall fun L => right_bound P R L t)
    (by simpa using h.const_mul (R.M/A))

theorem middle_limit (P : Profile) (R : Response) {t : ℝ} (ht : t ∈ Ioo (0:ℝ) 1) :
    Tendsto (fun L => row P R L t) atTop (𝓝 (R.g 0)) := by
  have hx : Tendsto (fun L : ℝ => exp (-(t*L))) atTop (𝓝 0) :=
    tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop ht.1)
  have he : Tendsto (fun L : ℝ => exp (-((1-t)*L))) atTop (𝓝 0) :=
    tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop (sub_pos.mpr ht.2))
  have hi : Tendsto (fun L => argument P L t) atTop (𝓝 0) := by
    simpa only [mul_zero, zero_mul] using
      (he.const_mul A).mul ((P.continuousS.tendsto 0).comp hx)
  have h := ((P.continuousW.tendsto 0).comp hx).mul ((R.continuous.tendsto 0).comp hi)
  rw [P.W0, one_mul] at h
  exact h

/-- Normalized positive exchange correction in the log-radius variable. -/
def coefficient (P : Profile) (R : Response) (L : ℝ) := 81 * ∫ t, row P R L t

theorem coefficient_limit (P : Profile) (R : Response) :
    Tendsto (coefficient P R) atTop (𝓝 (81 * R.g 0)) := by
  let target := (Ioo (0:ℝ) 1).indicator (fun _ => R.g 0)
  have h : Tendsto (fun L => ∫ t, row P R L t) atTop (𝓝 (∫ t, target t)) := by
    apply tendsto_integral_filter_of_dominated_convergence (majorant P R)
    · apply Eventually.of_forall
      intro L
      have hw := P.continuousW
      have hs := P.continuousS
      have hg := R.continuous
      apply Continuous.aestronglyMeasurable
      unfold row argument
      fun_prop
    · filter_upwards [eventually_ge_atTop (1:ℝ)] with L hL
      exact Eventually.of_forall (uniform_bound P R hL)
    · exact integrable_majorant P R
    have hne (a : ℝ) : ∀ᵐ t ∂(volume : Measure ℝ), t ≠ a := by simp [ae_iff]
    filter_upwards [hne 0, hne 1] with t h0 h1
    by_cases hm : t ∈ Ioo (0:ℝ) 1
    · rw [show target t = R.g 0 by exact indicator_of_mem hm _]
      exact middle_limit P R hm
    rw [show target t = 0 by exact indicator_of_notMem hm _]
    rcases lt_or_gt_of_ne h0 with ht | ht
    · exact left_limit P R ht
    exact right_limit P R (lt_of_le_of_ne (le_of_not_gt (fun h => hm ⟨ht, h⟩)) h1.symm)
  have he : (∫ t, target t) = R.g 0 := by
    unfold target
    rw [integral_indicator measurableSet_Ioo,
      setIntegral_const, Real.volume_real_Ioo]
    norm_num
  rw [he] at h
  exact h.const_mul 81

end LargeZExchange.GGA
