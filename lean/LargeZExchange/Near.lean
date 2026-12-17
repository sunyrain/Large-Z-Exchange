import LargeZExchange.Coefficient
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-! B1 §5.3. A sharp primitive and two integrations by parts in the
smooth cutoff variable. The error after averaging is O(1/L). -/

noncomputable section
namespace LargeZExchange.Near
open Filter Set Real MeasureTheory
open scoped Topology

/-- The weight represents -ζ' on [1,2]. -/
structure Window where
  w : ℝ → ℝ
  d : ℝ → ℝ
  dd : ℝ → ℝ
  dw : ∀ a, HasDerivAt w (d a) a
  d2w : ∀ a, HasDerivAt d (dd a) a
  hc : Continuous dd
  edges : ∀ a, a = 1 ∨ a = 2 → w a = 0 ∧ d a = 0
  positive : ∀ a ∈ Icc (1:ℝ) 2, 0 ≤ w a
  mass : (∫ a in (1:ℝ)..2, w a) = 1

theorem Window.cont (W : Window) : Continuous W.w :=
  continuous_iff_continuousAt.mpr fun a => (W.dw a).continuousAt

theorem Window.cont_d (W : Window) : Continuous W.d :=
  continuous_iff_continuousAt.mpr fun a => (W.d2w a).continuousAt

/-- The integral of the final derivative in B1 is written as an
endpoint difference. In particular sinc(0) contributes exactly one. -/
def primitive (u : ℝ) :=
  (∫ t in (0:ℝ)..u, -t*cos (2*t) + sin (2*t)) + sinc (2*u) - sinc 0

theorem primitive_eq (u : ℝ) :
    primitive u = -u*sin (2*u)/2 - 3*cos (2*u)/4 - 1/4 + sinc (2*u) := by
  let f (t : ℝ) := -t*sin (2*t)/2 - 3*cos (2*t)/4
  have hd (t : ℝ) : HasDerivAt f (-t*cos (2*t) + sin (2*t)) t := by
    have ht := hasDerivAt_id' t
    have h := ht.const_mul 2
    convert ((ht.neg.mul h.sin).div_const 2).sub ((h.cos.const_mul 3).div_const 4) using 1
    simp only [Pi.neg_apply]
    ring
  have hc : Continuous (fun t : ℝ => -t*cos (2*t) + sin (2*t)) := by fun_prop
  rw [primitive, intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t)
    (hc.intervalIntegrable _ _), sinc_zero]
  simp only [f, mul_zero, cos_zero]
  ring

def average (W : Window) (L : ℝ) := ∫ a in (1:ℝ)..2, W.w a * primitive (a*L)

def envelope (W : Window) (a : ℝ) := (5*W.d a + a*W.dd a)/8 + W.w a/(2*a)

def edge (W : Window) (L a : ℝ) :=
  a*W.w a*cos (2*(a*L))/4 - (4*W.w a + a*W.d a)*sin (2*(a*L))/(8*L)

def oscillation (W : Window) (L a : ℝ) :=
  W.w a * (-a*L*sin (2*(a*L))/2 - 3*cos (2*(a*L))/4) -
    (5*W.d a + a*W.dd a)*sin (2*(a*L))/(8*L)

theorem edge_deriv (W : Window) {L : ℝ} (hL : 0 < L) (a : ℝ) :
    HasDerivAt (edge W L) (oscillation W L a) a := by
  have ha := hasDerivAt_id' a
  have h := (ha.mul_const L).const_mul 2
  convert (((ha.mul (W.dw a)).mul h.cos).div_const 4).sub
    (((((W.dw a).const_mul 4).add (ha.mul (W.d2w a))).mul h.sin).div_const (8*L)) using 1
  unfold oscillation
  simp only [Pi.add_apply, Pi.mul_apply]
  field_simp
  ring

theorem oscillation_integral (W : Window) {L : ℝ} (hL : 0 < L) :
    (∫ a in (1:ℝ)..2, oscillation W L a) = 0 := by
  have hc : Continuous (oscillation W L) := by
    have := W.cont
    have := W.cont_d
    have := W.hc
    unfold oscillation
    fun_prop
  have h₁ := W.edges 1 (Or.inl rfl)
  have h₂ := W.edges 2 (Or.inr rfl)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun a _ => edge_deriv W hL a)
    (hc.intervalIntegrable _ _)]
  simp [edge, h₁.1, h₁.2, h₂.1, h₂.2]

theorem envelope_continuous (W : Window) : ContinuousOn (envelope W) (Icc 1 2) := by
  have hw := W.cont
  have hd := W.cont_d
  have hd' := W.hc
  unfold envelope
  refine ContinuousOn.add (by fun_prop) (hw.continuousOn.div (by fun_prop) ?_)
  intro a ha
  linarith [ha.1]

theorem average_identity (W : Window) {L : ℝ} (hL : 0 < L) :
    average W L = -1/4 +
      (∫ a in (1:ℝ)..2, envelope W a * sin (2*(a*L))) / L := by
  have ho : Continuous (oscillation W L) := by
    have hw := W.cont
    have hd := W.cont_d
    have hd' := W.hc
    unfold oscillation
    fun_prop
  have hw := W.cont
  have he : ContinuousOn (fun a => envelope W a * sin (2*(a*L)) / L) (Icc 1 2) :=
    ((envelope_continuous W).mul (by fun_prop)).div_const _
  have h := (ho.sub (hw.div_const 4)).intervalIntegrable 1 2 (μ := volume)
  calc
    _ = ∫ a in (1:ℝ)..2,
          (oscillation W L a - W.w a/4) + envelope W a * sin (2*(a*L))/L := by
      apply intervalIntegral.integral_congr
      intro a ha
      rw [uIcc_of_le (by norm_num : (1:ℝ) ≤ 2)] at ha
      have hp : 0 < a := by linarith [ha.1]
      dsimp only
      rw [primitive_eq, sinc_of_ne_zero (by positivity)]
      unfold oscillation envelope
      field_simp
      ring
    _ = _ := by
      rw [intervalIntegral.integral_add h (he.intervalIntegrable_of_Icc (by norm_num)),
        intervalIntegral.integral_sub (ho.intervalIntegrable _ _)
          ((hw.div_const 4).intervalIntegrable _ _), oscillation_integral W hL,
          intervalIntegral.integral_div, W.mass, intervalIntegral.integral_div]
      ring

theorem average_error (W : Window) {L : ℝ} (hL : 0 < L) :
    |average W L - (-1/4)| ≤ (∫ a in (1:ℝ)..2, |envelope W a|) / L := by
  rw [average_identity W hL, add_sub_cancel_left, abs_div, abs_of_pos hL]
  apply div_le_div_of_nonneg_right _ hL.le
  rw [← Real.norm_eq_abs]
  refine intervalIntegral.norm_integral_le_of_norm_le (by norm_num) ?_
    ((envelope_continuous W).abs.intervalIntegrable_of_Icc (by norm_num))
  apply Eventually.of_forall
  intro a _
  rw [Real.norm_eq_abs, abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (abs_sin_le_one _)

theorem average_limit (W : Window) : Tendsto (average W) atTop (𝓝 (-1/4)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (g := fun L => (∫ a in (1:ℝ)..2, |envelope W a|) / L) _
    (tendsto_const_nhds.div_atTop tendsto_id)
  filter_upwards [eventually_gt_atTop (0:ℝ)] with L hL
  rw [Real.norm_eq_abs]
  exact average_error W hL

/-- B1 (9b), after inserting the diagonal LDA coefficient in the same units. -/
theorem near_limit (W : Window) :
    Tendsto (fun L => average W L / 12 - (-1/24)) atTop (𝓝 (1/48)) := by
  convert ((average_limit W).div_const 12).sub_const (-1/24) using 2
  norm_num

end LargeZExchange.Near
