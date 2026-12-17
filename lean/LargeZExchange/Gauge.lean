import LargeZExchange.Flux
import LargeZExchange.Radial

/-! Compact radial tests of a divergence. The multiplier is log(1+1/p)
with 1/p = exp(L) U. The integrated energy is left unchanged. -/

noncomputable section
namespace LargeZExchange.Gauge
open Set Real MeasureTheory Filter
open scoped Topology

/-- φ is constant one up to a and zero beyond b. Only the transition matters. -/
structure Test where
  a : ℝ
  b : ℝ
  ha : 0 < a
  hab : a ≤ b
  φ : ℝ → ℝ
  hφ : Continuous φ
  zero : φ 0 = 1
  range : ∀ x, 0 < x → φ x ∈ Icc (0:ℝ) 1
  d : ℝ → ℝ
  der : ∀ x ∈ Icc a b, HasDerivAt φ (d x) x
  continuous : ContinuousOn d (Icc a b)
  inner : φ a = 1
  outer : φ b = 0

def mass (P : Flux.Screen) (W : Test) :=
  1 - Flux.field P W.a -
    ∫ x in W.a..W.b, W.φ x * (x^2 * Flux.laplacian P x)

def weight (P : Flux.Screen) (W : Test) (x : ℝ) := W.d x * Flux.field P x

theorem weight_continuous (P : Flux.Screen) (W : Test) :
    ContinuousOn (weight P W) (Icc W.a W.b) := by
  apply W.continuous.mul
  intro x hx
  exact (Flux.field_deriv P (W.ha.trans_le hx.1)).continuousAt.continuousWithinAt

theorem weight_integral (P : Flux.Screen) (W : Test) :
    (∫ x in W.a..W.b, weight P W x) = mass P W - 1 := by
  have hs : Icc W.a W.b ⊆ Ioi 0 := fun _ hx => W.ha.trans_le hx.1
  have hd : ContinuousOn (fun x => x^2 * Flux.laplacian P x) (Icc W.a W.b) := by
    intro x hx
    have hp : 0 < x := hs hx
    exact ((continuous_id.pow 2).continuousWithinAt (x := x) (s := Icc W.a W.b)).mul
      (((P.continuous.mono hs x hx).neg).div continuousWithinAt_id hp.ne')
  have h := intervalIntegral.integral_mul_deriv_eq_deriv_mul
    (fun x hx => W.der x (by rwa [uIcc_of_le W.hab] at hx))
    (fun x hx => Flux.field_deriv P (hs (by rwa [uIcc_of_le W.hab] at hx)))
    (W.continuous.intervalIntegrable_of_Icc W.hab) (hd.intervalIntegrable_of_Icc W.hab)
  rw [W.inner, W.outer] at h
  unfold weight mass
  linarith

def logWeight (U : ℝ → ℝ) (L x : ℝ) := log (1 + exp L * U x)

theorem log_remainder {U : ℝ → ℝ} {x : ℝ} (hu : 0 < U x) (L : ℝ) :
    logWeight U L x - L = log (U x + exp (-L)) := by
  have hp : 0 < U x + exp (-L) := by positivity
  rw [logWeight, show 1 + exp L * U x = exp L * (U x + exp (-L)) by
    rw [mul_add, ← exp_add, add_neg_cancel, exp_zero, add_comm], log_mul (exp_pos _).ne'
      hp.ne', log_exp, add_sub_cancel_left]

theorem uniform_remainder (W : Test) {U : ℝ → ℝ} (hc : ContinuousOn U (Icc W.a W.b))
    (hp : ∀ x ∈ Icc W.a W.b, 0 < U x) :
    ∃ C : ℝ, ∀ L : ℝ, 0 ≤ L → ∀ x ∈ Icc W.a W.b, |logWeight U L x - L| ≤ C := by
  obtain ⟨a, ha, hmin⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.mpr W.hab) hc
  obtain ⟨b, _, hmax⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr W.hab) hc
  refine ⟨max (-log (U a)) (log (U b + 1)), ?_⟩
  intro L hL x hx
  have hlo : U a ≤ U x + exp (-L) :=
    (hmin hx).trans (le_add_of_nonneg_right (exp_pos _).le)
  have hup : U x + exp (-L) ≤ U b + 1 :=
    add_le_add (hmax hx) (exp_le_one_iff.mpr (neg_nonpos.mpr hL))
  rw [log_remainder (hp _ hx), abs_le]
  exact ⟨(neg_le.mp (le_max_left _ _)).trans (log_le_log (hp _ ha) hlo),
    (log_le_log ((hp _ ha).trans_le hlo) hup).trans (le_max_right _ _)⟩

/-- The shift of the normalized exchange quotient in weak form.
The angular factor and L = (2/3) log Z give -4/L. -/
def shift (P : Flux.Screen) (W : Test) (U : ℝ → ℝ) (L : ℝ) :=
  -4 * ((∫ x in W.a..W.b, weight P W x * logWeight U L x) / L)

theorem shift_limit (P : Flux.Screen) (W : Test) {U : ℝ → ℝ}
    (hc : ContinuousOn U (Icc W.a W.b)) (hp : ∀ x ∈ Icc W.a W.b, 0 < U x) :
    Tendsto (shift P W U) atTop (𝓝 (4*(1-mass P W))) := by
  obtain ⟨C, hC⟩ := uniform_remainder W hc hp
  have hw := weight_continuous P W
  have hi := hw.intervalIntegrable_of_Icc W.hab (μ := volume)
  have hh := hw.abs.intervalIntegrable_of_Icc W.hab (μ := volume)
  have hl : Tendsto (fun L => (∫ x in W.a..W.b, weight P W x * logWeight U L x) / L)
      atTop (𝓝 (mass P W-1)) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
      (g := fun L => (∫ x in W.a..W.b, |weight P W x| * C) / L) _
      (tendsto_const_nhds.div_atTop tendsto_id)
    filter_upwards [eventually_gt_atTop (0:ℝ)] with L hL
    have hg : ContinuousOn (logWeight U L) (Icc W.a W.b) := by
      apply (continuousOn_const.add (continuousOn_const.mul hc)).log
      intro x hx
      have := hp x hx
      positivity
    have hsub : ‖∫ x in W.a..W.b, weight P W x * logWeight U L x - weight P W x * L‖ ≤
        ∫ x in W.a..W.b, |weight P W x| * C := by
      apply intervalIntegral.norm_integral_le_of_norm_le W.hab _ (hh.mul_const C)
      apply Eventually.of_forall
      intro x hx
      rw [norm_eq_abs, ← mul_sub, abs_mul]
      exact mul_le_mul_of_nonneg_left (hC L hL.le x ⟨hx.1.le, hx.2⟩) (abs_nonneg _)
    rw [intervalIntegral.integral_sub ((hw.mul hg).intervalIntegrable_of_Icc W.hab)
      (hi.mul_const _), intervalIntegral.integral_mul_const, weight_integral] at hsub
    have eq (v : ℝ) : v/L - (mass P W - 1) = (v - (mass P W - 1) * L) / L := by
      field_simp
    rw [eq, norm_eq_abs, abs_div, abs_of_pos hL]
    rw [norm_eq_abs] at hsub
    exact div_le_div_of_nonneg_right hsub hL.le
  rw [show 4*(1-mass P W) = -4*(mass P W-1) by ring]
  exact hl.const_mul (-4)

/-- Multiplication by a normalized inner weight preserves all row bounds. -/
def localize (P : GGA.Profile) (W : Test) : GGA.Profile where
  W x := W.φ x * P.W x
  S := P.S
  continuousW := W.hφ.mul P.continuousW
  continuousS := P.continuousS
  W0 := by simp [W.zero, P.W0]
  S0 := P.S0
  C := P.C
  Cpos := P.Cpos
  positive x hx := mul_nonneg (W.range x hx).1 (P.positive x hx)
  bound x hx := (mul_le_of_le_one_left (P.positive x hx) (W.range x hx).2).trans (P.bound x hx)
  decay x hx := (mul_le_mul_of_nonneg_right (mul_le_of_le_one_left (P.positive x hx)
    (W.range x hx).2) hx.le).trans (P.decay x hx)
  screen x hx := (mul_le_of_le_one_left (P.positive x hx) (W.range x hx).2).trans (P.screen x hx)

def inverseScale (P : GGA.Profile) (x : ℝ) := x/(GGA.A * P.S x)

/-- With the unmodified integral the inner weight captures all of 17.
After the divergence it captures 21 minus four times the screening mass. -/
theorem localized_target (P : GGA.Profile) (H : Flux.Screen) (W : Test)
    (hs : ∀ x, 0 < x → 0 < P.S x) (R : GGA.Response) (hR : R.g 0 = 17/81) :
    Tendsto (fun Z => GGA.correction (localize P W) R Z / log Z) atTop (𝓝 17) ∧
    Tendsto (fun Z => GGA.correction (localize P W) R Z / log Z +
      shift H W (inverseScale P) (2*log Z/3)) atTop (𝓝 (21-4*mass H W)) := by
  have h := GGA.radial_limit (localize P W) R
  rw [hR, show (81:ℝ)*(17/81) = 17 by norm_num] at h
  have ha := GGA.A_pos
  have hc : ContinuousOn (inverseScale P) (Icc W.a W.b) :=
    continuousOn_id.div (continuousOn_const.mul P.continuousS.continuousOn)
      (fun _ hx => (mul_pos ha (hs _ (W.ha.trans_le hx.1))).ne')
  have hp (x : ℝ) (hx : x ∈ Icc W.a W.b) : 0 < inverseScale P x :=
    div_pos (W.ha.trans_le hx.1) (mul_pos ha (hs x (W.ha.trans_le hx.1)))
  have ht : Tendsto (fun Z => 2*log Z/3) atTop atTop :=
    (tendsto_log_atTop.const_mul_atTop (by norm_num : (0:ℝ) < 2)).atTop_div_const (by norm_num)
  refine ⟨h, ?_⟩
  rw [show (21:ℝ)-4*mass H W = 17+4*(1-mass H W) by ring]
  exact h.add ((shift_limit H W hc hp).comp ht)

end LargeZExchange.Gauge
