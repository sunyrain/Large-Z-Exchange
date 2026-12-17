import LargeZExchange.Screening
import LargeZExchange.Trajectory

/-! Radial screening on punctured space and the joint scalar coefficient.
The spectral trace estimates are separate hypotheses in Annuli. -/

noncomputable section
namespace LargeZExchange.Flux
open Set Filter MeasureTheory Real
open scoped Topology

/-- Endpoint data for the screened potential V(r) = -H(r)/r. -/
structure Screen where
  H : ℝ → ℝ
  D : ℝ → ℝ
  DD : ℝ → ℝ
  first : ∀ r : ℝ, 0 < r → HasDerivAt H (D r) r
  second : ∀ r : ℝ, 0 < r → HasDerivAt D (DD r) r
  continuous : ContinuousOn DD (Ioi 0)
  origin : Tendsto H (𝓝[>] 0) (𝓝 1)
  inner : Tendsto (fun r => r*D r) (𝓝[>] 0) (𝓝 0)
  decay : Tendsto H atTop (𝓝 0)
  outer : Tendsto (fun r => r*D r) atTop (𝓝 0)

def field (P : Screen) (r : ℝ) := P.H r - r*P.D r

def laplacian (P : Screen) (r : ℝ) := -P.DD r / r

def integral (P : Screen) (a b : ℝ) :=
  4*π * ∫ r in a..b, r^2 * laplacian P r

theorem potential_deriv (P : Screen) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (fun x => -P.H x / x) (field P r / r^2) r := by
  convert (P.first r hr).neg.div (hasDerivAt_id' r) hr.ne' using 1
  unfold field
  simp only [Pi.neg_apply]
  ring

theorem field_deriv (P : Screen) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (field P) (r^2 * laplacian P r) r := by
  convert (P.first r hr).sub ((hasDerivAt_id' r).mul (P.second r hr)) using 1
  unfold laplacian
  field_simp
  ring

theorem shell (P : Screen) {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    integral P a b = 4*π * (field P b - field P a) := by
  have hs : uIcc a b ⊆ Ioi 0 := fun _ hx => lt_of_lt_of_le (lt_min ha hb) hx.1
  have hc : ContinuousOn (fun r => r^2 * laplacian P r) (uIcc a b) := by
    intro r hr
    have hp : 0 < r := hs hr
    exact ((continuous_id.pow 2).continuousWithinAt (x := r) (s := uIcc a b)).mul
      (((P.continuous.mono hs r hr).neg).div continuousWithinAt_id hp.ne')
  rw [integral, intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun r hr => field_deriv P (hs hr)) hc.intervalIntegrable]

/-- Arbitrary coupled limits of both radii give the ordinary punctured flux. -/
theorem limit (P : Screen) {ι : Type*} {l : Filter ι} {a b : ι → ℝ}
    (ha : Tendsto a l (𝓝[>] 0)) (hb : Tendsto b l atTop) :
    Tendsto (fun i => integral P (a i) (b i)) l (𝓝 (-4*π)) := by
  have hi : Tendsto (field P) (𝓝[>] 0) (𝓝 1) := by
    simpa only [sub_zero] using P.origin.sub P.inner
  have ho : Tendsto (field P) atTop (𝓝 0) := by
    simpa only [sub_zero] using P.decay.sub P.outer
  have h := ((ho.comp hb).sub (hi.comp ha)).const_mul (4*π)
  rw [show (4*π:ℝ)*(0-1) = -4*π by ring] at h
  apply h.congr'
  filter_upwards [ha.eventually self_mem_nhdsWithin, hb.eventually (eventually_gt_atTop 0)]
    with i hai hbi
  exact (shell P hai hbi).symm

/-- Insert the near primitive, raw orbit finite part, Laplacian integral and
punctured flux before passing to their limits. -/
def combined (n f s q : ℝ) :=
  -(((n/2 + f)/π^3) * (4*π*log 2) * (2/log 2) + s*q/π^3)/3

theorem combined_exact : combined (1/48) (1/16) (1/36) (-4*π) = -17/(108*π^2) := by
  have hp := Real.pi_pos
  have hl := Real.log_pos (by norm_num : (1:ℝ) < 2)
  unfold combined
  field_simp
  ring

theorem combined_limit (W : Near.Window) (P : Screen) {ι : Type*} {l : Filter ι}
    {L δ R a b : ι → ℝ} (hL : Tendsto L l atTop) (hd : Tendsto δ l (𝓝[>] 0))
    (hR : Tendsto R l atTop) (ha : Tendsto a l (𝓝[>] 0)) (hb : Tendsto b l atTop) :
    Tendsto (fun i => combined (Near.average W (L i) / 12 - (-1/24))
        (∫ u in (1:ℝ)..2, W.w u * Kepler.finitePart (u * δ i))
        (Screening.smooth W (R i) / log (R i)) (integral P (a i) (b i)))
        l (𝓝 (-17/(108*π^2))) := by
  have hn := (Near.near_limit W).comp hL
  have hf := (Kepler.trajectory_smooth_limit W.cont W.positive W.mass).comp hd
  have hs := (Screening.smooth_log_coefficient W).comp hR
  have hq := limit P ha hb
  rw [← combined_exact]
  exact (((((((hn.div_const 2).add hf).div_const (π^3)).mul_const (4*π*log 2)).mul_const
    (2/log 2)).add ((hs.mul hq).div_const (π^3))).neg).div_const 3

end LargeZExchange.Flux
