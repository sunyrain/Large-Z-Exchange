import LargeZExchange.Smoothing

/-!
Restore the factors in B3 §3.2 and B2 §7. The annulus measure, counting
factor, near term and flux are the values supplied by the manuscript.
The results here evaluate this scalar model, not the spectral projector.
-/

noncomputable section
namespace LargeZExchange
open Filter Real Set
open scoped Topology

/-- K2 plus K3 in units with the factor r⁻³ removed. -/
def annular (s : ℝ) := 1/(96*π^3) + s/π^3

/-- Inner annuli, screening flux, and conversion from log(1/h) to log Z. -/
def scaled (s : ℝ) :=
  (annular s * (4*π*log 2) * (2/log 2) + (-4*π)/(36*π^3)) / 3

theorem restore_units {r k g : ℝ} (hr : 0 < r) (hk : k^2 = 2/r) (hg : g = 1/r^2)
    (s : ℝ) :
    g^2/(48*π^3*k^2) + k^2/(2*π^3*r^2)*s = annular s / r^3 := by
  rw [hk, hg]
  unfold annular
  have hπ := Real.pi_pos
  field_simp
  ring

theorem annular_exact : annular (1/16) = 7/(96*π^3) := by
  unfold annular
  have hπ := Real.pi_pos
  field_simp
  ring

theorem coulomb_exact :
    annular (1/16) * (4*π*log 2) * (2/log 2) / 3 = 21/(108*π^2) := by
  rw [annular_exact]
  have hπ := Real.pi_pos
  have hlog : 0 < log 2 := Real.log_pos (by norm_num)
  field_simp
  ring

theorem screening_exact : (-4*π)/(36*π^3) / 3 = -4/(108*π^2) := by
  have hπ := Real.pi_pos
  field_simp
  ring

theorem scaled_exact : scaled (1/16) = 17/(108*π^2) := by
  rw [scaled, add_div, coulomb_exact, screening_exact]
  ring

theorem scaled_sharp_limit :
    Tendsto (fun e => scaled (Kepler.sharp e)) (𝓝[>] 0) (𝓝 (17/(108*π^2))) := by
  have hc : Continuous scaled := by unfold scaled annular; fun_prop
  rw [← scaled_exact]
  exact (hc.tendsto _).comp Kepler.sharp_limit

/-- If weight = -ζ' and ζ(1) = 1, ζ(2) = 0, the averaging mass is one. -/
theorem cutoff_mass {ζ weight : ℝ → ℝ} (hw : Continuous weight)
    (hζ : ∀ a, HasDerivAt ζ (-weight a) a) (h₁ : ζ 1 = 1) (h₂ : ζ 2 = 0) :
    (∫ a in (1:ℝ)..2, weight a) = 1 := by
  have hd (a : ℝ) : HasDerivAt (fun t => -ζ t) (weight a) a := by
    simpa using (hζ a).neg
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun a _ => hd a)
    (hw.intervalIntegrable _ _), h₁, h₂]
  norm_num

/-- The smoothed scalar model has the same coefficient and the physical exchange sign. -/
theorem scaled_smooth_limit {ζ weight : ℝ → ℝ} (hw : Continuous weight)
    (hn : ∀ a ∈ Icc (1:ℝ) 2, 0 ≤ weight a) (hζ : ∀ a, HasDerivAt ζ (-weight a) a)
    (h₁ : ζ 1 = 1) (h₂ : ζ 2 = 0) :
    Tendsto (fun d => -scaled (Kepler.averaged weight d)) (𝓝[>] 0) (𝓝 (-17/(108*π^2))) := by
  have hc : Continuous scaled := by unfold scaled annular; fun_prop
  rw [neg_div, ← scaled_exact]
  exact ((hc.tendsto _).comp
    (Kepler.averaged_limit hw hn (cutoff_mass hw hζ h₁ h₂))).neg

end LargeZExchange
