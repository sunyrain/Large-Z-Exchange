import LargeZExchange.LossIntegral
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.FinCases

/-! Fixed variance alone does not give a uniform coefficient when
probability moves to a distant cutoff. We compute the weighted logarithm
of the difference of two independent cutoffs exactly. -/

noncomputable section
namespace LargeZExchange.Shells
open Real Filter
open scoped Topology

def rare {M : ℕ} {v : ℝ} (hp : 0 < M) (hv : 0 < v) (hu : v ≤ (M:ℝ)^2) : Law (Fin 3) where
  J i := if i = 0 then -(M:ℤ) else if i = 1 then 0 else M
  p i := if i = 1 then 1-v/(M:ℝ)^2 else v/(2*(M:ℝ)^2)
  nonneg := by
    intro i
    split
    · exact sub_nonneg.mpr ((div_le_one (by positivity)).mpr hu)
    positivity
  mass := by
    simp [Fin.sum_univ_succ]
    field_simp
    ring

variable {M : ℕ} {v : ℝ} (hp : 0 < M) (hv : 0 < v) (hu : v ≤ (M:ℝ)^2)

theorem rare_mean : (rare hp hv hu).mean = 0 := by
  simp [Law.mean, rare, Fin.sum_univ_succ]

theorem rare_variance : (rare hp hv hu).variance = v := by
  rw [Law.variance, rare_mean]
  simp [Law.second, rare, Fin.sum_univ_succ]
  field_simp
  ring

def weightedLog {ι : Type} [Fintype ι] (p : Law ι) :=
  ∑ i, ∑ j, p.p i*p.p j*((p.J i:ℝ)-p.J j)^2 * log |(p.J i:ℝ)-p.J j|

def share {ι : Type} [Fintype ι] (p : Law ι) (n : ℝ) :=
  weightedLog p / (2*p.variance*log n)

theorem rare_weighted :
    weightedLog (rare hp hv hu) = 2*v*log M + (2*v^2/(M:ℝ)^2)*log 2 := by
  have h : 0 < (M:ℝ) := by exact_mod_cast hp
  have he : log (2*(M:ℝ)) = log 2 + log M := log_mul (by norm_num) h.ne'
  simp [weightedLog, rare, Fin.sum_univ_succ,
    show -(M:ℝ) - M = -(2*M:ℝ) by ring,
    he, ← two_mul]
  field_simp
  ring

theorem rare_share (n : ℝ) :
    share (rare hp hv hu) n = log M / log n + v * log 2 / ((M:ℝ)^2 * log n) := by
  rw [share, rare_variance, rare_weighted]
  by_cases hz : log n = 0
  · simp [hz]
  field_simp

theorem rare_limit {α : ℝ} (m : ℕ → ℕ) (hm : Tendsto m atTop atTop)
    (hpos : ∀ i, 0 < m i) (hle : ∀ i, v ≤ (m i:ℝ)^2)
    (h : Tendsto (fun i : ℕ => log (m i) / log i) atTop (𝓝 α)) :
    Tendsto (fun i : ℕ => share (rare (hpos i) hv (hle i)) i) atTop (𝓝 α) := by
  have hl := tendsto_log_atTop.comp (tendsto_natCast_atTop_atTop (R := ℝ))
  have ht := (tendsto_natCast_atTop_atTop (R := ℝ)).comp hm
  have h₂ : Tendsto (fun i => (m i:ℝ)^2*log i) atTop atTop :=
    ((tendsto_pow_atTop (by decide : 2 ≠ 0)).comp ht).atTop_mul_atTop₀ hl
  have h₃ := h.add (tendsto_const_nhds (x := v*log 2) |>.div_atTop h₂)
  simp only [add_zero] at h₃
  simpa only [rare_share] using h₃

theorem shift_limit {α C : ℝ} {B β : ℕ → ℝ}
    (h : Tendsto β atTop (𝓝 α))
    (hb : ∀ᶠ n : ℕ in atTop, |B n + 192*v*(1-β n)| ≤ C / log n) :
    Tendsto B atTop (𝓝 (-192*v*(1-α))) := by
  have h₁ : Tendsto (fun n => B n + 192*v*(1-β n)) atTop (𝓝 0) := by
    apply tendsto_iff_dist_tendsto_zero.mpr
    have hl := tendsto_log_atTop.comp (tendsto_natCast_atTop_atTop (R := ℝ))
    apply squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) _
      ((tendsto_const_nhds (x := C)).div_atTop hl)
    filter_upwards [hb] with n hn
    simpa only [Real.dist_eq, sub_zero] using hn
  have h₂ := h₁.sub ((h.const_sub 1).const_mul (192*v))
  simpa only [add_sub_cancel_right, zero_sub, neg_mul] using h₂

end LargeZExchange.Shells
