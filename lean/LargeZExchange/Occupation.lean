import LargeZExchange.Rare

/-! Fixed particle number in a two-shell interpolation. The finite-part
model and semilocal tangent coefficient have distinct limits. No
assumption about the absolute filled-atom exchange enters these identities. -/

noncomputable section
namespace LargeZExchange.Shells
open Real Filter
open scoped Topology

def prefactor : ℝ := 16/(3*π^2)

theorem prefactor_pos : 0 < prefactor := by unfold prefactor; positivity

theorem normalization : 36*π^2*prefactor = 192 := by
  unfold prefactor
  field_simp
  norm_num

def moved (x : ℝ) := (x/(x+1))^2

theorem fixed_particles {x : ℝ} (hx : 0 < x) :
    2*x^2 = 2*(x+1)^2*moved x := by
  unfold moved
  field_simp

theorem moved_limit : Tendsto moved atTop (𝓝 1) := by
  have ht : Tendsto (fun x : ℝ => 1/(x+1)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_atTop_mono (f := id) (fun _ => le_add_of_nonneg_right zero_le_one) tendsto_id)
  have h := ((ht.const_sub 1).pow 2)
  simp only [sub_zero, one_pow] at h
  apply h.congr'
  filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
  unfold moved
  field_simp
  ring

theorem moved_log :
    Tendsto (fun x : ℝ => (1-moved x)^2 * log x) atTop (𝓝 0) := by
  apply squeeze_zero' _ _ ((tendsto_const_nhds (x := 4)).div_atTop tendsto_id)
  · filter_upwards [eventually_ge_atTop (1:ℝ)] with x hx
    exact mul_nonneg (sq_nonneg _) (log_nonneg hx)
  filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
  have hp : 0 < x := by linarith
  have hy : 0 ≤ 1-moved x := by
    unfold moved
    field_simp
    nlinarith
  have hb : 1-moved x ≤ 2/x := by
    unfold moved
    field_simp
    nlinarith
  apply le_trans (mul_le_mul (pow_le_pow_left₀ hy hb 2)
    (log_le_self hp.le) (log_nonneg hx.le) (sq_nonneg _))
  simp only [id_eq]
  field_simp
  norm_num

def traceMidpoint (C x : ℝ) :=
  -prefactor/4*((1-moved x)^2 * (log x+C-1) + 2*moved x*loss 1)

theorem trace_limit (C : ℝ) :
    Tendsto (traceMidpoint C) atTop (𝓝 (-prefactor*loss 1/2)) := by
  have hm := (moved_limit.const_sub 1).pow 2
  have h := ((moved_log.add (hm.mul_const (C-1))).add
    ((moved_limit.const_mul 2).mul_const (loss 1))).const_mul (-prefactor/4)
  convert h using 1
  · ext x
    unfold traceMidpoint
    ring
  norm_num
  ring

theorem trace_strict : -prefactor*loss 1/2 < 0 := by
  have hv := loss_positive (show (1:ℝ) ≤ 1 from le_rfl)
  have hp := prefactor_pos
  exact div_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (neg_neg_of_pos hp) hv) (by norm_num)

theorem kinetic_tangent (F Fu : ℝ) :
    (2/9*F-5/9*Fu)/(2/9) = F-5/2*Fu := by ring

theorem local_limit (F Fu : ℝ) :
    Tendsto (fun x : ℝ => prefactor/4*(1-moved x)^2*(F-5/2*Fu)) atTop (𝓝 0) := by
  simpa using ((((moved_limit.const_sub 1).pow 2).const_mul
    (prefactor/4)).mul_const (F-5/2*Fu))

end LargeZExchange.Shells
