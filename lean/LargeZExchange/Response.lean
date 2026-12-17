import LargeZExchange.Inverse

/-! The oscillator response constraint and a bounded Pauli-variable
correction. These are scalar implications after the oscillatory limits. -/

noncomputable section
namespace LargeZExchange.Response
open Real

def factor (F Fp Fu Fuu : ℝ) := F+9/2*Fp+5/2*Fu+25*Fuu

theorem second_order (F Fp Fu Fuu : ℝ) :
    (2/9*F + (5-4/3*(10/3))*Fu + (10/3)^2/2*Fuu + Fp)/(2/9)
       = factor F Fp Fu Fuu := by unfold factor; ring

theorem gradient_sign {μ L : ℝ} (hm : 0 < μ) (hl : L < 0) :
    (factor 1 μ 0 0-1)*L < 0 ∧ 0 < -L := by
  exact ⟨mul_neg_of_pos_of_neg (by unfold factor; linarith) hl,neg_pos.mpr hl⟩

theorem target_unique (μ c : ℝ) :
    factor 1 μ 0 (-2*c) = 0 ↔ c = (1+9/2*μ)/50 := by
  unfold factor
  constructor <;> intro h <;> linarith

theorem calibrated :
    factor 1 (17/81) 0 0 = 35/18 ∧ factor 1 (17/81) 0 (-2*(7/180)) = 0 := by
  norm_num [factor]

def shape (a : ℝ) := 64*a^2*(a-1)^2/(1+a)^6

def response (F p a : ℝ) := F - 7/180 * shape a / (1+p)^2

theorem shape_factor {a : ℝ} (ha : 0 ≤ a) :
    let v := ((a-1)/(1+a))^2
    shape a = 4*v*(1-v)^2 := by
  dsimp only
  unfold shape
  field_simp
  ring

theorem shape_range {a : ℝ} (ha : 0 ≤ a) :
    0 ≤ shape a ∧ shape a ≤ 16/27 := by
  constructor
  · unfold shape; positivity
  let v := ((a-1)/(1+a))^2
  have hv : v ≤ 1 := by
    unfold v
    rw [div_pow, div_le_one (by positivity)]
    nlinarith
  have he : 16/27 - 4*v*(1-v)^2 = 4/27*(3*v-1)^2*(4-3*v) := by ring
  rw [shape_factor ha]
  change 4*v*(1-v)^2 ≤ 16/27
  exact sub_nonneg.mp (he.symm ▸
    mul_nonneg (mul_nonneg (by norm_num) (sq_nonneg _)) (by linarith : 0 ≤ 4-3*v))

theorem shape_boundary : shape 0 = 0 ∧ shape 1 = 0 := by norm_num [shape]

theorem preserved (F p : ℝ) : response F p 0 = F ∧ response F p 1 = F := by
  simp [response,shape_boundary.1,shape_boundary.2]

theorem response_range {F p a κ : ℝ} (ha : 0 ≤ a) (hp : 0 ≤ p)
    (hl : 1 ≤ F) (hu : F ≤ 1+κ) :
    1187/1215 ≤ response F p a ∧ response F p a ≤ 1+κ := by
  have hs := shape_range ha
  have hd : 1 ≤ (1+p)^2 := by nlinarith
  have hn : 0 ≤ 7/180 * shape a := by linarith [hs.1]
  have he := div_le_self hn hd
  unfold response
  exact ⟨by linarith [hs.2], (sub_le_self _ (div_nonneg hn (sq_nonneg _))).trans hu⟩

theorem shape_curvature : HasDerivAt (fun a => deriv shape a) 2 1 := by
  let g (a : ℝ) := (64*(2*a)*(a-1)^2+64*a^2*(2*(a-1)))/(1+a)^6
                          -64*a^2*(a-1)^2*(6*(1+a)^5)/(1+a)^12
  have hg (a : ℝ) (ha : 0 < a) : deriv shape a = g a := by
    have e : HasDerivAt shape (g a) a := by
      unfold shape g
      convert ((((hasDerivAt_id' a).pow 2).const_mul 64).mul
        (((hasDerivAt_id' a).sub_const 1).pow 2)).div
          (((hasDerivAt_id' a).const_add 1).pow 6) (by change (1+a)^6 ≠ 0; positivity) using 1
      simp only [Pi.pow_apply, Pi.mul_apply]
      field_simp
      ring
    exact e.deriv
  have ht : HasDerivAt g 2 1 := by
    unfold g
    let a := hasDerivAt_id' (1:ℝ)
    have b := a.sub_const 1
    have c := a.const_add 1
    have d := (((a.const_mul 2).const_mul 64).mul (b.pow 2)).add
      (((a.pow 2).const_mul 64).mul (b.const_mul 2))
    have e := ((((a.pow 2).const_mul 64).mul (b.pow 2)).mul
      ((c.pow 5).const_mul 6))
    convert (d.div (c.pow 6) (by norm_num)).sub (e.div (c.pow 12) (by norm_num)) using 1
    norm_num
  apply ht.congr_of_eventuallyEq
  filter_upwards [lt_mem_nhds (by norm_num : (0:ℝ) < 1)] with a ha
  exact hg a ha

end LargeZExchange.Response
