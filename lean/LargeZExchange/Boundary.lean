import LargeZExchange.Kernel

/-! The moving boundary in B3 §3.1, with W = 4/e. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set

def lower (W z : ℝ) := ((W - 2*z) - Real.sqrt ((W - 2*z)^2 - 4)) / 2
def upper (W z : ℝ) := ((W - 2*z) + Real.sqrt ((W - 2*z)^2 - 4)) / 2

theorem root_sum (W z : ℝ) : lower W z + upper W z = W - 2*z := by
  unfold lower upper
  ring

theorem root_product {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1 : ℝ) 1) :
    lower W z * upper W z = 1 := by
  have hat : 4 ≤ W - 2*z := by linarith [hz.2]
  have hd : 0 ≤ (W - 2*z)^2 - 4 := by nlinarith
  unfold lower upper
  nlinarith [Real.sq_sqrt hd]

/-- Exact characterization of the sharp displacement cutoff in flattened coordinates. -/
theorem inside_iff {W z w : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1 : ℝ) 1) (hw : 0 < w) :
    w + 1/w < W - 2*z ↔ lower W z < w ∧ w < upper W z := by
  have hle : lower W z ≤ upper W z := by
    unfold lower upper
    linarith [Real.sqrt_nonneg ((W - 2*z)^2 - 4)]
  have hmul : (w - lower W z)*(w - upper W z) = w^2 - (W - 2*z)*w + 1 := by
    linear_combination -w * root_sum W z + root_product hW hz
  rw [← lt_sub_iff_add_lt', div_lt_iff₀ hw]
  constructor
  · intro h
    have hneg : (w - lower W z)*(w - upper W z) < 0 := by linarith
    rcases mul_neg_iff.mp hneg with hpos | hneg'
    · exact ⟨by linarith [hpos.1], by linarith [hpos.2]⟩
    · linarith [hneg'.1, hneg'.2]
  · rintro ⟨ha, hb⟩
    linarith [mul_neg_of_pos_of_neg (sub_pos.mpr ha) (sub_neg.mpr hb)]

theorem root_bounds {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1 : ℝ) 1) :
    0 ≤ lower W z ∧ lower W z ≤ 2/W ∧
    W - 3 ≤ upper W z ∧ upper W z ≤ W + 3 := by
  have hb : 2 ≤ upper W z := by
    unfold upper
    linarith [hz.2, Real.sqrt_nonneg ((W - 2*z)^2 - 4)]
  have hp := root_product hW hz
  have hs := root_sum W z
  have ha : 0 ≤ lower W z := by
    by_contra! h
    linarith [mul_neg_of_neg_of_pos h (by linarith : 0 < upper W z)]
  have ha' : lower W z ≤ 1 := by nlinarith
  have hbw : W - 3 ≤ upper W z := by linarith [hz.2]
  refine ⟨ha, ?_, hbw, by linarith [hz.1]⟩
  rw [le_div_iff₀ (by linarith : 0 < W)]
  nlinarith [mul_le_mul_of_nonneg_left (show W ≤ 2 * upper W z by linarith) ha]

/-- The linear term is odd. The constant -2 comes from the product of the two roots. -/
def boundary (W z : ℝ) : ℝ := (-4*W*z + 4*z^2 - 2) / 64

def slice (W z : ℝ) : ℝ := ∫ w in lower W z..upper W z, kernel w z

theorem slice_continuous (W : ℝ) : Continuous (slice W) := by
  have ha : Continuous (lower W) := by unfold lower; fun_prop
  have hb : Continuous (upper W) := by unfold upper; fun_prop
  have he : slice W = fun z => primitive (upper W z) z - primitive (lower W z) z :=
    funext fun z => integral_kernel _ _ z
  rw [he]
  exact (primitive_continuous hb).sub (primitive_continuous ha)

/-- A pointwise identity before the z integration. No root expansion is assumed. -/
theorem slice_identity {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1 : ℝ) 1) :
    slice W z - (primitive W z + boundary W z) =
      remainder (upper W z) z - remainder W z - remainder (lower W z) z -
        (lower W z)^2/32 := by
  have he : (lower W z)^2 + (upper W z)^2 = (W - 2*z)^2 - 2 := by
    have hs := congrArg (fun x : ℝ => x^2) (root_sum W z)
    dsimp at hs
    nlinarith [root_product hW hz]
  rw [slice, integral_kernel]
  unfold primitive boundary
  linarith

/-- Uniform over the full angular interval, including both radial endpoints. -/
theorem slice_error {W z : ℝ} (hW : 6 ≤ W) (hz : z ∈ Icc (-1 : ℝ) 1) :
    |slice W z - (primitive W z + boundary W z)| ≤ 6/W := by
  obtain ⟨ha, ha', hb, hb'⟩ := root_bounds hW hz
  have hlo := abs_le.mp (remainder_small ha hz)
  have hhi := abs_le.mp (remainder_large hW hb hb' hz)
  have hw : 0 < W := by linarith
  have ha1 : lower W z ≤ 1 := ha'.trans ((div_le_iff₀ hw).mpr (by linarith))
  have ha2 : (lower W z)^2 ≤ 2/W := by nlinarith
  have hscale : 6/W = 2 * (3/W) ∧ 2/W = (2/3) * (3/W) := by constructor <;> ring
  rw [slice_identity hW hz, abs_le]
  constructor <;> linarith [sq_nonneg (lower W z), hlo.1, hlo.2, hhi.1, hhi.2, hscale.1, hscale.2]

end LargeZExchange.Kepler
