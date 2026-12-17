import LargeZExchange.Uniform

/-! B2 §7. Logarithmically many annuli, with separate fixed, joint and
terminal regimes. The inputs are local estimates for a triangular array.
No uniform rate in the fixed-annulus limits is needed. -/

noncomputable section
namespace LargeZExchange.Annuli
open Filter Real
open scoped Topology BigOperators

/-- A summable radial envelope plus a uniformly small error per annulus.
All entries have already been divided by the global scale. -/
theorem sum_vanishes {m : ℕ → ℕ} {r : ℕ → ℕ → ℝ} {d : ℕ → ℝ}
    (hm : Tendsto m atTop atTop) (hd : Summable d)
    (fixed : ∀ j, Tendsto (fun n => r n j) atTop (𝓝 0))
    (joint : ∀ δ : ℝ, 0 < δ → ∃ k : ℕ, ∀ᶠ n in atTop, ∀ j,
      k ≤ j → j < m n - k → |r n j| ≤ δ / (m n : ℝ) + d j)
    (terminal : ∀ k, Tendsto (fun n =>
      ∑ j ∈ Finset.Ico (m n - k) (m n), r n j) atTop (𝓝 0)) :
    Tendsto (fun n => ∑ j ∈ Finset.range (m n), r n j) atTop (𝓝 0) := by
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  let δ := ε/6
  have hδ : 0 < δ := by unfold δ; positivity
  obtain ⟨k, hk⟩ := joint δ hδ
  obtain ⟨k₀, hk₀⟩ := eventually_atTop.1 (Metric.tendsto_nhds.1
    hd.tendsto_sum_tsum_nat δ hδ)
  let K := max k k₀
  have hK : k ≤ K := le_max_left _ _
  have hK₀ : k₀ ≤ K := le_max_right _ _
  have hf : Tendsto (fun n => ∑ j ∈ Finset.range K, r n j) atTop (𝓝 0) := by
    simpa using tendsto_finset_sum (Finset.range K) (fun j _ => fixed j)
  filter_upwards [hk, hm.eventually (eventually_ge_atTop (K+K+1)),
    Metric.tendsto_nhds.1 hf δ hδ, Metric.tendsto_nhds.1 (terminal K) δ hδ]
    with n hbound hn hfirst hlast
  have hmn : 0 < (m n : ℝ) := by exact_mod_cast (show 0 < m n by omega)
  have hmK : K ≤ m n - K := by omega
  have htail : ∑ j ∈ Finset.Ico K (m n-K), d j < 2*δ := by
    have h₁ := hk₀ K hK₀
    have h₂ := hk₀ (m n-K) (hK₀.trans hmK)
    rw [Real.dist_eq, abs_lt] at h₁ h₂
    rw [Finset.sum_Ico_eq_sub d hmK]
    linarith [h₁.1, h₂.2]
  have hmiddle : |∑ j ∈ Finset.Ico K (m n-K), r n j| < 3*δ := by
    refine (Finset.abs_sum_le_sum_abs _ _).trans_lt ?_
    refine (Finset.sum_le_sum (s := Finset.Ico K (m n-K))
      (g := fun j => δ/(m n : ℝ) + d j) ?_).trans_lt ?_
    · intro j hj
      have h := Finset.mem_Ico.mp hj
      exact hbound j (hK.trans h.1) (h.2.trans_le (Nat.sub_le_sub_left hK _))
    rw [Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul, Nat.card_Ico]
    have hc : ((m n - K - K : ℕ) : ℝ) ≤ (m n : ℝ) :=
      Nat.cast_le.mpr (by omega)
    have hlen := mul_le_mul_of_nonneg_right hc (show 0 ≤ δ/(m n : ℝ) by positivity)
    have he : (m n : ℝ) * (δ/(m n : ℝ)) = δ := by field_simp
    linarith
  rw [Real.dist_eq, sub_zero] at hfirst hlast ⊢
  rw [← Finset.sum_range_add_sum_Ico (r n) (Nat.sub_le (m n) K),
    ← Finset.sum_range_add_sum_Ico (r n) hmK]
  have hh := abs_lt.mp hfirst
  have hl := abs_lt.mp hlast
  have hi := abs_lt.mp hmiddle
  rw [abs_lt]
  unfold δ at hh hl hi
  constructor <;> linarith [hh.1, hh.2, hl.1, hl.2, hi.1, hi.2]

def rate : ℝ := 2/(3*log 2)
def count (Z : ℕ) : ℕ := ⌊rate * log (Z:ℝ)⌋₊
def annulus : ℝ := annular (1/16) * (4*π*log 2)

theorem log_charge : Tendsto (fun Z : ℕ => log (Z:ℝ)) atTop atTop :=
  Real.tendsto_log_atTop.comp tendsto_natCast_atTop_atTop

theorem rate_pos : 0 < rate := by
  have h := Real.log_pos (by norm_num : (1:ℝ) < 2)
  unfold rate
  positivity

theorem count_top : Tendsto count atTop atTop :=
  tendsto_nat_floor_atTop.comp (log_charge.const_mul_atTop rate_pos)

theorem count_ratio : Tendsto (fun Z : ℕ => (count Z : ℝ) / log (Z:ℝ)) atTop (𝓝 rate) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  apply squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _)
    (g := fun Z : ℕ => 1 / log (Z:ℝ)) _ (tendsto_const_nhds.div_atTop log_charge)
  filter_upwards [log_charge.eventually (eventually_gt_atTop 0)] with Z hz
  have hp : 0 < log (Z:ℝ) := hz
  have hu : (count Z:ℝ) ≤ rate * log (Z:ℝ) := Nat.floor_le (mul_pos rate_pos hp).le
  have hl : rate * log (Z:ℝ) < (count Z:ℝ) + 1 := Nat.lt_floor_add_one _
  rw [Real.norm_eq_abs, show (count Z:ℝ) / log (Z:ℝ) - rate =
    ((count Z:ℝ) - rate * log (Z:ℝ)) / log (Z:ℝ) by field_simp,
    abs_div, abs_of_pos hp]
  apply div_le_div_of_nonneg_right _ hp.le
  rw [abs_le]
  constructor <;> linarith

/-- The signed contribution per unit of TF screening mass, in physical units. -/
def flux : ℝ := -4/(108*π^2)

def error (part : ℕ → ℕ → ℝ) (mass : ℕ → ℝ) (Z j : ℕ) :=
  part Z j - (annulus / log (Z:ℝ) + mass j * flux)

/-- Local data sufficient for the screened model. Each part is already divided
by Z log Z. The mass is the integral of -ΔV/(4π) against the same radial weight.
The terminal estimate includes the last finitely many annuli near the nucleus.
The innermost ball can be absorbed in the exterior remainder. -/
structure Inputs (Q : ℕ → ℝ) where
  part : ℕ → ℕ → ℝ
  outer : ℕ → ℝ
  mass : ℕ → ℝ
  outside : ℝ
  d : ℕ → ℝ
  summable : Summable d
  partition : HasSum mass (1 - outside)
  split : ∀ᶠ Z in atTop, Q Z / scale Z =
    outer Z + ∑ j ∈ Finset.range (count Z), part Z j
  exterior : Tendsto outer atTop (𝓝 (outside * flux))
  fixed : ∀ j, Tendsto (fun Z => part Z j) atTop (𝓝 (mass j * flux))
  joint : ∀ δ : ℝ, 0 < δ → ∃ k : ℕ, ∀ᶠ Z in atTop, ∀ j,
    k ≤ j → j < count Z - k → |error part mass Z j| ≤ δ / (count Z : ℝ) + d j
  terminal : ∀ k, Tendsto (fun Z =>
    ∑ j ∈ Finset.Ico (count Z - k) (count Z), error part mass Z j) atTop (𝓝 0)

theorem coefficient (b : ℝ) :
    b * flux + (rate * annulus + (1 - b) * flux + 0) = scaled (1/16) := by
  have hπ := Real.pi_pos
  have hlog : 0 < log 2 := Real.log_pos (by norm_num)
  unfold rate annulus flux scaled
  field_simp
  ring

/-- B2 §7 reduced to local inputs. This is a summation theorem. Establishing
the hypotheses for the physical spectral projector still requires analysis. -/
theorem projector_of_local {Q : ℕ → ℝ} (H : Inputs Q) :
    Tendsto (fun Z => Q Z / scale Z) atTop (𝓝 (scaled (1/16))) := by
  have hfixed (j : ℕ) : Tendsto (fun Z => error H.part H.mass Z j) atTop (𝓝 0) := by
    have ha : Tendsto (fun Z : ℕ => annulus / log (Z:ℝ)) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop log_charge
    simpa only [zero_add, sub_self] using
      (H.fixed j).sub (ha.add (tendsto_const_nhds (x := H.mass j * flux)))
  have he := sum_vanishes count_top H.summable hfixed H.joint H.terminal
  have hm := (H.partition.tendsto_sum_nat.comp count_top).mul_const flux
  have h := H.exterior.add (((count_ratio.mul_const annulus).add hm).add he)
  rw [coefficient] at h
  apply h.congr'
  filter_upwards [H.split] with Z hZ
  rw [hZ]
  simp only [Function.comp_apply, error, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    Finset.sum_const, Finset.card_range, nsmul_eq_mul, ← Finset.sum_mul]
  ring

end LargeZExchange.Annuli

namespace LargeZExchange
open Filter Real
open scoped Topology

/-- A second route to (I) starting from the annular estimates, (T) and (G). -/
theorem uniform_exchange_of_annuli_T_G {A : ℕ → Type*} [∀ n, Nonempty (A n)]
    (E L X : (Z : ℕ) → A Z → ℝ) (Q : ℕ → ℝ) (h : Annuli.Inputs Q)
    (hT : ∀ s : (Z : ℕ) → A Z, Tendsto (fun Z =>
      ((X Z (s Z) - L Z (s Z)) - Q Z) / scale Z) atTop (𝓝 0))
    (hG : ∀ s : (Z : ℕ) → A Z, Tendsto (fun Z =>
      (-E Z (s Z) - X Z (s Z)) / scale Z) atTop (𝓝 0)) :
    Tendsto (fun Z => ⨆ a : A Z,
      |(E Z a - (-L Z a)) / scale Z + 17/(108*π^2)|) atTop (𝓝 0) :=
  uniform_exchange_of_B_T_G E L X Q (Annuli.projector_of_local h) hT hG

end LargeZExchange
