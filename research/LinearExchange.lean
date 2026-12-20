import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.Choose
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Scalar arguments for Linear-Exchange.tex.

The two-parameter limit starts from the uniform approximation in section 7.
The other inputs include a derivative for the cosine integral, a third-order
time inversion, spherical second moments and the integrated TF flux.
The operator bounds and these analytic hypotheses are outside this file.
-/

noncomputable section
namespace LinearExchange
open Filter Topology Set Real

/-- Uniform comparison with any one cutoff when eta is sufficiently small.
No monotonicity or rate assumption on the positive function H is needed. -/
theorem finite_part (G C err H : ℝ → ℝ) (d : ℝ)
    (hH : ∀ M ≥ d, 0 < H M)
    (herr : Tendsto err atTop (𝓝 0))
    (comp : ∀ M ≥ d, ∀ η ∈ Ioo 0 (H M), dist (G η) (C M) ≤ err M) :
    ∃ L : ℝ, Tendsto G (𝓝[>] 0) (𝓝 L) ∧ Tendsto C atTop (𝓝 L) ∧
      ∀ M ≥ d, dist (C M) L ≤ err M ∧
        ∀ η ∈ Ioo 0 (H M), dist (G η) L ≤ 2 * err M := by
  have hc : Cauchy (map G (𝓝[>] 0)) := by
    refine Metric.cauchy_iff.mpr ⟨inferInstance, ?_⟩
    intro ε hε
    obtain ⟨M,hMd,hM⟩ := ((eventually_ge_atTop d).and
        (herr.eventually (eventually_lt_nhds (show 0 < ε/2 by linarith)))).exists
    refine ⟨G '' Ioo 0 (H M), image_mem_map (Ioo_mem_nhdsGT (hH M hMd)), ?_⟩
    rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩
    change err M < ε/2 at hM
    linarith [comp M hMd x hx, comp M hMd y hy, dist_triangle_right (G x) (G y) (C M)]
  obtain ⟨L,hL⟩ := cauchy_iff_exists_le_nhds.mp hc
  change Tendsto G (𝓝[>] 0) (𝓝 L) at hL
  have cl (M : ℝ) (hMd : M ≥ d) : dist (C M) L ≤ err M := by
    rw [dist_comm]
    apply le_of_tendsto (hL.dist (tendsto_const_nhds (x := C M)))
    exact eventually_of_mem (Ioo_mem_nhdsGT (hH M hMd)) (comp M hMd)
  refine ⟨L,hL,Metric.tendsto_nhds.mpr ?_,fun M hMd => ⟨cl M hMd, ?_⟩⟩
  · intro ε hε
    filter_upwards [eventually_ge_atTop d, herr.eventually (eventually_lt_nhds hε)]
      with M hMd hM
    exact (cl M hMd).trans_lt hM
  · intro η hη
    linarith [comp M hMd η hη, cl M hMd, dist_triangle (G η) (C M) L]

/-- Differential equation on the right branch of the TF curve. -/
theorem riccati {p v y δ : ℝ} (hp : p = 3 - δ) (hv : v = 12 - δ*y)
    (hd : 0 < δ) :
    (p + p^2 - v)/δ = y - 7 + δ ∧
    (-(3-p)*v/2 + y*(p + p^2 - v))/δ = y^2 - 7*y - 6 + 3*δ*y/2 := by
  rw [hp,hv]
  constructor <;> field_simp <;> ring

theorem riccati_gap {y δ : ℝ} (hd : δ ≤ 1/10)
    (hl : 7-δ ≤ y) (hu : y ≤ 7+1/4) :
    y^2 - 7*y - 6 + 3*δ*y/2 ≤ -1 := by
  have hy : 0 ≤ y := by linarith
  nlinarith [mul_le_mul_of_nonneg_right hu hy, mul_le_mul_of_nonneg_right hd hy]

def laplacianDensity (u : ℝ) : ℝ :=
  -2*u*((sin u-u*cos u)/u^3)*(u*sin u/18 + cos u/12)

def primitive (ci : ℝ → ℝ) (u : ℝ) : ℝ :=
  (log u - ci u - cos (2*u))/36 + sin (2*u)/(12*u)

/-- The function ci here is u ↦ Ci(2u). -/
theorem primitive_deriv {u : ℝ} (hu : 0 < u) (ci : ℝ → ℝ)
    (hci : HasDerivAt ci (cos (2*u)/u) u) :
    HasDerivAt (primitive ci) (laplacianDensity u) u := by
  have h := hasDerivAt_id' u
  have hd := h.const_mul 2
  convert ((((Real.hasDerivAt_log hu.ne').sub hci).sub hd.cos).div_const 36).add
    (hd.sin.div (h.const_mul 12) (by positivity)) using 1
  rw [laplacianDensity, sin_two_mul, cos_two_mul']
  field_simp
  linear_combination 216 * u * (sin_sq_add_cos_sq u)


def edge (a e t : ℝ) : ℝ :=
  ((1/t)^2 - (1/e)^2)/2 - a*(1/t - 1/e) - a/e

/-- Integrating t^(-3) - a t^(-2), with the odd pole removed. -/
theorem edge_remainder {a e v t : ℝ} (he : 0 < e)
    (ht : 1/t = 1/e + a + e*v) :
    edge a e t = v - a^2/2 + e^2*v^2/2 := by
  unfold edge
  rw [ht]
  field_simp
  ring

/-- The actual lower limit is e * (1 - a e + e² w(e)).
The cubic coefficient tends to 2a² - b. -/
theorem moving_cutoff (a b : ℝ) (w : ℝ → ℝ)
    (hw : Tendsto w (𝓝[>] 0) (𝓝 (2*a^2 - b))) :
    Tendsto (fun e => edge a e (e*(1-a*e + e^2*w e))) (𝓝[>] 0)
      (𝓝 (b - 3*a^2/2)) := by
  have e0 : Tendsto (fun x : ℝ => x) (𝓝[>] 0) (𝓝 0) := nhdsWithin_le_nhds
  let d (e : ℝ) := 1 - a*e + e^2*w e
  have hd : Tendsto d (𝓝[>] 0) (𝓝 1) := by
    simpa [d] using
      (tendsto_const_nhds (x := (1 : ℝ))).sub
        (e0.const_mul a) |>.add ((e0.pow 2).mul hw)
  let v (e : ℝ) := (a^2 - w e - a*e*w e)/d e
  have hv : Tendsto v (𝓝[>] 0) (𝓝 (b - a^2)) := by
    have h := (((tendsto_const_nhds (x := a^2)).sub hw).sub
        ((e0.const_mul a).mul hw)).div hd one_ne_zero
    convert h using 2
    ring
  have h := (hv.sub (tendsto_const_nhds (x := a^2/2))).add
      (((e0.pow 2).mul (hv.pow 2)).div_const 2)
  have h' : Tendsto (fun e => v e - a^2/2 + e^2*(v e)^2/2)
      (𝓝[>] 0) (𝓝 (b - 3*a^2/2)) := by
    convert h using 2
    ring
  apply h'.congr'
  filter_upwards [self_mem_nhdsWithin, hd.eventually (eventually_ne_nhds one_ne_zero)]
    with e he hne
  change 0 < e at he
  change d e ≠ 0 at hne
  symm
  apply edge_remainder he
  change 1/(e*d e) = 1/e + a + e*v e
  unfold v
  field_simp
  unfold d
  ring

/-- Spherical moments expressed using G = |grad U|²/k² and L = Delta U. -/
theorem average_coefficients (G L : ℝ) :
    let aSq := G/3/4
    let b := G/8 - (L/3)/6 - (G/3)/8
    aSq - b = L/18 ∧ b - 3*aSq/2 = -L/18 - G/24 := by
  dsimp
  constructor <;> ring

/-- Cancellation between the moving boundary and short-range expansion,
in units of π⁻³. The sign of the gradient term matters. -/
theorem local_profile {k Δ : ℝ} (hk : 0 < k) (hd : 0 < Δ)
    (G L γ m : ℝ) :
    G/48 + L/36*(log (k*Δ) + γ + log 2 - 2 + m) +
      (L/18*(log (k/Δ) - m) + (-L/18 - G/24))/2 =
    L/36*(log (2*k^2) + γ - 3) := by
  rw [log_mul hk.ne' hd.ne', log_div hk.ne' hd.ne',
      log_mul (by norm_num) (by positivity), log_pow]
  norm_num
  ring

/-- The log introduced by changing the time cutoff combines with the
log introduced by changing kinetic energy units. -/
theorem scaling {R μ : ℝ} (hR : 0 < R) (hm : 0 < μ) :
    -log (√μ/R) + log μ = log (R*√μ) := by
  rw [log_div (by positivity) hR.ne',log_mul hR.ne' (by positivity),log_sqrt hm.le]
  ring

/-- Normalize the Coulomb and ordinary flux contributions by log Z. -/
theorem core_coefficient :
    ((7:ℝ)/24 * 2 - 4/36)/3 = 17/108 := by norm_num


/-- Multiplying out the Cauchy bound and the uniform shell diagonal estimate.
Here rho ≤ (5/4)/π and q N² ≤ 1/(2π) are weakened using π > 3. -/
theorem shell_pointwise {ρ q N X L : ℝ}
    (hρ : ρ ≤ 5/12) (hq : 0 ≤ q) (hN : 1 ≤ N) (ht : q*N^2 ≤ 1/6)
    (hc : X^2 ≤ 16*ρ*q) (hl : L ≤ 2*q) :
    X + L ≤ 3/(2*N) := by
  have hp : 0 < N := by linarith
  have hx : X*N ≤ 7/6 := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by norm_num)
    calc
      _ = X^2*N^2 := by ring
      _ ≤ 16*ρ*q*N^2 := mul_le_mul_of_nonneg_right hc (sq_nonneg N)
      _ ≤ 16*(5/12)*q*N^2 := by
        apply mul_le_mul_of_nonneg_right _ (sq_nonneg N)
        exact mul_le_mul_of_nonneg_right (by linarith) hq
      _ ≤ _ := by linarith
  have hy : L*N ≤ 1/3 := by
    nlinarith [mul_le_mul_of_nonneg_right hl hp.le,
      mul_le_mul_of_nonneg_left hN (show 0 ≤ q*N by positivity)]
  field_simp
  linarith

/-- The squared reciprocal of the damped Newton kernel increases the squared
distance by R² (1-sigma) (1/sigma - q²). -/
theorem damping_gap {σ R q d v : ℝ}
    (hs : 1/2 ≤ σ) (hu : σ ≤ 1) (hq : q^2 ≤ 1)
    (hd : 0 < d) (hv : 0 < v)
    (h : v^2 - d^2 = R^2 * (1-σ) * (1/σ - q^2)) :
    0 ≤ 1/d - 1/v ∧ 1/d - 1/v ≤ (1-σ)*R^2/d^3 := by
  have hs' : 0 < σ := by linarith
  have hσ : 1 ≤ 1/σ := (le_div_iff₀ hs').mpr (by linarith)
  have hσ' : 1/σ ≤ 2 := (div_le_iff₀ hs').mpr (by linarith)
  have hnon : 0 ≤ R^2*(1-σ) := mul_nonneg (sq_nonneg R) (sub_nonneg.mpr hu)
  have hcmp : d ≤ v := by
    have hpos := mul_nonneg hnon (sub_nonneg.mpr (hq.trans hσ))
    nlinarith
  have hub : v^2 - d^2 ≤ R^2*(1-σ)*2 := h.trans_le
    (mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg q]) hnon)
  constructor
  · field_simp
    linarith
  · have h1 : d * (v - d) ≤ R^2 * (1-σ) := by nlinarith [sq_nonneg (v-d)]
    have h2 := mul_le_mul_of_nonneg_left h1 hd.le
    have h3 := mul_le_mul_of_nonneg_left hcmp hnon
    field_simp
    linarith

open Finset

def angularMass (c : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ j ∈ range (n+1), c j * c (n-j)

def angularMoment (c : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ j ∈ range (n+1), (j:ℝ) * c j * c (n-j)

lemma angular_symmetry (c : ℕ → ℝ) (n : ℕ) :
    2 * angularMoment c n = (n:ℝ) * angularMass c n := by
  unfold angularMoment angularMass
  rw [two_mul]
  conv_lhs => lhs; rw [← sum_range_reflect _ (n+1), Nat.add_sub_cancel]
  rw [← sum_add_distrib, mul_sum]
  refine sum_congr rfl fun j hj => ?_
  have h : j ≤ n := Nat.lt_succ_iff.mp (mem_range.mp hj)
  rw [Nat.sub_sub_self h,Nat.cast_sub h]
  ring

/-- The binomial weights in the angular expansion are normalized at each
degree, from their first-order recurrence alone. -/
theorem angular_probability (c : ℕ → ℝ) (h0 : c 0 = 1)
    (hc : ∀ j : ℕ, ((j:ℝ)+1)*c (j+1) = ((j:ℝ)+1/2)*c j)
    (n : ℕ) : angularMass c n = 1 := by
  induction n with
  | zero => simp [angularMass,h0]
  | succ n ih =>
    have hstep : angularMoment c (n+1) = angularMoment c n + (1/2)*angularMass c n := by
      unfold angularMoment angularMass
      rw [sum_range_succ', mul_sum, ← sum_add_distrib]
      simp only [Nat.cast_zero,zero_mul,add_zero]
      refine sum_congr rfl fun j _ => ?_
      rw [Nat.succ_sub_succ_eq_sub, Nat.cast_add, Nat.cast_one, hc]
      ring
    have h1 := angular_symmetry c n
    have h2 := angular_symmetry c (n+1)
    rw [hstep,ih,Nat.cast_add,Nat.cast_one] at h2
    rw [ih] at h1
    apply mul_left_cancel₀ (show (n:ℝ)+1 ≠ 0 by positivity)
    linarith


/-- The transition in the variable u = r^(3/2), with E = rho_*^(3/2). -/
theorem radial_sign {L E u : ℝ} (hl : 0 < L) (he : 0 < E) (hu : 0 < u) :
    0 < 1/u - L/E ↔ u < E/L := by
  field_simp
  constructor <;> intro h <;> linarith

def massPrimitive (k L E u : ℝ) : ℝ := (2*k/3)*(log u - L/E*u)

theorem mass_deriv (k L E : ℝ) {u : ℝ} (hu : 0 < u) :
    HasDerivAt (massPrimitive k L E) ((2*k/3)*(1/u - L/E)) u := by
  convert ((Real.hasDerivAt_log hu.ne').sub
    ((hasDerivAt_id' u).const_mul (L/E))).const_mul (2*k/3) using 1
  simp

/-- Both the sharp lower cutoff u = h³ and the moving upper cutoff E/L
are retained. In particular the coefficient of log L is -2k/3. -/
theorem positive_mass {L E h : ℝ} (hl : 0 < L) (he : 0 < E)
    (hlog : log h = -L) (k : ℝ) :
    massPrimitive k L E (E/L) - massPrimitive k L E (h^3) =
    k*(2*L - 2/3*log L + 2/3*log E - 2/3) + (2*k/3)*(L/E)*h^3 := by
  unfold massPrimitive
  rw [Real.log_div he.ne' hl.ne',Real.log_pow,hlog]
  push_cast
  field_simp
  ring

/-- Stability of the negative part and total variation expansions. -/
theorem absolute_mass {P N p c e : ℝ}
    (hp : |P - p| ≤ e) (hs : |(P-N) - c| ≤ e) :
    |N - (p-c)| ≤ 2*e ∧ |(P+N) - (2*p-c)| ≤ 3*e := by
  rw [abs_le] at hp hs
  rw [abs_le,abs_le]
  constructor <;> constructor <;> linarith

/-- Cusp sign from the four-shell rational bounds. The hypothesis on X
uses the triangle inequality on square roots in the weighted column space. -/
theorem origin_sign {X D W : ℝ}
    (hx : X ≤ (9/8+1/12)^2/3) (hw : 1/2 ≤ W)
    (hd : D = X-W) :
    D < -1/100 ∧ 0 < 8*W/3 - 2*X := by
  constructor <;> linarith

/-- For each fixed neighbourhood, positive and negative means provide
bracketing points. This suffices to choose a zero for every small parameter,
with a limit, without any uniqueness or uniform convergence. -/
theorem zero_selection (f : ℝ → ℝ → ℝ) (ρ : ℝ)
    (cont : ∀ h, Continuous (f h))
    (bracket : ∀ ε : ℝ, 0 < ε → ∀ᶠ h in 𝓝[>] (0:ℝ),
      ∃ a b : ℝ, ρ-ε < a ∧ a ≤ b ∧ b < ρ+ε ∧ 0 ≤ f h a ∧ f h b ≤ 0) :
    ∃ r : ℝ → ℝ, Tendsto r (𝓝[>] 0) (𝓝 ρ) ∧ ∀ᶠ h in 𝓝[>] 0, f h (r h) = 0 := by
  let S (h : ℝ) := Icc (ρ-1) (ρ+1) ∩ {x | f h x = 0}
  have compact (h : ℝ) : IsCompact (S h) :=
    isCompact_Icc.inter_right (isClosed_eq (cont h) continuous_const)
  have best (h : ℝ) (hn : (S h).Nonempty) :
      ∃ x ∈ S h, IsMinOn (fun y => dist y ρ) (S h) x :=
    (compact h).exists_isMinOn hn (continuous_id.dist continuous_const).continuousOn
  choose! r hr using best
  have close (ε : ℝ) (he : 0 < ε) :
      ∀ᶠ h in 𝓝[>] (0:ℝ), f h (r h) = 0 ∧ dist (r h) ρ < ε := by
    filter_upwards [bracket (min ε 1) (by positivity)] with h hh
    obtain ⟨a,b,ha,hab,hb,hpa,hnb⟩ := hh
    obtain ⟨x,hx,hfx⟩ := intermediate_value_Icc' hab (cont h).continuousOn
      (show (0:ℝ) ∈ Icc (f h b) (f h a) from ⟨hnb,hpa⟩)
    have hu := min_le_right ε (1:ℝ)
    have hv := min_le_left ε (1:ℝ)
    have hm : x ∈ S h := ⟨⟨by linarith [hx.1],by linarith [hx.2]⟩,hfx⟩
    have hy := hr h ⟨x,hm⟩
    refine ⟨hy.1.2,lt_of_le_of_lt (hy.2 hm) ?_⟩
    change dist x ρ < ε
    rw [Real.dist_eq,abs_lt]
    constructor <;> linarith [hx.1,hx.2]
  refine ⟨r, Metric.tendsto_nhds.mpr ?_,(close 1 one_pos).mono fun _ h => h.1⟩
  exact fun ε he => (close ε he).mono fun _ h => h.2

end LinearExchange
#print axioms LinearExchange.finite_part
#print axioms LinearExchange.riccati
#print axioms LinearExchange.riccati_gap
#print axioms LinearExchange.primitive_deriv
#print axioms LinearExchange.edge_remainder
#print axioms LinearExchange.moving_cutoff
#print axioms LinearExchange.average_coefficients
#print axioms LinearExchange.local_profile
#print axioms LinearExchange.scaling
#print axioms LinearExchange.core_coefficient
#print axioms LinearExchange.shell_pointwise
#print axioms LinearExchange.damping_gap
#print axioms LinearExchange.angular_probability
#print axioms LinearExchange.radial_sign
#print axioms LinearExchange.mass_deriv
#print axioms LinearExchange.positive_mass
#print axioms LinearExchange.absolute_mass
#print axioms LinearExchange.origin_sign
#print axioms LinearExchange.zero_selection
#print axioms LinearExchange.angular_symmetry
