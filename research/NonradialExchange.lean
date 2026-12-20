import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr

/-! Finite estimates for Nonradial-Exchange.tex.

The four-band theorem takes the two Cauchy--Schwarz estimates as hypotheses.
The ball representation, spectral theory, estimates on functions of space
and the passage to infinite partitions remain analytic arguments in the draft.
-/

noncomputable section
namespace NonradialExchange
open Finset

/-- Absolute difference in spectral band indices. -/
def gap (i j : ℕ) := i - j + (j - i)

/-- A rational majorant of 2 to the power minus one quarter of the gap. -/
def weight (i j : ℕ) : ℝ := (17/20:ℝ)^gap i j

def edge (v : ℕ → ℝ) (i j : ℕ) : ℝ := (1/2:ℝ)^gap i j * v (max i j)

lemma weight_nonneg (i j : ℕ) : 0 ≤ weight i j := by
  unfold weight
  positivity

lemma weight_unit (i j : ℕ) : weight i j ≤ 1 :=
  pow_le_one₀ (by norm_num) (by norm_num)

/-- Discrete antiderivative for a truncated geometric sum. -/
def cumulative (i j : ℕ) : ℝ :=
  if j ≤ i then (20/3:ℝ)*(17/20:ℝ)^(i+1-j)
  else (37/3:ℝ)-(20/3:ℝ)*(17/20:ℝ)^(j-i)

lemma weight_step (i j : ℕ) :
    weight i j = cumulative i (j+1) - cumulative i j := by
  unfold weight gap cumulative
  rcases lt_trichotomy j i with h | h | h
  · rw [if_pos (by omega), if_pos (by omega), show j-i=0 by omega,
        Nat.add_zero, show i+1-(j+1)=i-j by omega, show i+1-j=i-j+1 by omega, pow_succ]
    ring
  · subst j
    simp
    norm_num
  · rw [if_neg (by omega), if_neg (by omega), show i-j=0 by omega, Nat.zero_add,
        show j+1-i=j-i+1 by omega, pow_succ]
    ring

theorem weight_row (i N : ℕ) : ∑ j ∈ range N, weight i j ≤ (37/3:ℝ) := by
  simp_rw [weight_step, sum_range_sub]
  unfold cumulative
  rw [if_pos (Nat.zero_le i)]
  split
  · have hm : (17/20:ℝ)^(i+1-N) ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
    linarith [show 0 ≤ (17/20:ℝ)^(i+1-0) by positivity]
  · linarith [show 0 ≤ (17/20:ℝ)^(i+1-0) by positivity,
              show 0 ≤ (17/20:ℝ)^(N-i) by positivity]

lemma edge_estimate (v : ℕ → ℝ) (hv : ∀ i, 0 ≤ v i)
    {s : ℝ} (i j : ℕ) (hi : v i ≤ s) (hj : v j ≤ s) :
    edge v i j ≤ (weight i j)^4 * s := by
  unfold edge
  apply mul_le_mul _ _ (hv _) (by positivity)
  · unfold weight
    rw [← pow_mul, Nat.mul_comm, pow_mul]
    exact pow_le_pow_left₀ (by norm_num) (by norm_num) _
  · rcases le_total i j with hij | hij
    · rw [max_eq_right hij]; exact hj
    · rw [max_eq_left hij]; exact hi

def cycle (i j k l : ℕ) : ℝ :=
  weight i j * weight j k * weight k l * weight l i


/-- Direct and crossed pairings give summability in every cyclic gap. -/
theorem two_pairings (v : ℕ → ℝ) (hv : ∀ i, 0 ≤ v i)
    (i j k l : ℕ) (x : ℝ)
    (hd : x^2 ≤ edge v i j * edge v k l)
    (hc : x^2 ≤ edge v j k * edge v l i) :
    x ≤ cycle i j k l * (v i + v j + v k + v l) := by
  let s := v i + v j + v k + v l
  have hs : 0 ≤ s := by unfold s; exact add_nonneg (add_nonneg (add_nonneg (hv i) (hv j)) (hv k)) (hv l)
  have hi : v i ≤ s := by unfold s; linarith [hv j,hv k,hv l]
  have hj : v j ≤ s := by unfold s; linarith [hv i,hv k,hv l]
  have hk : v k ≤ s := by unfold s; linarith [hv i,hv j,hv l]
  have hl : v l ≤ s := by unfold s; linarith [hv i,hv j,hv k]
  have he (a b : ℕ) : 0 ≤ edge v a b := by unfold edge; exact mul_nonneg (by positivity) (hv _)
  have d := hd.trans (mul_le_mul (edge_estimate v hv i j hi hj)
      (edge_estimate v hv k l hk hl) (he _ _) (by positivity))
  have c := hc.trans (mul_le_mul (edge_estimate v hv j k hj hk)
      (edge_estimate v hv l i hl hi) (he _ _) (by positivity))
  change x ≤ cycle i j k l * s
  apply le_of_pow_le_pow_left₀ (n := 4) (by decide) (by unfold cycle weight; positivity)
  calc
    x^4 = x^2*x^2 := by ring
    _ ≤ _ := mul_le_mul d c (sq_nonneg x) (by positivity)
    _ = _ := by unfold cycle; ring

/-- Four independent indices with a common finite truncation. -/
def total (N : ℕ) (f : ℕ → ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ i ∈ range N, ∑ j ∈ range N, ∑ k ∈ range N, ∑ l ∈ range N, f i j k l

lemma rotate (N : ℕ) (f : ℕ → ℕ → ℕ → ℕ → ℝ) :
    total N f = total N (fun i j k l => f l i j k) := by
  unfold total
  rw [sum_comm]
  refine sum_congr rfl fun _ _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun _ _ => ?_
  rw [sum_comm]

lemma linear_path (v : ℕ → ℝ) (hv : ∀ i, 0 ≤ v i) (N : ℕ) :
    total N (fun i j k l => cycle i j k l * v i) ≤
    (37/3:ℝ)^3 * ∑ i ∈ range N, v i := by
  unfold total
  rw [mul_sum]
  refine sum_le_sum fun i _ => ?_
  calc
    _ ≤ ∑ j ∈ range N, ∑ k ∈ range N, ∑ l ∈ range N,
        v i * (weight i j * (weight j k * weight k l)) := by
        refine sum_le_sum fun j _ => sum_le_sum fun k _ => sum_le_sum fun l _ => ?_
        unfold cycle
        calc
          _ ≤ weight i j * weight j k * weight k l * 1 * v i := by
            apply mul_le_mul_of_nonneg_right _ (hv i)
            exact mul_le_mul_of_nonneg_left (weight_unit _ _) (by unfold weight; positivity)
          _ = _ := by ring
    _ ≤ ∑ j ∈ range N, ∑ k ∈ range N, v i * (weight i j * (weight j k * (37/3))) := by
        refine sum_le_sum fun j _ => sum_le_sum fun k _ => ?_
        rw [← mul_sum, ← mul_sum, ← mul_sum]
        gcongr <;> first | exact hv _ | exact weight_nonneg _ _ | exact weight_row k N
    _ ≤ ∑ j ∈ range N, v i * (weight i j * (37/3 * (37/3))) := by
        refine sum_le_sum fun j _ => ?_
        rw [← mul_sum, ← mul_sum, ← sum_mul]
        gcongr <;> first | exact hv _ | exact weight_nonneg _ _ | exact weight_row j N
    _ ≤ v i * (37/3 * (37/3 * (37/3))) := by
        rw [← mul_sum, ← sum_mul]
        gcongr <;> first | exact hv _ | exact weight_nonneg _ _ | exact weight_row i N
    _ = _ := by ring


lemma cyclic_weight (N : ℕ) (f : ℕ → ℕ → ℕ → ℕ → ℝ) :
    total N (fun i j k l => cycle i j k l * f i j k l) =
    total N (fun i j k l => cycle i j k l * f l i j k) := by
  rw [rotate]
  apply congrArg (total N)
  funext i j k l
  unfold cycle
  ring

/-- Uniform in the number N of bands. The coefficients x are divided by
the common single-log bound before applying this estimate. -/
theorem four_band (N : ℕ) (v : ℕ → ℝ) (hv : ∀ i, 0 ≤ v i)
    (x : ℕ → ℕ → ℕ → ℕ → ℝ)
    (pairings : ∀ i < N, ∀ j < N, ∀ k < N, ∀ l < N,
      x i j k l ^ 2 ≤ edge v i j * edge v k l ∧
      x i j k l ^ 2 ≤ edge v j k * edge v l i) :
    total N x ≤ 4 * (37/3:ℝ)^3 * ∑ i ∈ range N, v i := by
  have hj := cyclic_weight N (fun _ j _ _ => v j)
  have hk := cyclic_weight N (fun _ _ k _ => v k)
  have hl := cyclic_weight N (fun _ _ _ l => v l)
  calc
    _ ≤ total N (fun i j k l => cycle i j k l * (v i + v j + v k + v l)) := by
        unfold total
        refine sum_le_sum fun i hi => sum_le_sum fun j hj' =>
          sum_le_sum fun k hk' => sum_le_sum fun l hl' => ?_
        have key := pairings i (mem_range.mp hi) j (mem_range.mp hj') k (mem_range.mp hk')
          l (mem_range.mp hl')
        exact two_pairings v hv i j k l _ key.1 key.2
    _ = 4 * total N (fun i j k l => cycle i j k l * v i) := by
        unfold total at *
        simp only [mul_add, sum_add_distrib]
        rw [hl,hk,hj]
        ring
    _ ≤ _ := by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left (linear_path v hv N) (by norm_num)


/-- Conditional screening in the variable s = sqrt r. The defect g may be as
large as the total energy excess. No ground state hypothesis on the remaining
electrons is used in this step. -/
theorem conditional_screening {s B g C y : ℝ}
    (hs : 0 < s) (hu : s ≤ 1) (hg : 0 ≤ g) (hB : B * s^9 ≤ 1)
    (field : s^7 * y^2 ≤ C^2 * (B + g)) :
    y ≤ g/2 + (1 + C^2)/(2*s^8) := by
  have scaled : (s^8*y)^2 ≤ C^2 * (1 + s^8*g) := by
    calc
      _ = s^9 * (s^7*y^2) := by ring
      _ ≤ s^9 * (C^2 * (B + g)) := mul_le_mul_of_nonneg_left field (by positivity)
      _ = C^2 * (B*s^9 + s^8*(s*g)) := by ring
      _ ≤ _ := by
        apply mul_le_mul_of_nonneg_left _ (sq_nonneg _)
        exact add_le_add hB (mul_le_mul_of_nonneg_left
          (mul_le_of_le_one_left hg hu) (by positivity))
  have h : 2*(s^8*y) ≤ (1 + s^8*g) + C^2 := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by positivity)
    nlinarith [sq_nonneg ((1 + s^8*g)-C^2)]
  field_simp
  linarith

/-- In one spatial direction b is the squared derivative of w, a the
derivative of |w-e|, and z,q the cutoff and its derivative. The minus sign
of the mixed term is retained. -/
def interpolated (z q d a b : ℝ) : ℝ :=
  (1-z)^2*b + q^2*d^2 - 2*(1-z)*q*d*a +
  z*(1-z)*a^2 + (1-2*z)^2*q^2*d^2/(4*z*(1-z)) + (1-2*z)*q*d*a

theorem interpolation {z q d a b : ℝ} (hz : 0 < z) (hu : z < 1) (hb : a^2 ≤ b) :
    interpolated z q d a b ≤ (1-z/2)*b + 3*q^2*d^2/(4*z*(1-z)) := by
  have hu' := sub_pos.mpr hu
  have cross : -q*d*a ≤ z*b/2 + q^2*d^2/(2*z) := by
    field_simp
    nlinarith [sq_nonneg (q*d + z*a), mul_le_mul_of_nonneg_left hb (sq_nonneg z)]
  calc
    _ = (1-z)*b + z*(1-z)*(a^2-b) - q*d*a + q^2*d^2/(4*z*(1-z)) := by
      unfold interpolated
      field_simp
      ring
    _ ≤ (1-z)*b + (z*b/2 + q^2*d^2/(2*z)) + q^2*d^2/(4*z*(1-z)) := by
      linarith [mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ z*(1-z) by positivity)
        (sub_nonpos.mpr hb)]
    _ ≤ _ := by
      field_simp
      nlinarith [show 0 ≤ z*q^2*d^2 by positivity]

/-- Energy of the unit lift with a = |v|², t = v·∂v,
b = |∂v|² and d = v·Dv. The last coordinate has zero multiplier. -/
def lifted (a t b d : ℝ) : ℝ :=
  4*b/(1+a)^2 - 16*t^2/(1+a)^3 + 16*a*t^2/(1+a)^4 +
  16*t^2/(1+a)^4 + 4*d/(1+a)^2

theorem unit_lift {a t b d : ℝ} (ha : 0 ≤ a) (hu : a ≤ 1) (he : 0 ≤ b+d) :
    lifted a t b d = 4*(b+d)/(1+a)^2 ∧
    lifted a t b d - (b+d) ≤ 3*(1-a)*(b+d) := by
  have id : lifted a t b d = 4*(b+d)/(1+a)^2 := by
    unfold lifted
    field_simp
    ring
  refine ⟨id,?_⟩
  rw [id]
  have h := mul_nonneg (mul_nonneg (sub_nonneg.mpr hu)
      (show 0 ≤ 5*a+3*a^2 by positivity)) he
  field_simp
  linarith


/-- The one-dimensional jet of the change u = w v, sqrt(m) = w r,
r = sqrt(q). In three dimensions the second derivative here is a Laplacian,
and products of two first derivatives are inner products. -/
theorem density_conjugation {w r w' r' v v' w'' r'' v'' h U V : ℝ}
    (hw : 0 < w) (hr : 0 < r)
    (input : -h^2/2*(w*v'' + 2*w'*v' + w''*v) +
      (U + h^2*(w''*r + 2*w'*r' + w*r'')/(2*w*r))*w*v = 0) :
    -h^2/2*v'' + (V + h^2*r''/(2*r))*v =
      (h*w'/w)*(h*v') + (-h*(r'/r)*(h*w'/w)-(U-V))*v := by
  field_simp at input ⊢
  linarith

/-- Absorb the next cutoff cost before iterating. -/
theorem cutoff_absorption {a b E F d : ℝ}
    (hd : 0 < d) (hf : 0 ≤ F) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (test : E^2 ≤ a*(E + F + b)) :
    E ≤ d*F + (1 + 1/d)*a + d*b := by
  by_cases h : E ≤ (1 + 1/d)*a
  · linarith [mul_nonneg hd.le hf,mul_nonneg hd.le hb]
  have h' : a < d*(E-a) := by
    have h0 := lt_of_not_ge h
    field_simp at h0
    linarith
  have hp : 0 < E-a := pos_of_mul_pos_right (ha.trans_lt h') hd.le
  have he : E ≤ d*(F+b) := by
    apply le_of_mul_le_mul_right _ hp
    linarith [mul_le_mul_of_nonneg_right h'.le (add_nonneg hf hb)]
  linarith [show 0 ≤ (1 + 1/d)*a by positivity]

/-- Explicit finite iteration with forcing b_n = C^n B. -/
theorem nested_cutoffs {d B C : ℝ} (hd : 0 ≤ d)
    (hc : d*C < 1) (E : ℕ → ℝ)
    (step : ∀ n, E n ≤ d*E (n+1) + C^n * B) (N : ℕ) :
    E 0 ≤ d^N * E N + (1 - (d*C)^N)*B/(1 - d*C) := by
  induction N with
  | zero => simp
  | succ n ih =>
    have h := mul_le_mul_of_nonneg_left (step n) (pow_nonneg hd n)
    calc
      _ ≤ d^n*(d*E (n+1)+ C^n*B) + (1 - (d*C)^n)*B/(1 - d*C) := by linarith
      _ = _ := by
        have hn : 0 < 1 - d*C := by linarith
        rw [pow_succ, pow_succ (d*C), mul_pow]
        field_simp
        ring

/-- Two endpoint comparisons for screening dilation. W = H - H_s, Q and
Qs are the filled projections. K is the signed trial change +E f² E on
the positive band or -E f² E on the negative band. The order estimates on
the trace of K are hypotheses, so both signs are covered at once. -/
theorem threshold_trial {R : Type*} [Ring R] (tr : R →+ ℝ)
    (cyclic : ∀ x y : R, tr (x*y) = tr (y*x))
    (H W Q Qs K f E : R) (a m : ℝ)
    (filled : tr (H*Q) ≤ tr (H*Qs))
    (trial : tr ((H-W)*Qs) ≤ tr ((H-W)*(Q+K)))
    (width : tr (H*K) ≤ a * tr (E*f*f))
    (shift : m * tr (f*f*E*f*f*E) ≤ tr (W*K)) :
    m * tr ((f*E*f)*(f*E*f)) ≤ a * tr (f*E*f) + tr (W*(Qs-Q)) := by
  have hsq : tr ((f*E*f)*(f*E*f)) = tr (f*f*E*f*f*E) := by
    calc
      _ = tr ((f*E*f*f*E)*f) := by congr 1; noncomm_ring
      _ = tr (f*(f*E*f*f*E)) := cyclic _ _
      _ = _ := by congr 1; noncomm_ring
  have hmass : tr (f*E*f) = tr (E*f*f) := by
    calc
      _ = tr (f*(E*f)) := by rw [mul_assoc]
      _ = _ := cyclic _ _
  rw [hsq,hmass]
  simp only [mul_add, sub_mul, mul_sub, map_sub, map_add] at trial ⊢
  linarith

/-- Passage from a squared Hilbert--Schmidt estimate to the local trace.
Write r = lambda^(xi/16). The three inputs bound the low pairing, the wide
projection factor and the complementary trace, with h² absorbed in each. -/
theorem power_window {r C L A B T : ℝ}
    (hr : 0 < r) (hc : 0 ≤ C) (hb : 0 ≤ B)
    (pairing : L^2 ≤ A*B) (narrow : A ≤ C*r^5)
    (wide : B ≤ C/r) (outside : T ≤ C*r^2) :
    L+T ≤ 2*C*r^2 := by
  have hl : L ≤ C*r^2 := by
    apply le_of_pow_le_pow_left₀ (n := 2) (by decide) (by positivity)
    calc
      _ ≤ _ := pairing
      _ ≤ _ := mul_le_mul narrow wide hb (by positivity)
      _ = _ := by field_simp
  linarith

/-- End commutator in the large angular channels. Write z = sqrt(h),
u = D^(1/4). The condition z u^17 ≤ 1 is hD^(17/2) ≤ 1. -/
theorem inner_commutator {z u : ℝ} (hz : 0 ≤ z) (hu : 0 < u)
    (h : z*u^17 ≤ 1) :
    z*u^15 + z^2*u^32 ≤ 2/u^2 := by
  have hh := pow_le_pow_left₀ (by positivity) h 2
  field_simp
  nlinarith

/-- The small-ball cap for the two-block argument in the nuclear region.
v is the square root of the local particle and hole defect. -/
theorem nuclear_cap {n v m x : ℝ} (hn : 0 ≤ n) (hv : 0 ≤ v) (hm : m ≤ 2*n)
    (direct : x ≤ n^2) (commutator : x ≤ 2*v^2 + 2*m*v) :
    x ≤ 6*n*v := by
  rcases le_total n v with h | h
  · nlinarith [mul_le_mul_of_nonneg_left h hn]
  · nlinarith [mul_le_mul_of_nonneg_right h hv, mul_le_mul_of_nonneg_right hm hv]

/-- Exact scaling in the maximal-function integral after the small-ball cap.
The splitting radius r satisfies r³ q = v, with q the maximal density. -/
theorem nuclear_integral {r v q : ℝ} (hr : 0 < r) (hs : r^3*q = v) :
    (q^2*r^2/2 + v*q/r)^3 = 27/8 * v^2*q^4 := by
  rw [← hs]
  field_simp
  ring

end NonradialExchange
#print axioms NonradialExchange.weight_row
#print axioms NonradialExchange.two_pairings
#print axioms NonradialExchange.four_band
#print axioms NonradialExchange.conditional_screening
#print axioms NonradialExchange.interpolation
#print axioms NonradialExchange.unit_lift
#print axioms NonradialExchange.density_conjugation
#print axioms NonradialExchange.cutoff_absorption
#print axioms NonradialExchange.nested_cutoffs
#print axioms NonradialExchange.threshold_trial
#print axioms NonradialExchange.power_window
#print axioms NonradialExchange.inner_commutator
#print axioms NonradialExchange.nuclear_cap
#print axioms NonradialExchange.nuclear_integral
#print axioms NonradialExchange.weight_nonneg
#print axioms NonradialExchange.weight_unit
#print axioms NonradialExchange.weight_step
#print axioms NonradialExchange.edge_estimate
#print axioms NonradialExchange.rotate
#print axioms NonradialExchange.linear_path
#print axioms NonradialExchange.cyclic_weight
