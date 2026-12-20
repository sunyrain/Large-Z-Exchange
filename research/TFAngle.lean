import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! Crossing arguments, differential identities and quantitative estimates
for TF-Angle.tex. The flow, endpoint limits and Abel integral, and the
application of the hypotheses to the Thomas–Fermi solution require analysis. -/

open Filter Set
open scoped Topology

namespace TFAngle

section Crossings

theorem last_crossing {a b : ℝ} {f : ℝ → ℝ} (hab : a ≤ b)
    (hc : ContinuousOn f (Icc a b)) (hend : f b < 0)
    (hd : ∀ x ∈ Icc a b, f x = 0 → ∃ d : ℝ, HasDerivAt f d x ∧ 0 < d) :
    f a < 0 := by
  by_contra! ha
  obtain ⟨x, hx, hfx⟩ := intermediate_value_Icc' hab hc
    (show (0 : ℝ) ∈ Icc (f b) (f a) from ⟨hend.le, ha⟩)
  have hclosed : IsClosed (Icc a b ∩ f ⁻¹' {(0 : ℝ)}) :=
    hc.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton
  have hcompact := isCompact_Icc.of_isClosed_subset hclosed inter_subset_left
  obtain ⟨z, ⟨hz, hz0⟩, hmax⟩ := hcompact.exists_isMaxOn
    ⟨x, hx, hfx⟩ (continuousOn_id (α := ℝ))
  change f z = 0 at hz0
  have hzb : z < b := lt_of_le_of_ne hz.2 (by rintro rfl; linarith)
  obtain ⟨d, hd', hd0⟩ := hd z hz hz0
  have ht := (hasDerivAt_iff_tendsto_slope_left_right.mp hd').2
  have hs : ∀ᶠ y in 𝓝[>] z, 0 < slope f z y := ht.eventually (lt_mem_nhds hd0)
  have hy : ∀ᶠ y in 𝓝[>] z, y ∈ Ioc z b := Ioc_mem_nhdsGT hzb
  obtain ⟨y, hslope, hzy, hyb⟩ := (hs.and hy).exists
  rw [slope_def_field, hz0, sub_zero] at hslope
  have hfpos : 0 < f y := (div_pos_iff_of_pos_right (sub_pos.mpr hzy)).mp hslope
  have hay := hz.1.trans hzy.le
  obtain ⟨u, hu, hu0⟩ := intermediate_value_Icc' hyb
    (hc.mono (Icc_subset_Icc hay le_rfl))
    (show (0 : ℝ) ∈ Icc (f b) (f y) from ⟨hend.le, hfpos.le⟩)
  exact (hzy.trans_le hu.1).not_ge (hmax
    (show u ∈ Icc a b ∩ f ⁻¹' {(0 : ℝ)} from ⟨⟨hay.trans hu.1, hu.2⟩, hu0⟩))

theorem from_center {f : ℝ → ℝ} (hc : ContinuousOn f (Ioo 0 3))
    (hcenter : 0 < f 1)
    (hd : ∀ x ∈ Ioo (0 : ℝ) 3, f x = 0 →
      ∃ d : ℝ, HasDerivAt f d x ∧ 0 < (x-1)*d) :
    ∀ x ∈ Ioo (0 : ℝ) 3, 0 < f x := by
  intro x hx
  rcases le_total x 1 with h|h
  · have hs : Icc x 1 ⊆ Ioo (0 : ℝ) 3 := fun z hz =>
      ⟨hx.1.trans_le hz.1, hz.2.trans_lt (by norm_num)⟩
    apply neg_neg_iff_pos.mp
    apply last_crossing (f := fun t => -f t) h (hc.mono hs).neg (neg_neg_of_pos hcenter)
    intro z hz hz0
    obtain ⟨d, hd', hd0⟩ := hd z (hs hz) (neg_eq_zero.mp hz0)
    refine ⟨-d, hd'.neg, ?_⟩
    by_contra! hh
    exact hd0.not_ge (mul_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr hz.2) (by linarith))
  · have hs : MapsTo (fun t : ℝ => -t) (Icc (-x) (-1)) (Ioo 0 3) := by
      intro z hz
      simp only [mem_Icc] at hz
      exact ⟨by linarith, by linarith [hx.2]⟩
    have hc' := (hc.comp continuous_neg.continuousOn hs).neg
    have hh : -f (-(-x)) < 0 := by
      apply last_crossing (f := fun t => -f (-t)) (neg_le_neg h) hc' (by simpa)
      intro z hz hz0
      obtain ⟨d, hd', hd0⟩ := hd (-z) (hs hz) (neg_eq_zero.mp hz0)
      refine ⟨-(d*(-1)), (hd'.comp z (hasDerivAt_id' z).neg).neg, ?_⟩
      have hz' : 0 ≤ -z-1 := by linarith [hz.2]
      by_contra! hh'
      exact hd0.not_ge (mul_nonpos_of_nonneg_of_nonpos hz' (by linarith))
    simpa using hh

end Crossings

section Barrier

noncomputable def A (y : ℝ) := 30*y^2-28*y+5
noncomputable def K (p y : ℝ) := A y*p-18*y+5
noncomputable def L (p y : ℝ) := 2*p*(3-p)*y
noncomputable def T (p y : ℝ) := (5+3*p)*y-(1+p)-2*(3-2*p)*y^2
noncomputable def M (p y : ℝ) := L p y*A y + T p y*((60*y-28)*p-18)

theorem tail_polynomial (α : ℝ) (ha : α^2+7*α-6=0) :
    3*(α/3)^2+7*(α/3)-2=0 := by linarith

theorem tail_barrier (y : ℝ) (hp : 0 ≤ y) (h : 3*y^2+7*y-2=0) :
    K 3 y < -1/16 ∧ y < 1/3 := by
  have hl : 9/35 < y := by
    by_contra! h'
    nlinarith [mul_nonneg hp (sub_nonneg.mpr h')]
  unfold K A
  constructor <;> nlinarith

theorem derivative_barrier {y : ℝ → ℝ} {p dy : ℝ} (hd : HasDerivAt y dy p)
    (h : L p (y p)*dy=T p (y p)) (hl : 0 < L p (y p)) :
    HasDerivAt (fun t => K t (y t)) (M p (y p)/L p (y p)) p := by
  have hi := hasDerivAt_id' p
  have ha := (((hd.pow 2).const_mul 30).sub (hd.const_mul 28)).add_const 5
  convert (((ha.mul hi).sub (hd.const_mul 18)).add_const 5) using 1
  apply (div_eq_iff hl.ne').mpr
  unfold M
  rw [← h]
  unfold A
  simp only [Pi.sub_apply, Pi.pow_apply]
  ring

theorem elimination (p y s : ℝ) (h : K p y = -s) :
    (A y)^2 * M p y =
      (180*y^3+124*y^2-154*y+28)*(18*y-5-s)^2 +
      (-180*y^3+228*y^2-224*y+46)*(18*y-5-s)*A y +
      (108*y^2-90*y+18)*(A y)^2 := by
  have he : 18*y-5-s=A y*p := by unfold K at h; linarith
  rw [he]
  unfold M T L A
  ring

theorem zero_identity (p y : ℝ) (h : K p y=0) :
    (A y)^2*M p y=72*y^3*(510*y^2-267*y+35) := by
  rw [elimination p y 0 (by simpa)]
  unfold A
  ring

theorem quadratic (y : ℝ) : 0 < 510*y^2-267*y+35 := by
  nlinarith [sq_nonneg (1020*y-267)]

theorem at_zero (p y : ℝ) (hy : 0<y) (h : K p y=0) : 0 < M p y := by
  have hpos : 0 < (A y)^2*M p y := by
    rw [zero_identity p y h]
    exact mul_pos (mul_pos (by norm_num) (pow_pos hy 3)) (quadratic y)
  exact pos_of_mul_pos_right hpos (sq_nonneg _)

theorem barrier_on {a b : ℝ} {y : ℝ → ℝ} (hab : a ≤ b)
    (hflow : ∀ p ∈ Icc a b, 0 < y p ∧ 0 < L p (y p) ∧
      ∃ dy, HasDerivAt y dy p ∧ L p (y p)*dy=T p (y p))
    (hend : K b (y b)<0) : K a (y a)<0 := by
  have hh : ∀ p ∈ Icc a b,
      HasDerivAt (fun t => K t (y t)) (M p (y p)/L p (y p)) p := by
    intro p hp
    obtain ⟨_, hl, dy, hd, h⟩ := hflow p hp
    exact derivative_barrier hd h hl
  apply last_crossing (f := fun p => K p (y p)) hab
    (fun p hp => (hh p hp).continuousAt.continuousWithinAt) hend
  intro p hp hz
  exact ⟨_, hh p hp, div_pos (at_zero p (y p) (hflow p hp).1 hz) (hflow p hp).2.1⟩

theorem lower_quarter (p y : ℝ) (hp : 0≤p) (hr : p≤3) (h : K p y<0) :
    1/4 < y := by
  by_contra! hq
  have he : K p y=(4-p)/8+(1/4-y)*(18+p*(28-30*(y+1/4))) := by
    unfold K A
    ring
  have hn := mul_nonneg hp (show 0 ≤ 28-30*(y+1/4) by linarith)
  have hm := mul_nonneg (sub_nonneg.mpr hq)
    (show 0 ≤ 18+p*(28-30*(y+1/4)) by linarith)
  linarith

theorem third_derivative (p : ℝ) : T p (1/3)=4*p/9 := by unfold T; ring

theorem shifted_identity (p y : ℝ) (h : K p y = -1/16) :
    4096*(A y)^2*M p y/9 =
    16470*(4*y-1)^5+46134*(4*y-1)^4+42801*(4*y-1)^3+
    12743*(4*y-1)^2-1795*(4*y-1)+71 := by
  rw [mul_assoc 4096, elimination p y (1/16) (by linarith)]
  unfold A
  ring

theorem shifted_quadratic (x : ℝ) : 0 < 12743*x^2-1795*x+71 := by
  nlinarith [sq_nonneg (25486*x-1795)]

theorem at_shift (p y : ℝ) (hy : 1/4 < y) (h : K p y = -1/16) : 0 < M p y := by
  have hx : 0 < 4*y-1 := by linarith
  have hg : 0 < 4096*(A y)^2*M p y/9 := by
    rw [shifted_identity p y h]
    linarith [shifted_quadratic (4*y-1),pow_pos hx 3,pow_pos hx 4,pow_pos hx 5]
  exact pos_of_mul_pos_right ((div_pos_iff_of_pos_right (by norm_num : (0:ℝ)<9)).mp hg)
    (mul_nonneg (by norm_num) (sq_nonneg _))

theorem factorization (p y : ℝ) (hy : y ≠ 0) :
    let q := p-1
    let f := p*(3-p)*y
    let df := (5+3*p)/2-(p+1)/(2*y)
    let fdd := f*(3/2-1/(2*y))+(p+1)*T p y/(4*y^2)
    4*y^2*(3*(fdd+f)-2*df^2-q*df+q^2) = -(1+p-(3-p)*y)*K p y := by
  dsimp only
  unfold K T A
  field_simp
  ring

end Barrier

section Branches

noncomputable def J (q f a b : ℝ) := 3*f*(b+1)-2*a^2-q*a+q^2
noncomputable def G (q f a : ℝ) := 3*f-q*a-q^2
noncomputable def dG (q a b : ℝ) := 2*a-q*b-2*q

theorem sign_from_barrier (p y f a b v : ℝ) (hy : 0 < y)
    (hv : 0 < v) (h : K p y < 0) (hf : f = p*(3-p)*y)
    (ha : a = (5+3*p)/2-(p+1)/(2*y)) (hv' : v=1+p-(3-p)*y)
    (hb : f*b=f*(3/2-1/(2*y))+(p+1)*T p y/(4*y^2)) :
    0 < J (p-1) f a b := by
  have he : 4*y^2*J (p-1) f a b = -v*K p y := by
    unfold J
    rw [show 3*f*(b+1)=3*(f*b+f) by ring, hb, hf, ha, hv']
    exact factorization p y hy.ne'
  exact pos_of_mul_pos_right (he.symm ▸ mul_pos_of_neg_of_neg (neg_neg_of_pos hv) h)
    (mul_nonneg (by norm_num) (sq_nonneg y))

theorem branch_first (q f a R D E : ℝ)
    (hD : q^3*D = 2*(R-1)*f-q^2)
    (hd : q^3*E+3*q^2*D=2*R*q+2*(R-1)*a-2*q) :
    q^4*E=3*q^2-2*G q f a*(R-1) := by
  unfold G
  have ht := congrArg (fun t : ℝ => q*t) hd
  dsimp only at ht
  linarith

theorem branch_second (q f a R D E : ℝ) (hq : q ≠ 0)
    (hD : q^3*D = 2*(R-1)*f-q^2)
    (hE : q^4*E=3*q^2-2*G q f a*(R-1)) :
    f*q*E=a+q-G q f a*D := by
  apply mul_left_cancel₀ (pow_ne_zero 3 hq)
  have hs := congrArg (fun t : ℝ => G q f a*t) hD
  have ht := congrArg (fun t : ℝ => f*t) hE
  dsimp only at hs ht
  unfold G at hs ht ⊢
  linarith

theorem quotient_numerator (q f a b : ℝ) :
    G q f a*(b+1) - dG q a b*(a+q) = J q f a b := by
  unfold G dG J
  ring

theorem circular (f a b D E : ℝ)
    (hd : G 0 f a*D=a)
    (he : (f+G 0 f a)*E=b+1-dG 0 a b*D) :
    12*f^2*E = J 0 f a b := by
  have hs := congrArg (fun t : ℝ => dG 0 a b*t) hd
  have ht := congrArg (fun t : ℝ => G 0 f a*t) he
  dsimp only at hs ht
  unfold dG G at hs ht
  unfold J
  linarith

theorem noncentral (q f a b R D H : ℝ) (hq : q ≠ 0) (hf : 0 < f)
    (hr : 1 < R) (hj : 0 < J q f a b)
    (h0 : 3*q^2=2*G q f a*(R-1)) (hd : G q f a*D=a+q)
    (he : f*q*H=b+1-dG q a b*D) :
    0 < q*H := by
  have hg : 0 < G q f a := by
    by_contra! hx
    have ht := mul_nonpos_of_nonpos_of_nonneg
      (show 2*G q f a ≤ 0 by linarith) (sub_nonneg.mpr hr.le)
    linarith [sq_pos_of_ne_zero hq]
  have heq : (f*G q f a)*(q*H)=J q f a b := by
    rw [← quotient_numerator, ← hd]
    calc
      _ = G q f a*(f*q*H) := by ring
      _ = _ := by rw [he]; ring
  exact pos_of_mul_pos_right (heq.symm ▸ hj) (mul_pos hf hg).le

theorem positive_derivative (D H f a b R : ℝ → ℝ)
    (hc : ContinuousOn (deriv D) (Ioo 0 3))
    (hd : ∀ p ∈ Ioo (0 : ℝ) 3, HasDerivAt (deriv D) (H p) p)
    (hf : ∀ p ∈ Ioo (0 : ℝ) 3, 0 < f p)
    (hr : ∀ p ∈ Ioo (0 : ℝ) 3, p ≠ 1 → 1 < R p)
    (hj : ∀ p ∈ Ioo (0 : ℝ) 3, 0 < J (p-1) (f p) (a p) (b p))
    (h1 : ∀ p ∈ Ioo (0 : ℝ) 3, (p-1)^4*deriv D p =
      3*(p-1)^2-2*G (p-1) (f p) (a p)*(R p-1))
    (h2 : ∀ p ∈ Ioo (0 : ℝ) 3, f p*(p-1)*deriv D p =
      a p+(p-1)-G (p-1) (f p) (a p)*D p)
    (h3 : ∀ p ∈ Ioo (0 : ℝ) 3,
      (a p*(p-1)+f p+G (p-1) (f p) (a p))*deriv D p+f p*(p-1)*H p =
      b p+1-dG (p-1) (a p) (b p)*D p) :
    ∀ p ∈ Ioo (0 : ℝ) 3, 0 < deriv D p := by
  have hi : (1 : ℝ) ∈ Ioo 0 3 := ⟨by norm_num, by norm_num⟩
  have hctr : 0 < deriv D 1 := by
    have hh := h2 1 hi
    have he := h3 1 hi
    have hz := hj 1 hi
    simp only [sub_self,mul_zero,zero_mul,add_zero,zero_add] at hh he hz
    have ht := circular (f 1) (a 1) (b 1) (D 1) (deriv D 1) (by linarith) he
    exact pos_of_mul_pos_right (ht.symm ▸ hz)
      (mul_nonneg (by norm_num) (sq_nonneg _))
  apply from_center hc hctr
  intro p hp hz
  have hne : p ≠ 1 := by rintro rfl; linarith
  refine ⟨H p, hd p hp, ?_⟩
  have hx := h1 p hp
  have hy := h2 p hp
  have hw := h3 p hp
  rw [hz,mul_zero] at hx hy
  rw [hz,mul_zero,zero_add] at hw
  exact noncentral (p-1) (f p) (a p) (b p) (R p) (D p) (H p)
    (sub_ne_zero.mpr hne) (hf p hp) (hr p hp hne) (hj p hp)
    (by linarith) (by linarith) hw

theorem branch_order (D : ℝ → ℝ) (hc : ContinuousOn D (Ioo 0 3))
    (hd : ∀ p ∈ Ioo (0 : ℝ) 3, 0 < deriv D p)
    (x y U s E : ℝ) (hx : x ∈ Ioo (0 : ℝ) 3) (hy : y ∈ Ioo (0 : ℝ) 3)
    (hlt : x < y) (hu : 0 < U) (hs : 0 < s)
    (he : 2*U*s*E=D y-D x) : 0 < E := by
  have hm := strictMonoOn_of_deriv_pos (convex_Ioo (0 : ℝ) 3) hc
    (fun z hz => hd z (interior_subset hz))
  have hp := sub_pos.mpr (hm hx hy hlt)
  exact pos_of_mul_pos_right (he.symm ▸ hp) (mul_pos (mul_pos (by norm_num) hu) hs).le

end Branches

section Bounds

theorem upgraded_barrier {a b : ℝ} {y : ℝ → ℝ} (hab : a ≤ b)
    (hflow : ∀ p ∈ Icc a b, 1/4 < y p ∧ 0 < L p (y p) ∧
      ∃ dy, HasDerivAt y dy p ∧ L p (y p)*dy=T p (y p))
    (hend : K b (y b)< -1/16) : K a (y a)< -1/16 := by
  have hh : ∀ p ∈ Icc a b,
      HasDerivAt (fun t => K t (y t)) (M p (y p)/L p (y p)) p := by
    intro p hp
    obtain ⟨_, hl, dy, hd, h⟩ := hflow p hp
    exact derivative_barrier hd h hl
  have he : K a (y a)+1/16 < 0 := by
    apply last_crossing (f := fun p => K p (y p)+1/16) hab
      (fun p hp => ((hh p hp).add_const _).continuousAt.continuousWithinAt) (by linarith)
    intro p hp hz
    exact ⟨_, (hh p hp).add_const _,
      div_pos (at_shift p (y p) (hflow p hp).1 (by linarith)) (hflow p hp).2.1⟩
  linarith

theorem uniform_J (j y v k : ℝ) (hy : 0 < y) (ht : y≤1/3) (hv : 0 < v)
    (hk : k < -1/16) (he : 4*y^2*j = -v*k) : 9*v/64 ≤ j := by
  have hg : v/16 ≤ 4*y^2*j := by nlinarith [mul_lt_mul_of_pos_left hk hv]
  have hj : 0 < j := pos_of_mul_pos_right (show 0 < 4*y^2*j by linarith)
    (mul_nonneg (by norm_num) (sq_nonneg y))
  have hy2 : y^2 ≤ 1/9 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hy2 hj.le]

theorem left_column (q f a : ℝ) (hr : q ≤ 0)
    (hf : 5/16 ≤ f) (ht : 3*f ≤ (q+1)*(2-q)) (ha : -q/2 ≤ a) (hb : a ≤ 1) :
    2*f ≤ G q f a ∧ G q f a ≤ 4*f ∧ G q f a ≤ 2 := by
  have h1 := mul_le_mul_of_nonpos_left ha hr
  have h2 := mul_le_mul_of_nonpos_left hb hr
  unfold G
  refine ⟨?_,?_,?_⟩ <;> nlinarith [sq_nonneg (q+1/2)]

theorem right_column (q f a : ℝ) (hl : 0 ≤ q) (hr : q ≤ 1/2)
    (hf : 1/2 ≤ f) (ht : 3*f ≤ (q+1)*(2-q)) (ha : -q/2 ≤ a) (hb : a ≤ 1) :
    3*f/2 ≤ G q f a ∧ G q f a ≤ 3*f ∧ G q f a ≤ 9/4 := by
  have h1 := mul_le_mul_of_nonneg_left ha hl
  have h2 := mul_le_mul_of_nonneg_left hb hl
  unfold G
  refine ⟨?_,?_,?_⟩ <;> nlinarith [sq_nonneg (q-1/2)]

theorem forcing_left (b v j : ℝ) (hb : 0 < b) (h : b ≤ 2)
    (hv : 2/3 ≤ v) (hj : 9*v/64 ≤ j) : 3/128 ≤ j/b^2 := by
  apply (le_div_iff₀ (pow_pos hb 2)).mpr
  nlinarith

theorem forcing_right (b v j : ℝ) (hb : 0 < b) (h : b ≤ 9/4)
    (hv : 4/3 ≤ v) (hj : 9*v/64 ≤ j) : 1/27 ≤ j/b^2 := by
  apply (le_div_iff₀ (pow_pos hb 2)).mpr
  nlinarith

theorem transport_arithmetic :
    (2:ℝ)*(3/128)/(1+4)=3/320 ∧ (3/2:ℝ)*(1/27)/(1+3)=1/72 := by norm_num

theorem combined (U s E l r : ℝ) (hs : 0 < s)
    (hl : 3/320*(s/2) ≤ l) (hr : 1/72*(s/2) ≤ r)
    (he : 2*U*s*E=l+r) : 67/11520 ≤ U*E := by
  apply le_of_mul_le_mul_right _ hs
  linarith

theorem simplified_constant : (1/180:ℝ)<67/11520 := by norm_num

theorem abel_weight (a x : ℝ) (ha : a ≠ 0) :
    (1/((1/(1+x^2))/a^2+(1-1/(1+x^2))))/(1+x^2)=a^2/(1+a^2*x^2) := by
  have hx : 0 < 1+x^2 := by nlinarith [sq_nonneg x]
  have hax : 0 < 1+a^2*x^2 := by nlinarith [sq_nonneg (a*x)]
  have hden : 1/(1+x^2)/a^2+(1-1/(1+x^2)) =
      (1+a^2*x^2)/((1+x^2)*a^2) := by field_simp; ring
  rw [hden]
  field_simp

end Bounds

#print axioms last_crossing
#print axioms from_center
#print axioms tail_polynomial
#print axioms tail_barrier
#print axioms derivative_barrier
#print axioms elimination
#print axioms zero_identity
#print axioms quadratic
#print axioms at_zero
#print axioms barrier_on
#print axioms lower_quarter
#print axioms third_derivative
#print axioms shifted_identity
#print axioms shifted_quadratic
#print axioms at_shift
#print axioms factorization
#print axioms sign_from_barrier
#print axioms branch_first
#print axioms branch_second
#print axioms quotient_numerator
#print axioms circular
#print axioms noncentral
#print axioms positive_derivative
#print axioms branch_order
#print axioms upgraded_barrier
#print axioms uniform_J
#print axioms left_column
#print axioms right_column
#print axioms forcing_left
#print axioms forcing_right
#print axioms transport_arithmetic
#print axioms combined
#print axioms simplified_constant
#print axioms abel_weight

end TFAngle
