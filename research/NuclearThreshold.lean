import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-! Finite algebra from Nuclear-Threshold.tex. Functional calculus, the
many-body arguments, spectral estimates and limits remain on paper. -/

namespace NuclearThreshold

/-- Four blocks of the centred local count before second quantization. -/
theorem count_blocks {A : Type*} [Ring A] (D Q : A) :
    D = (1-Q)*D*(1-Q)+Q*D*Q+Q*D*(1-Q)+(1-Q)*D*Q := by
  noncomm_ring

theorem complement_commutator {A : Type*} [Ring A] (D Q : A)
    (h : Q*Q = Q) :
    Q*D*(1-Q)*((1-Q)*D*Q)-(1-Q)*D*Q*(Q*D*(1-Q)) =
      Q*D*(1-Q)*D*Q-(1-Q)*D*Q*D*(1-Q) := by
  have hc : (1-Q)*(1-Q) = 1-Q := by
    rw [sub_mul, one_mul, mul_sub, mul_one, h, sub_self, sub_zero]
  simp only [← mul_assoc]
  rw [mul_assoc (Q*D) (1-Q), hc, mul_assoc ((1-Q)*D) Q Q, h]

theorem count_absorption {x y z : ℝ} (h : x^2 ≤ y+x*z) :
    x^2 ≤ 2*y+z^2 := by nlinarith [sq_nonneg (x-z)]

theorem cross_cost {m t s : ℝ} (hm : m ≤ s) (ht : 0 ≤ t) (hts : t ≤ s) :
    m*t^2 ≤ s^2*t := by
  have h0 : 0 ≤ s := ht.trans hts
  calc
    _ ≤ s*t^2 := mul_le_mul_of_nonneg_right hm (sq_nonneg t)
    _ = (s*t)*t := by ring
    _ ≤ (s*s)*t :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hts h0) ht
    _ = _ := by ring

/-- Powers in the switch of the two estimates for large balls. -/
theorem field_balance :
    -(2:ℝ)/3/4+2/5*(3/4) = 1/3-2/5/2 ∧
    (1:ℝ)/3-2/5/2-1 = -13/15 := by constructor <;> norm_num

/-- Coulomb completion of the square in a symmetric bilinear pairing. -/
theorem coulomb_split (k d dref cross : ℝ) :
    k+d = (k+cross)+(d-cross+dref)-dref := by ring

theorem tf_trial (k a d p : ℝ) (h : k = a-2*d-p) :
    k-a+d = -p-d := by linarith

theorem sphere_balance {a s : ℝ} (hs : 0 < s) (ha : a = s^2) :
    a/s = s := by rw [ha]; field_simp

theorem localized_kinetic (u v m n : ℝ) :
    (u*n+v*m)^2-u^2*n^2 = v^2*m^2+2*u*v*m*n := by ring

theorem ball_cost {second m z : ℝ} (h : m^2 ≤ second)
    (h' : m*z ≤ second) :
    -(min (m^2) (m*z)) ≤ second-m^2-m*z := by
  rw [neg_le]
  exact le_min (by linarith) (by linarith)

theorem variance_tail {small large diag err : ℝ}
    (hs : -err ≤ small) (h : small + (large-diag) ≤ err) :
    large ≤ 2*err+diag := by linarith

theorem localized_repulsion (pair direct diag err : ℝ)
    (hp : direct - err ≤ pair+diag) : direct - diag - err ≤ pair := by linarith

/-- Dividing the outer-annulus cost by the mass. -/
theorem affinity {L I c C m : ℝ} (hl : 0 < L) (hc : 0 < c)
    (hi : 0 ≤ I) (hm : c/L^3 ≤ m) (he : I*m ≤ C/L^7) :
    I ≤ C/(c*L^4) := by
  have h := (mul_le_mul_of_nonneg_left hm hi).trans he
  field_simp at h ⊢
  linarith

/-- Strict margins in the comparison with the screened projection. -/
theorem error_margins :
    (6:ℝ)/7-17/20 = 1/140 ∧ (13:ℝ)/15-17/20 = 1/60 ∧
    (17:ℝ)/40-(1/3)*(5/4) = 1/120 ∧ (3:ℝ)/4-2/3 = 1/12 := by
  norm_num

/-- Differentiation of the radial boundary form after inserting u'' = -K u. -/
theorem radial_boundary (r u v k dk : ℝ) :
    v^2+k*u^2+r*(2*v*(-k*u)+dk*u^2+2*k*u*v)-(v^2+u*(-k*u)) =
        (2*k+r*dk)*u^2 := by ring

theorem screened_virial {r : ℝ} (hr : 0 < r) (E b v dv : ℝ) :
    2*(2*E+2/r-2*v-b/r^2)+r*(-2/r^2-2*dv+2*b/r^3) =
        4*E+2/r-4*v-2*r*dv := by
  field_simp
  ring

theorem positive_virial {r E v dv : ℝ} (hr : 0 < r)
    (h : 4*(v-E)*r ≤ 1) (hd : dv ≤ 0) :
    1/r ≤ 4*E+2/r-4*v-2*r*dv := by
  have hh : 4*(v-E) ≤ 1/r := (le_div_iff₀ hr).mpr h
  have two : 2/r = 2*(1/r) := by ring
  rw [two]
  linarith [mul_nonpos_of_nonneg_of_nonpos hr.le hd]

theorem wick_linear (p x a : ℝ) :
    p*(1-p)*(x-a)^2 = p*x^2+(1-p)*a^2-(p*x+(1-p)*a)^2 := by ring

theorem wick_pair (p q a b c d : ℝ) :
    (a-p)*(d-q)-b*c = (a*d-b*c)-p*d-q*a+p*q := by ring

theorem overlap {p q M : ℝ} (hp : 1/2 ≤ p) (hp' : p ≤ 1)
    (hm : 0 < M) (hc : p^2 ≤ M*q) : 1/(2*M) ≤ 2-2*(p-q) := by
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hp' hm.le]

/-- High-space polar identity in block form. -/
theorem polar_sum {A : Type*} [Ring A] (Q K L a b : A)
    (h : Q*Q = Q) :
    (a*Q+b*(1-Q))*(Q*K+(1-Q)*L) +
      (-(a*(1-Q))+b*Q)*(-(1-Q)*K+Q*L) = a*K+b*L := by
  calc
    _ = a*K+b*L+2*(a*(Q*Q-Q)*K+b*(Q*Q-Q)*L) := by noncomm_ring
    _ = _ := by rw [h]; simp

theorem square_root_loss {x s : ℝ} (hs : 0 ≤ s)
    (h : s^2 = 1-x^2) : 1-s ≤ x^2 := by
  have h1 : s ≤ 1 := by nlinarith [sq_nonneg x]
  nlinarith [mul_le_mul_of_nonneg_left h1 hs]

theorem ladder_determinant (x : ℝ) :
    (1-x^2)*(1-x^2) - x*((-2+x^2)*x) = 1 := by ring

theorem ladder_invariant (x u v : ℝ) :
    (2-x^2)*((1-x^2)*u+x*v)^2+((-2+x^2)*x*u+(1-x^2)*v)^2 =
        (2-x^2)*u^2+v^2 := by ring

theorem lagrange_weights {x y z : ℝ} (h : x ≠ y) (a b : ℝ) :
    ((z-y)/(x-y))*(a*x+b)+((z-x)/(y-x))*(a*y+b) = a*z+b := by
  have h' : x-y ≠ 0 := sub_ne_zero.mpr h
  have h'' : y-x ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
  field_simp
  ring

theorem weighted_gradient (a da f df : ℝ) :
    (a*df+da*f)^2 = a^2*df^2+2*a*da*f*df+da^2*f^2 := by ring

theorem filtered_position {Z b : ℝ} (hz : 0 < Z) (hb : 0 < b)
    (h : Z^3*b^4 = 1) : (1/Z)^3/b = b^3 := by
  field_simp
  linarith

theorem low_block {b r s t : ℝ} (ht : 0 < t) :
    (r^2*(s*r^3)*(t*r^3)*(b/t^2))^2 = (b*r^8*(s/t))^2 := by
  field_simp

theorem ramp_derivative (p q a b s : ℝ) :
    (q+s*(p-q))*a+(1-q-s*(p-q))*b =
      q*a+(1-q)*b+s*((p-q)*(a-b)) := by ring

theorem variance_bernoulli (p : ℝ) : p*(1-p) ≤ 1/4 := by
  nlinarith [sq_nonneg (p-1/2)]

theorem ramp_good {m x y n : ℝ} (hn : 1 ≤ n)
    (hxl : m-(2*n+1) ≤ x) (hxr : x ≤ m+(2*n+1))
    (hyl : x-n ≤ y) (hyr : y ≤ x+n) :
    m-8*n ≤ y ∧ y+1 ≤ m+8*n := by constructor <;> linarith

theorem chernoff_exponent {n : ℝ} (hn : 0 < n) (M : ℝ) :
    n*(2*M/n)^2/8-(2*M/n)*(M/2) = -M^2/(2*n) := by
  field_simp
  ring

#print axioms count_blocks
#print axioms complement_commutator
#print axioms count_absorption
#print axioms cross_cost
#print axioms field_balance
#print axioms coulomb_split
#print axioms tf_trial
#print axioms sphere_balance
#print axioms localized_kinetic
#print axioms ball_cost
#print axioms variance_tail
#print axioms localized_repulsion
#print axioms affinity
#print axioms error_margins
#print axioms radial_boundary
#print axioms screened_virial
#print axioms positive_virial
#print axioms wick_linear
#print axioms wick_pair
#print axioms overlap
#print axioms polar_sum
#print axioms square_root_loss
#print axioms ladder_determinant
#print axioms ladder_invariant
#print axioms lagrange_weights
#print axioms weighted_gradient
#print axioms filtered_position
#print axioms low_block
#print axioms ramp_derivative
#print axioms variance_bernoulli
#print axioms ramp_good
#print axioms chernoff_exponent

end NuclearThreshold
