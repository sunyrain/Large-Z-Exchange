import Mathlib.Data.Real.Basic
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Finite algebra for Conditional-Response.tex. In particular the field
commutation below is for a list of arbitrary length. Estimates on actual
columns and spectral bands remain analytic inputs. -/
namespace ConditionalResponse

section Signed
variable {A : Type*} [Ring A]

def spinSign : ℕ → A → A
  | 0, a => a
  | n+1, a => -spinSign n a

theorem signed_add (n : ℕ) (a b : A) :
    spinSign n (a+b) = spinSign n a + spinSign n b := by
  induction n with
  | zero => rfl
  | succ n ih => rw [spinSign, spinSign, spinSign, ih, neg_add]

theorem signed_sub (n : ℕ) (a b : A) :
    spinSign n (a-b) = spinSign n a - spinSign n b := by
  induction n with
  | zero => rfl
  | succ n ih => rw [spinSign, spinSign, spinSign, ih, neg_sub, neg_sub_neg]

theorem signed_right (n : ℕ) (a b : A) :
    spinSign n a * b = spinSign n (a*b) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [spinSign, neg_mul, ih, spinSign]

theorem signed_left (n : ℕ) (a b : A) :
    a * spinSign n b = spinSign n (a*b) := by
  induction n with
  | zero => rfl
  | succ n ih => rw [spinSign, mul_neg, ih, spinSign]

/-- Contractions with the current creator, or with one to its right. -/
def contract (k : A → A) : List A → A
  | [] => 0
  | v :: vs => v * contract k vs + spinSign vs.length (k v * vs.prod)

theorem move_to_bra (d : A) (k : A → A) (vs : List A)
    (h : ∀ v ∈ vs, v*d+d*v = k v) :
    vs.prod*d = contract k vs + spinSign vs.length (d*vs.prod) := by
  induction vs with
  | nil => simp [contract, spinSign]
  | cons v vs ih =>
    have hv : v*d = k v - d*v := eq_sub_of_add_eq (h v (by simp))
    have hi := ih (fun w hw => h w (List.mem_cons_of_mem v hw))
    rw [List.prod_cons, mul_assoc, hi, mul_add, signed_left, ← mul_assoc v d, hv,
        sub_mul, signed_sub, contract, List.length_cons, spinSign, mul_assoc d]
    abel

/-- The signed field insertion of Section 6, including its exceptional input. -/
theorem field_string (d u m c : A) (k : A → A) (vs : List A)
    (h : ∀ v ∈ vs, v*d+d*v = k v) (hm : m*d = d*m-u) :
    vs.prod*m*d*c = -(vs.prod*u*c) + contract k vs*m*c +
      spinSign vs.length (d*vs.prod*m*c) := by
  rw [mul_assoc vs.prod m d, hm, mul_sub, ← mul_assoc vs.prod d,
      move_to_bra d k vs h, add_mul, sub_mul, add_mul, signed_right, signed_right]
  abel

theorem single_center (v m d u w : A)
    (hm : m*d = d*m-u) (hc : v*d+d*v=w) :
    v*m*d = w*m-d*v*m-v*u := by
  have hv : v*d=w-d*v := eq_sub_of_add_eq hc
  rw [mul_assoc, hm, mul_sub, ← mul_assoc, hv, sub_mul]

theorem two_center (v w m d u p q : A)
    (hm : m*d=d*m-u) (hp : v*d+d*v=p) (hq : w*d+d*w=q) :
    v*w*m*d = v*q*m - p*w*m + d*v*w*m - v*w*u := by
  have hv : v*d=p-d*v := eq_sub_of_add_eq hp
  have hw : w*d=q-d*w := eq_sub_of_add_eq hq
  rw [mul_assoc (v*w), hm, mul_sub, ← mul_assoc, mul_assoc v w d, hw, mul_sub,
      ← mul_assoc v d w, hv, sub_mul]
  noncomm_ring

end Signed

section Scalars
variable {a b c d x y z t : ℝ}

theorem one_center (n g k : ℝ) : (g*n-k)-n*g = -k := by ring

theorem two_center_det (a b c d n u v r s : ℝ) :
    a*(d*n-v*s) - b*(c*n-v*r) + u*(c*s-d*r) - n*(a*d-b*c) =
      -(u*r*d+a*v*s-u*s*c-b*v*r) := by ring

theorem first_wedge (a b c d x y z t w : ℝ) :
    (a-w*x)*(d-w*t)-(b-w*y)*(c-w*z) =
     (a*d-b*c)-w*(x*d+a*t-y*c-b*z)+w^2*(x*t-y*z) := by ring

theorem replacement (a b c d : ℝ) :
    a*b-c*d = (a-c)*b+c*(b-d) := by ring

theorem centering_shift (a b c d : ℝ) :
    a*b-c*d-(a-c)*d=a*(b-d) := by ring

theorem largest_piece (e x y : ℝ) :
    (e/x)*y = e*(y/x) := by
  ring

theorem geometric_step (r : ℝ) (hr : 0 ≤ r) (hr' : r ≤ 1) :
    r^2 ≤ r := by nlinarith

theorem mean_cut : (1/3 : ℝ)-(4/9)/2=1/9 ∧ -1/3+4/9=(1/9 : ℝ) := by
  constructor <;> norm_num

theorem exponent_gaps :
    (8/9 : ℝ)-13/15=1/45 ∧ (13/15 : ℝ)-3/4=7/60 ∧
    (3/4 : ℝ)-2/3=1/12 ∧ (2/3 : ℝ)*(9/8)=3/4 := by
  norm_num

theorem shell_width (u v : ℝ) (hu : 3.08 < u ∧ u < 3.37)
    (hv : 2.25 < v ∧ v < 2.82) :
    0.26 < u-v ∧ u-v < 1.12 := by
  constructor <;> linarith

theorem common_calibration (u v q : ℝ) (hq : 0 < q) (hab : 0.26 < u-v) :
    q*v-q*u < -(0.26*q) := by nlinarith

theorem distance_by_slope {m e x y : ℝ} (hm : 0 < m)
    (h : m*|x-y| ≤ e) : |x-y| ≤ e/m := by
  rw [le_div_iff₀ hm, mul_comm]
  exact h

end Scalars

#print axioms signed_add
#print axioms signed_sub
#print axioms signed_right
#print axioms signed_left
#print axioms move_to_bra
#print axioms field_string
#print axioms single_center
#print axioms two_center
#print axioms one_center
#print axioms two_center_det
#print axioms first_wedge
#print axioms replacement
#print axioms centering_shift
#print axioms largest_piece
#print axioms geometric_step
#print axioms mean_cut
#print axioms exponent_gaps
#print axioms shell_width
#print axioms common_calibration
#print axioms distance_by_slope

end ConditionalResponse
