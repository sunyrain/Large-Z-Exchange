import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

/-!
Some exact finite steps in Nuclear-Crossover.tex. No spectral, Fock space
or convergence statement is inferred from these algebraic checks.
-/
namespace NuclearCrossover

section Ladder

theorem step_size (u τ : ℝ) (hu : u ≠ 0) :
    (1/u-u)^2+(2-u^2+2*τ) = 1/u^2+2*τ := by
  field_simp
  ring

theorem sine_cosine (u τ : ℝ) :
    u^2*(2-u^2+2*τ)+(1-u^2)^2 = 1+2*τ*u^2 := by ring

noncomputable def raisePair (d p h : ℝ) (w : ℝ × ℝ) : ℝ × ℝ :=
  ((d*w.1+w.2)/h, (-p*w.1+d*w.2)/h)

def wr (v w : ℝ × ℝ) : ℝ := v.1*w.2-v.2*w.1

theorem step_wr (d p h : ℝ) (v w : ℝ × ℝ) (hc : h^2 = d^2+p) (hh : h ≠ 0) :
    wr (raisePair d p h v) (raisePair d p h w) = wr v w := by
  have hp : p = h^2-d^2 := by linarith
  rw [hp]
  unfold wr raisePair
  dsimp only
  field_simp
  ring

structure Step where
  d : ℝ
  p : ℝ
  h : ℝ
  size : h^2 = d^2+p
  nonzero : h ≠ 0

noncomputable def ladder : List Step → ℝ × ℝ → ℝ × ℝ
  | [], v => v
  | s :: tail, v => ladder tail (raisePair s.d s.p s.h v)

theorem ladder_wr (steps : List Step) (v w : ℝ × ℝ) :
    wr (ladder steps v) (ladder steps w) = wr v w := by
  induction steps generalizing v w with
  | nil => rfl
  | cons s tail ih =>
    rw [ladder, ladder, ih, step_wr s.d s.p s.h _ _ s.size s.nonzero]

theorem phase_slope (z r : ℝ) (hr : r ≠ 0) (hr2 : r^2 = 2-z^2) :
    (2*z*r-(1+z^2)*z/r)/3 = z*(1-z^2)/r := by
  field_simp
  linear_combination 2*z*hr2

theorem wr_increment (a b c x y h : ℝ) (hh : h ≠ 0) :
    x * ((c-2*h*b)*y/h) - ((c-2*h*a)*x/h)*y = 2*(a-b)*x*y := by
  field_simp
  ring

theorem energy_mesh (R n : ℝ) (hn : 0 < n) :
    -R/(2*(n+1)^2) - -R/(2*n^2) = R*(2*n+1)/(2*n^2*(n+1)^2) := by
  field_simp
  ring

theorem angular_weight (z : ℝ) : (1+z)^2*(2-z) = 2+3*z-z^3 := by ring

theorem angular_mass :
    ((2*2 + 3*2^2/2 - 2^4/4 : ℝ)/18) = 1/3 := by norm_num

theorem full_signal (α p : ℝ) (hp : p ≠ 0) :
    (4*α)^2*4*(1/3)/(4*p)^2*(p^2/8)=α^2/6 := by
  field_simp
  ring

end Ladder

section Tangents

theorem kernel_geometric (x y : ℝ) :
    2*((1-x)*y+x*(1-y)) = 1-(1-2*x)*(1-2*y) := by ring

theorem kernel_shift (a b r : ℝ) (h : 0 < a^2+b^2) :
    a*(-a*r/(a^2+b^2))+b*(-b*r/(a^2+b^2)) = -r := by
  field_simp
  ring

theorem minimal_rotation (a b x y r : ℝ) (h : a*x+b*y = r) :
    (a^2+b^2)*(x^2+y^2) = r^2+(b*x-a*y)^2 := by
  rw [← h]
  ring

theorem optimal_cost (a b x y r : ℝ) (h : a*x+b*y = r) (hp : 0 < a^2+b^2) :
    r^2/(a^2+b^2) ≤ x^2+y^2 := by
  apply (div_le_iff₀ hp).2
  rw [mul_comm (x^2+y^2), minimal_rotation a b x y r h]
  exact le_add_of_nonneg_right (sq_nonneg _)

theorem symmetric_cost (a b : ℝ) (h : 0 < a^2+b^2) :
    (a/(a^2+b^2))^2+(b/(a^2+b^2))^2 = 1/(a^2+b^2) := by
  field_simp

theorem sign_hessian (x y : ℝ) : (1-x)*y-x*(1-y) = y-x := by ring

theorem commutator_correction (a b : ℝ) :
    (a^2-b^2)^2+(a-b)^4 =
      4*(a-b)*(a^3-b^3)-2*(a^2-b^2)^2 := by ring

theorem correction_bound (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^4 ≤ (a^2-b^2)^2 := by
  nlinarith [mul_nonneg (mul_nonneg ha hb) (sq_nonneg (a-b))]

theorem cycle_diagonal (s : ℝ) : 4*((1/4)*(3/4)/s)-2*((1/2)*(1/2)/s) =
    (1/2)*(1/2)/s := by ring

theorem coefficient_limit (α d b low high err : ℝ)
    (hb : 0 < b)
    (ha : -err*b^2 ≤ b*α-d) (ha' : b*α-d ≤ err*b^2)
    (hs : low*b ≤ d) (hs' : d ≤ high*b) :
    low-err*b ≤ α ∧ α ≤ high+err*b := by
  exact ⟨le_of_mul_le_mul_left (by nlinarith : b*(low-err*b) ≤ b*α) hb,
         le_of_mul_le_mul_left (by nlinarith : b*α ≤ b*(high+err*b)) hb⟩

end Tangents

section Testing

/-- The weighted square completion for the spectral overlap of a pair of modes. -/
theorem weighted_split (p q x y : ℝ) :
    (p+q)*(p*x^2+q*y^2) = p*q*(x+y)^2+(p*x-q*y)^2 := by ring

theorem harmonic_projection (p q x y u v : ℝ) (h : 0 < p+q) :
    (p*q/(p+q))*((x+y)^2+(u+v)^2) ≤ p*(x^2+u^2)+q*(y^2+v^2) := by
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ h).2
  nlinarith [weighted_split p q x y, weighted_split p q u v,
    sq_nonneg (p*x-q*y), sq_nonneg (p*u-q*v)]

theorem rank_one_gap (p q r x : ℝ) (h : x*(p+q-x) = p*q*r) (hp : 0 < p+q) :
    x-p*q*r/(p+q) = x^2/(p+q) := by
  field_simp
  linarith

theorem harmonic_normalization (d h t : ℝ)
    (h₁ : h ≤ 1-d/2) (h₂ : 1-d/2-h ≤ t/2) :
    0 ≤ 2-d-2*h ∧ 2-d-2*h ≤ t := by constructor <;> linarith

theorem exponent_first (p : ℝ) (hp : 0 < p) :
    4/p^2*(p^2/4-1) = 1-4/p^2 := by
  field_simp

theorem exponent_second (p : ℝ) (hp : 0 < p) :
    4/p^2*(4*(-1-p/2+3*p^2/8)-2*(p^2/4-1)) = 4-8/p-8/p^2 := by
  field_simp
  ring

theorem strict_gap (p : ℝ) (hp : 31/10 < p) :
    1-4/p^2 < 4-8/p-8/p^2 := by
  have hp0 : 0 < p := by linarith
  field_simp
  nlinarith [sq_nonneg (p-31/10)]

theorem quadratic_coefficient (p : ℝ) (hp : 0 < p) :
    4/p^2*(2*p^2+p^2-p^4/4) = 12-p^2 := by
  field_simp
  ring

end Testing

#print axioms step_size
#print axioms sine_cosine
#print axioms step_wr
#print axioms ladder_wr
#print axioms phase_slope
#print axioms wr_increment
#print axioms energy_mesh
#print axioms angular_weight
#print axioms angular_mass
#print axioms full_signal
#print axioms kernel_geometric
#print axioms kernel_shift
#print axioms minimal_rotation
#print axioms optimal_cost
#print axioms symmetric_cost
#print axioms sign_hessian
#print axioms commutator_correction
#print axioms correction_bound
#print axioms cycle_diagonal
#print axioms coefficient_limit
#print axioms weighted_split
#print axioms harmonic_projection
#print axioms rank_one_gap
#print axioms harmonic_normalization
#print axioms exponent_first
#print axioms exponent_second
#print axioms strict_gap
#print axioms quadratic_coefficient

end NuclearCrossover
