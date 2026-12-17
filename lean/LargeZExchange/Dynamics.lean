import LargeZExchange.Orbit
import Mathlib.Analysis.Calculus.Deriv.Inverse

/-! The map used by the displacement integral solves the zero-energy
Kepler initial value problem. The two components refer to the nonorthogonal
unit vectors e_r and ω, whose scalar product is m. -/

noncomputable section
namespace LargeZExchange.Kepler
open Set Real Filter
open scoped Topology

def gram (m a b : ℝ) := a^2 + 2*m*a*b + b^2
def radial (m u : ℝ) := 1 + 2*m*u + u^2
def parameter (m t : ℝ) := Function.invFun (fun u => time u m) t
def aPos (u : ℝ) := 1 - u^2
def bPos (m u : ℝ) := 2*u + 2*m*u^2
def aVel (m u : ℝ) := -u / radial m u
def bVel (m u : ℝ) := (1+2*m*u) / radial m u

variable {m : ℝ}

theorem radial_pos (hm : m ∈ Ioo (-1:ℝ) 1) (u : ℝ) : 0 < radial m u := by
  unfold radial
  nlinarith [(sq_lt_one_iff_abs_lt_one m).mpr (abs_lt.mpr hm), sq_nonneg (u+m)]

theorem time_onto (hm : m ∈ Ioo (-1:ℝ) 1) :
    Function.Surjective (fun u => time u m) := by
  intro t
  rcases lt_trichotomy 0 t with ht | rfl | ht
  · have h : t ∈ (fun u => time u m) '' Ioi 0 := by rw [time_image hm]; exact ht
    obtain ⟨u, _, hu⟩ := h
    exact ⟨u, hu⟩
  · exact ⟨0, by simp [time]⟩
  have hn : -m ∈ Ioo (-1:ℝ) 1 := ⟨by linarith [hm.2], by linarith [hm.1]⟩
  have h : -t ∈ (fun u => time u (-m)) '' Ioi 0 := by
    rw [time_image hn]
    exact neg_pos.mpr ht
  obtain ⟨u, _, hu⟩ := h
  refine ⟨-u, ?_⟩
  dsimp only [time] at hu ⊢
  linarith

theorem time_parameter (hm : m ∈ Ioo (-1:ℝ) 1) (t : ℝ) : time (parameter m t) m = t :=
  Function.rightInverse_invFun (time_onto hm) t

theorem parameter_initial (hm : m ∈ Ioo (-1:ℝ) 1) : parameter m 0 = 0 :=
  (time_strict hm).injective ((time_parameter hm 0).trans (by simp [time]))

theorem parameter_deriv (hm : m ∈ Ioo (-1:ℝ) 1) (t : ℝ) :
    HasDerivAt (parameter m) (2 * radial m (parameter m t))⁻¹ t := by
  let e := StrictMono.orderIsoOfSurjective _ (time_strict hm) (time_onto hm)
  have he : parameter m = ⇑e.symm := by
    funext x
    exact e.injective ((time_parameter hm x).trans (e.apply_symm_apply x).symm)
  have hc : Continuous (parameter m) := he.symm ▸ e.symm.continuous
  apply HasDerivAt.of_local_left_inverse hc.continuousAt (time_deriv _ _)
    (mul_pos (by norm_num) (radial_pos hm _)).ne'
  exact Eventually.of_forall (time_parameter hm)

theorem position_norm (hm : m ∈ Ioo (-1:ℝ) 1) (u : ℝ) :
    √(gram m (aPos u) (bPos m u)) = radial m u := by
  rw [show gram m (aPos u) (bPos m u) = radial m u ^ 2 by
        unfold gram aPos bPos radial; ring, sqrt_sq (radial_pos hm u).le]

theorem displacement_norm (hm : m ∈ Ioo (-1:ℝ) 1) {t : ℝ} (ht : 0 ≤ t) :
    √(gram m (aPos (parameter m t) - 1) (bPos m (parameter m t))) = displacement m t := by
  have hu : 0 ≤ parameter m t := by
    rw [← (time_strict hm).le_iff_le, time_parameter hm]
    simpa [time]
  change _ = distance (parameter m t) m
  set u := parameter m t
  rw [show gram m (aPos u - 1) (bPos m u) = (2*u)^2 * (1 + m*u + u^2/4) by
        unfold gram aPos bPos; ring, sqrt_mul (sq_nonneg _), sqrt_sq (by positivity)]
  rfl

theorem speed_squared (hm : m ∈ Ioo (-1:ℝ) 1) (u : ℝ) :
    gram m (aVel m u) (bVel m u) = 1 / radial m u := by
  have hr := radial_pos hm u
  unfold gram aVel bVel
  field_simp
  unfold radial
  ring

theorem initial_data (hm : m ∈ Ioo (-1:ℝ) 1) :
    (aPos (parameter m 0), bPos m (parameter m 0), aVel m (parameter m 0),
      bVel m (parameter m 0)) = (1, 0, 0, 1) := by
  simp [parameter_initial hm, aPos, bPos, aVel, bVel, radial]

theorem position_deriv (hm : m ∈ Ioo (-1:ℝ) 1) (t : ℝ) :
    HasDerivAt (aPos ∘ parameter m) (aVel m (parameter m t)) t ∧
    HasDerivAt (bPos m ∘ parameter m) (bVel m (parameter m t)) t := by
  have h := parameter_deriv hm t
  have hr := radial_pos hm (parameter m t)
  constructor
  · convert (h.pow 2).const_sub 1 using 1
    unfold aVel
    field_simp
    ring
  convert (h.const_mul 2).add ((h.pow 2).const_mul (2*m)) using 1
  unfold bVel
  field_simp
  ring

/-- With speed and length normalized at the initial point the equation is
Y'' = -Y / (2 |Y|³), component by component. -/
theorem acceleration (hm : m ∈ Ioo (-1:ℝ) 1) (t : ℝ) :
    HasDerivAt (aVel m ∘ parameter m) (-aPos (parameter m t)/(2*radial m (parameter m t)^3)) t ∧
    HasDerivAt (bVel m ∘ parameter m) (-bPos m (parameter m t)/(2*radial m (parameter m t)^3)) t := by
  have h := parameter_deriv hm t
  have hr := radial_pos hm (parameter m t)
  have hd := (((h.const_mul (2*m)).const_add 1).add (h.pow 2))
  constructor
  · convert h.neg.div hd hr.ne' using 1
    simp only [Pi.add_apply, Pi.pow_apply, Pi.neg_apply]
    unfold aPos
    change _ = (_ * radial m _ - _ * _) / (radial m _)^2
    field_simp
    unfold radial
    ring
  convert ((h.const_mul (2*m)).const_add 1).div hd hr.ne' using 1
  simp only [Pi.add_apply, Pi.pow_apply]
  unfold bPos
  change _ = (_ * radial m _ - _ * _) / (radial m _)^2
  field_simp
  unfold radial
  ring

end LargeZExchange.Kepler
