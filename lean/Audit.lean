import LargeZExchange
import Lean

/-!
Inspect the loaded Lean environment, including private and generated declarations.
Traverse transitive dependencies once, sharing the visited set across the project.
-/

open Lean

set_option maxHeartbeats 8000000 in
run_cmd do
  let env ← getEnv
  let allowed : Array Name := #[`propext, `Classical.choice, `Quot.sound]
  let mut modules := 0
  let mut roots : Array Name := #[]
  for name in env.header.moduleNames do
    unless (`LargeZExchange).isPrefixOf name do continue
    let some idx := env.getModuleIdx? name | throwError "Missing module {name}"
    let data := env.header.moduleData[idx.toNat]!
    if name != `LargeZExchange then
      modules := modules + 1
      if data.constants.isEmpty then throwError "Empty proof module {name}"
    for decl in data.constants do
      if decl.isAxiom then throwError "New axiom {decl.name}"
      if decl.isUnsafe then throwError "Unsafe declaration {decl.name}"
      roots := roots.push decl.name
  if roots.isEmpty then throwError "No project declarations"
  let visit : CollectAxioms.M Unit := roots.forM CollectAxioms.collect
  let (_, deps) := (visit.run env).run {}
  for ax in deps.axioms do
    unless allowed.contains ax do throwError "Unexpected axiom {ax}"
  logInfo m!"Audited {roots.size} declarations across {modules} proof modules."
  logInfo m!"Transitive axioms: {deps.axioms}"

open LargeZExchange
#print axioms Kepler.jacobian
#print axioms Kepler.orbit_time_substitution
#print axioms Kepler.orbit_eq_band
#print axioms Kepler.orbit_finite
#print axioms Kepler.free_path
#print axioms Kepler.trajectory_limit
#print axioms Kepler.trajectory_smooth_limit
#print axioms Kepler.boundary_limit
#print axioms Kepler.sharp_error
#print axioms Kepler.sharp_limit
#print axioms Kepler.averaged_limit
#print axioms scaled_smooth_limit
#print axioms Search.right_derivative
#print axioms Rounding.fixed_number
#print axioms Rounding.fixed_number_countable
#print axioms Rounding.countable_pair_cost
#print axioms uniform_exchange_of_B_T_G
#print axioms Kepler.initial_data
#print axioms Kepler.displacement_norm
#print axioms Kepler.speed_squared
#print axioms Kepler.position_deriv
#print axioms Kepler.acceleration
#print axioms Near.average_error
#print axioms Near.near_limit
#print axioms Screening.accumulated_error
#print axioms Screening.smooth_log_coefficient
#print axioms Flux.limit
#print axioms Flux.combined_limit
#print axioms Annuli.sum_vanishes
#print axioms Annuli.projector_of_local
#print axioms uniform_exchange_of_annuli_T_G
#print axioms GGA.coefficient_limit
#print axioms GGA.small_gradient_limit
#print axioms GGA.factor_range
#print axioms GGA.gradient_incompatibility
#print axioms GGA.radial_integrable
#print axioms GGA.radial_limit
#print axioms GGA.integer_target
#print axioms GGA.calibration_unique
#print axioms Examples.weight_mass
#print axioms Replacement.error_estimate
#print axioms Replacement.replacement_of_local
#print axioms Ensemble.absorb
#print axioms Ensemble.exterior_limit
#print axioms Ensemble.ensemble_of_local
#print axioms uniform_exchange_of_local_estimates
#print axioms GGA.interpolation_limit
#print axioms GGA.kinetic_target
#print axioms Gauge.weight_integral
#print axioms Gauge.shift_limit
#print axioms GGA.Neutral.density_deriv
#print axioms GGA.Neutral.reduced_eq
#print axioms GGA.Neutral.energy_eq
#print axioms GGA.Neutral.energy_limit
#print axioms GGA.Neutral.localization

#print axioms LargeZExchange.BlockVariance.pair
#print axioms LargeZExchange.BlockVariance.charge
#print axioms LargeZExchange.BlockVariance.variance
#print axioms LargeZExchange.BlockVariance.comb
#print axioms LargeZExchange.BlockVariance.gauge
#print axioms LargeZExchange.BlockVariance.total
#print axioms LargeZExchange.BlockVariance.reverseBound
#print axioms LargeZExchange.BlockVariance.deficitBound
#print axioms LargeZExchange.BlockVariance.pairCap
#print axioms LargeZExchange.BlockVariance.smallTail
