import LargeZExchange
import Lean

/-!
Inspect the loaded Lean environment, including private and generated declarations.
Traverse transitive dependencies once, sharing the visited set across the project.
-/

open Lean

set_option maxHeartbeats 4000000 in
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
