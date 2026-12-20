"""Check the archived files and optionally run the calculations and Lean proofs."""
import argparse
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def check_files():
    seen = set()
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if path in seen or not path.is_relative_to(ROOT) or not path.is_file():
            raise SystemExit(f"Invalid or missing path: {name}")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise SystemExit(f"SHA-256 mismatch: {name}")
        seen.add(path)
    for name in ("Large-Z-Exchange.pdf", "source/main.tex", "README.md", "CITATION.cff",
                 "lean/lean-toolchain", "lean/checks.txt", "verify.py",
                 "research/check_blocks.py",
                 "research/check_nonradial.py",
                 "research/check_linear.py",
                 "research/check_local.py",
                 "research/check_sharp.py",
                 "research/check_correlation.py",
                 "research/Correlation-Exchange.tex",
                 "research/output/pdf/Correlation-Exchange.pdf",
                 "research/CorrelationExchange.lean",
                 "research/Correlation-Review.zh-CN.md",
                 "research/check_shell.py",
                 "research/Shell-Exchange.tex",
                 "research/output/pdf/Shell-Exchange.pdf",
                 "research/ShellExchange.lean",
                 "research/Shell-Review.zh-CN.md",
                 "research/check_windows.py",
                 "research/Nuclear-Windows.tex",
                 "research/output/pdf/Nuclear-Windows.pdf",
                 "research/NuclearWindows.lean",
                 "research/Windows-Review.zh-CN.md",
                 "research/check_hole.py",
                 "research/Physical-Hole.tex",
                 "research/output/pdf/Physical-Hole.pdf",
                 "research/PhysicalHole.lean",
                 "research/Hole-Review.zh-CN.md",
                 "research/check_lower.py",
                 "research/Correlation-Lower.tex",
                 "research/output/pdf/Correlation-Lower.pdf",
                 "research/CorrelationLower.lean",
                 "research/Lower-Review.zh-CN.md",
                 "research/check_endpoint.py",
                 "research/Nuclear-Endpoint.tex",
                 "research/output/pdf/Nuclear-Endpoint.pdf",
                 "research/NuclearEndpoint.lean",
                 "research/Endpoint-Review.zh-CN.md",
                 "research/check_threshold.py",
                 "research/Nuclear-Threshold.tex",
                 "research/output/pdf/Nuclear-Threshold.pdf",
                 "research/NuclearThreshold.lean",
                 "research/Threshold-Review.zh-CN.md",
                 "research/check_deep.py",
                 "research/Deep-Holes.tex",
                 "research/output/pdf/Deep-Holes.pdf",
                 "research/DeepHoles.lean",
                 "research/Deep-Review.zh-CN.md",
                 "research/check_density_discrepancy.py",
                 "research/Density-Discrepancy.tex",
                 "research/output/pdf/Density-Discrepancy.pdf",
                 "research/DensityDiscrepancy.lean",
                 "research/Density-Review.zh-CN.md",
                 "research/check_radial_interface.py",
                 "research/Radial-Interface.tex",
                 "research/output/pdf/Radial-Interface.pdf",
                 "research/RadialInterface.lean",
                 "research/Interface-Review.zh-CN.md",
                 "research/check_interface_obstruction.py",
                 "research/Interface-Obstruction.tex",
                 "research/output/pdf/Interface-Obstruction.pdf",
                 "research/InterfaceObstruction.lean",
                 "research/Obstruction-Review.zh-CN.md",
                 "research/check_interface_stability.py",
                 "research/Interface-Stability.tex",
                 "research/output/pdf/Interface-Stability.pdf",
                 "research/InterfaceStability.lean",
                 "research/Stability-Review.zh-CN.md",
                 "research/check_interface_transfer.py",
                 "research/Interface-Transfer.tex",
                 "research/output/pdf/Interface-Transfer.pdf",
                 "research/InterfaceTransfer.lean",
                 "research/Transfer-Review.zh-CN.md",
                 "research/check_momentum.py",
                 "research/check_tf_certificate.py",
                 "research/Momentum-Scott.tex",
                 "research/output/pdf/Momentum-Scott.pdf",
                 "research/MomentumScott.lean",
                 "research/Momentum-Review.zh-CN.md",
                 "research/check_tf_angle.py",
                 "research/TF-Angle.tex",
                 "research/output/pdf/TF-Angle.pdf",
                 "research/TFAngle.lean",
                 "research/Angle-Review.zh-CN.md",
                 "research/check_inside_pressure.py",
                 "research/Inside-Pressure.tex",
                 "research/output/pdf/Inside-Pressure.pdf",
                 "research/InsidePressure.lean",
                 "research/Pressure-Review.zh-CN.md",
                 "research/check_inside_response.py",
                 "research/Inside-Response.tex",
                 "research/output/pdf/Inside-Response.pdf",
                 "research/InsideResponse.lean",
                 "research/Inside-Review.zh-CN.md",
                 "research/check_critical_transfer.py",
                 "research/Critical-Transfer.tex",
                 "research/output/pdf/Critical-Transfer.pdf",
                 "research/CriticalTransfer.lean",
                 "research/Critical-Review.zh-CN.md",
                 "research/check_geometry_response.py",
                 "research/Geometry-Response.tex",
                 "research/output/pdf/Geometry-Response.pdf",
                 "research/GeometryResponse.lean",
                 "research/Geometry-Review.zh-CN.md",
                 "research/check_jump_pressure.py",
                 "research/Jump-Pressure.tex",
                 "research/output/pdf/Jump-Pressure.pdf",
                 "research/JumpPressure.lean",
                 "research/Jump-Review.zh-CN.md",
                 "research/check_scalar_interface.py",
                 "research/Scalar-Interface.tex",
                 "research/output/pdf/Scalar-Interface.pdf",
                 "research/ScalarInterface.lean",
                 "research/Scalar-Review.zh-CN.md",
                 "research/check_finite.py",
                 "research/finite_part/README.md",
                 "research/finite_part/requirements.txt",
                 "research/finite_part/boundary.py",
                 "research/finite_part/nuclear.py",
                 "research/finite_part/orbit.py",
                 "research/finite_part/reparam.py",
                 "research/finite_part/reproduce.py",
                 "research/finite_part/nuclear.csv",
                 "research/finite_part/orbit.csv",
                 "research/finite_part/windings.csv",
                 "research/Finite-Exchange.tex",
                 "research/output/pdf/Finite-Exchange.pdf",
                 "research/FiniteExchange.lean",
                 "research/Finite-Review.zh-CN.md",
                 "research/check_displaced.py",
                 "research/Displaced-Edge.tex",
                 "research/output/pdf/Displaced-Edge.pdf",
                 "research/DisplacedEdge.lean",
                 "research/Displaced-Review.zh-CN.md",
                 "research/check_cusp_count.py",
                 "research/Cusp-Count.tex",
                 "research/output/pdf/Cusp-Count.pdf",
                 "research/CuspCount.lean",
                 "research/CuspCount-Review.zh-CN.md",
                 "research/check_implicit.py",
                 "research/Implicit-Count.tex",
                 "research/output/pdf/Implicit-Count.pdf",
                 "research/ImplicitCount.lean",
                 "research/Implicit-Review.zh-CN.md",
                 "research/check_matching.py",
                 "research/Matched-Transition.tex",
                 "research/output/pdf/Matched-Transition.pdf",
                 "research/MatchedTransition.lean",
                 "research/Matching-Review.zh-CN.md",
                 "research/check_edge.py",
                 "research/Edge-Profile.tex",
                 "research/output/pdf/Edge-Profile.pdf",
                 "research/EdgeProfile.lean",
                 "research/Edge-Review.zh-CN.md",
                 "research/check_cyclic.py",
                 "research/Cyclic-Distance.tex",
                 "research/output/pdf/Cyclic-Distance.pdf",
                 "research/CyclicDistance.lean",
                 "research/Cyclic-Review.zh-CN.md",
                 "research/check_transition.py",
                 "research/Transition-Weyl.tex",
                 "research/output/pdf/Transition-Weyl.pdf",
                 "research/TransitionWeyl.lean",
                 "research/Transition-Review.zh-CN.md",
                 "research/check_contact.py",
                 "research/Contact-Weyl.tex",
                 "research/output/pdf/Contact-Weyl.pdf",
                 "research/ContactWeyl.lean",
                 "research/Contact-Review.zh-CN.md",
                 "research/check_free.py",
                 "research/Free-Mixtures.tex",
                 "research/output/pdf/Free-Mixtures.pdf",
                 "research/FreeMixtures.lean",
                 "research/Free-Review.zh-CN.md",
                 "research/check_slater.py",
                 "research/Slater-Mixtures.tex",
                 "research/output/pdf/Slater-Mixtures.pdf",
                 "research/SlaterMixtures.lean",
                 "research/Slater-Review.zh-CN.md",
                 "research/check_measured.py",
                 "research/Measured-Modes.tex",
                 "research/output/pdf/Measured-Modes.pdf",
                 "research/MeasuredModes.lean",
                 "research/Measured-Review.zh-CN.md",
                 "research/check_orbitals.py",
                 "research/Natural-Orbitals.tex",
                 "research/output/pdf/Natural-Orbitals.pdf",
                 "research/NaturalOrbitals.lean",
                 "research/Natural-Review.zh-CN.md",
                 "research/check_spectral.py",
                 "research/Spectral-Response.tex",
                 "research/output/pdf/Spectral-Response.pdf",
                 "research/SpectralResponse.lean",
                 "research/Spectral-Review.zh-CN.md",
                 "research/check_mode.py",
                 "research/Mode-Response.tex",
                 "research/output/pdf/Mode-Response.pdf",
                 "research/ModeResponse.lean",
                 "research/Mode-Review.zh-CN.md",
                 "research/check_cusp.py",
                 "research/Cusp-Response.tex",
                 "research/output/pdf/Cusp-Response.pdf",
                 "research/CuspResponse.lean",
                 "research/Cusp-Review.zh-CN.md",
                 "research/check_fock.py",
                 "research/Fock-Response.tex",
                 "research/output/pdf/Fock-Response.pdf",
                 "research/FockResponse.lean",
                 "research/Fock-Review.zh-CN.md",
                 "research/check_crossover.py",
                 "research/Nuclear-Crossover.tex",
                 "research/output/pdf/Nuclear-Crossover.pdf",
                 "research/NuclearCrossover.lean",
                 "research/Crossover-Review.zh-CN.md",
                 "research/check_conditional.py",
                 "research/Conditional-Response.tex",
                 "research/output/pdf/Conditional-Response.pdf",
                 "research/ConditionalResponse.lean",
                 "research/Conditional-Review.zh-CN.md",
                 "research/check_correction.py",
                 "research/check_displacements.py",
                 "research/Nuclear-Correction.tex",
                 "research/output/pdf/Nuclear-Correction.pdf",
                 "research/NuclearCorrection.lean",
                 "research/Correction-Review.zh-CN.md",
                 "research/check_connected.py",
                 "research/Connected-Pairs.tex",
                 "research/output/pdf/Connected-Pairs.pdf",
                 "research/ConnectedPairs.lean",
                 "research/Connected-Review.zh-CN.md",
                 "research/check_pairtrace.py",
                 "research/Pair-Trace.tex",
                 "research/output/pdf/Pair-Trace.pdf",
                 "research/PairTrace.lean",
                 "research/Trace-Review.zh-CN.md",
                 "research/check_nuclear.py",
                 "research/Nuclear-State.tex",
                 "research/output/pdf/Nuclear-State.pdf",
                 "research/NuclearState.lean",
                 "research/Nuclear-Review.zh-CN.md",
                 "research/Sharp-Exchange.tex",
                 "research/output/pdf/Sharp-Exchange.pdf",
                 "research/SharpExchange.lean",
                 "research/Sharp-Review.zh-CN.md",
                 "research/Local-Exchange.tex",
                 "research/output/pdf/Local-Exchange.pdf",
                 "research/audit_lean.py",
                 "research/LocalExchange.lean",
                 "research/Local-Review.zh-CN.md",
                 "research/Linear-Exchange.tex",
                 "research/output/pdf/Linear-Exchange.pdf",
                 "research/LinearExchange.lean",
                 "research/Linear-Review.zh-CN.md",
                 "research/Nonradial-Exchange.tex",
                 "research/output/pdf/Nonradial-Exchange.pdf",
                 "research/NonradialExchange.lean",
                 "research/Nonradial-Review.zh-CN.md",
                 "research/Occupation-Blocks.pdf",
                 "research/Occupation-Blocks.tex",
                 "research/Occupation-Tails.pdf",
                 "research/Occupation-Tails.tex",
                 "research/check_tails.py",
                 "research/OccupationTails.lean",
                 "research/README.md",
                 "experiments/requirements.txt",
                 "experiments/README.md",
                 "experiments/check_paper.py",
                 "experiments/w4.json",
                 "experiments/transfer.json",
                 "experiments/hydrogen_bound.py",
                 "lean/LargeZExchange/BlockVariance.lean",
                 ):
        if ROOT / name not in seen:
            raise SystemExit(f"Missing manifest entry: {name}")
    print(f"Verified {len(seen)} files.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="rerun the numerical or symbolic checks")
    parser.add_argument("--lean", action="store_true", help="check formal proofs using the pinned toolchain")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Please enable Python assertions.")
    check_files()
    python = [sys.executable, "-B"]
    if args.full:
        subprocess.run([*python, "checks/reproduce.py", "--check"], cwd=ROOT, check=True)
        subprocess.run([*python, "experiments/check_paper.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "experiments/hydrogen_bound.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_blocks.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_tails.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_nonradial.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_linear.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_local.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_sharp.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_correlation.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_shell.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_windows.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_threshold.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_density_discrepancy.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_radial_interface.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_interface_obstruction.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_interface_stability.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_interface_transfer.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_momentum.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_tf_certificate.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_tf_angle.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_inside_pressure.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_inside_response.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_critical_transfer.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_geometry_response.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_jump_pressure.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_scalar_interface.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_finite.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_displaced.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_cusp_count.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_implicit.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_matching.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_edge.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_cyclic.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_transition.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_contact.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_free.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_slater.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_measured.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_orbitals.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_spectral.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_mode.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_cusp.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_fock.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_crossover.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_conditional.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_correction.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_displacements.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_nuclear.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_hole.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_lower.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_endpoint.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_deep.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_connected.py"], cwd=ROOT, check=True)
        subprocess.run([*python, "research/check_pairtrace.py"], cwd=ROOT, check=True)
    if args.lean:
        subprocess.run([*python, "check.py"], cwd=ROOT / "lean", check=True)
        subprocess.run([*python, "research/audit_lean.py"], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
