"""Recreate the two exchange comparisons in finish.md from saved energies.

Uses only the standard library and the geometry list. No DFT calculation runs.
The largest permissible difference in an individual reaction energy is
2e-8 kcal/mol, allowing for the order of floating point summation.
"""
import csv
from itertools import product
import json
from math import fsum, isfinite
from pathlib import Path
from statistics import median

from systems import ALL_MOLECULES, CLOSED, ELEMENTS, MOLECULES, SYSTEMS, TRANSFER

HERE = Path(__file__).resolve().parent
PAPER = (HERE.parent / "source/en/finish.md").read_text(encoding="utf-8")
KCAL = 627.509474
W4 = json.loads((HERE / "w4.json").read_text(encoding="utf-8"))
OTHER = json.loads((HERE / "transfer.json").read_text(encoding="utf-8"))["data"]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def close(value, expected, where, tol=2e-8):
    check(abs(value - float(expected)) <= tol, f"{where} gives {value} vs {expected}")


def rows(stem, *keys):
    data = {}
    with (HERE / (stem + ".csv")).open(encoding="utf-8", newline="") as raw:
        for row in csv.DictReader(raw):
            check(None not in row and None not in row.values(), f"Ragged row in {stem}")
            key = tuple(row[k] for k in keys)
            if len(key) == 1:
                key = key[0]
            check(key not in data, f"Repeated {key} in {stem}")
            data[key] = row
    check(data, f"No rows in {stem}")
    return data


def mae(errors):
    return fsum(abs(t) for t in errors) / len(errors)


def reaction_scores(tag, dataset, n, basis, grid, n_models):
    w4 = dataset == "W4"
    spec = W4 if w4 else OTHER[dataset]
    reactions, systems = spec["reactions"], spec["systems"]
    total = rows(tag + "_scf", "system", "model")
    predicted = rows(tag + ("_atomization" if w4 else "_energies"), "system")
    stats = rows(tag + "_summary", "model")
    check(len(reactions) == n and predicted.keys() == reactions.keys(), tag + " cases")
    check(len(stats) == n_models and total.keys() == set(product(systems, stats)),
          tag + " grid of systems and methods")
    for key, row in total.items():
        check((row["converged"], row["basis"], row["grid"], row["density_fit"])
              == ("1", basis, str(grid), "1"), f"{tag} settings at {key}")
        check(int(row["twice_spin"]) == systems[key[0]]["twice_spin"] and
              abs(float(row["charge_error"])) < 1e-8 and isfinite(float(row["total_Ha"])),
              f"{tag} spin, trace or energy at {key}")
    all_errors = {}
    for model, summary in stats.items():
        energy = {s: float(total[s, model]["total_Ha"]) for s in systems}
        errors = {}
        for name, reaction in reactions.items():
            terms = {**reaction["products"], name: -1} if w4 else reaction["terms"]
            result = fsum(c * energy[s] for s, c in terms.items()) * KCAL
            ref = reaction["kcal_mol"]
            close(ref, predicted[name]["reference_kcal_mol"], name, 1e-12)
            close(result, predicted[name][model], (tag, name, model))
            errors[name] = result - ref
        e = list(errors.values())
        check(int(summary["cases"]) == n, f"{tag} case count")
        for metric, actual in (("mae", mae(e)), ("mean", fsum(e) / n),
                               ("median_abs", median(map(abs, e))),
                               ("rms", (fsum(v * v for v in e) / n) ** .5)):
            close(actual, summary[metric], (tag, model, metric))
        close(abs(errors[summary["worst"]]), max(map(abs, e)), (tag, model, "worst"))
        close(errors[summary["worst"]], summary["worst_error"], (tag, model, "sign"))
        all_errors[model] = errors
    print(f"{tag}  {len(total)} SCF rows, {n * len(stats)} predictions")
    return all_errors


def exchange():
    raw = rows("exchange_qzvp_grid5", "system")
    atom = rows("atomization_qzvp_grid5", "system")
    saved = rows("errors_qzvp_grid5", "group", "model")
    check(raw.keys() == SYSTEMS.keys() and atom.keys() == ALL_MOLECULES.keys(), "HF panel")
    check(all((x["basis"], x["grid"]) == ("def2-qzvp", "5") for x in raw.values()), "HF setup")
    models = list(next(iter(atom.values())))[3:]
    energies = {k: {m: float(v[m]) for m in models} for k, v in raw.items()}
    derived = {}
    for name, counter in ELEMENTS.items():
        derived[name] = {}
        for m in models:
            value = fsum(c * energies[k][m] for k, c in counter.items()) - energies[name][m]
            close(value, atom[name][m], ("atomization", name, m), 2e-11)
            derived[name][m] = value
    printed = []
    for group, names, data in (("atoms", CLOSED, energies), ("molecules", MOLECULES, energies),
                               ("atomization", MOLECULES, derived),
                               ("transfer_molecules", TRANSFER, energies),
                               ("transfer_atomization", TRANSFER, derived)):
        scores = {}
        for m in models:
            if m == "Fock":
                continue
            err = [(data[k][m] - data[k]["Fock"]) * 1000 for k in names]
            scores[m] = mae(err)
            check(int(saved[group, m]["n"]) == len(names), f"HF panel size for {group}")
            close(scores[m], saved[group, m]["mae_mHa"], (group, m))
        values = [f"{scores[m]:.1f}" for m in ("PBE", "LZ17-H", "LZ17-tau")]
        if not group.startswith("transfer"):
            a, b, c = values
            printed.append(f"${a}$, ${b}$ and ${c}$")
    section = PAPER.split("**Exchange alone.**")[1].split("**Self-consistent tests.**")[0]
    for fragment in printed:
        check(fragment in section, f"Exchange comparison differs in the paper for {fragment}")
        section = section.split(fragment, 1)[1]
    print(f"HF  {len(raw)} systems, {len(derived)} atomizations, 9 quoted errors")


def main():
    exchange()
    tz = reaction_scores("w4", "W4", 140, "def2-tzvp", 3, 9)
    controls = reaction_scores("w4_controls", "W4", 140, "def2-tzvp", 3, 3)
    check(not set(controls).intersection(tz), "Duplicate W4 models")
    qz = reaction_scores("w4_qz", "W4", 140, "def2-qzvp", 4, 5)
    columns = [tz | controls, qz]
    for key, n in (("G2RC", 25), ("BH76", 76), ("SIE4x4", 16)):
        columns.append(reaction_scores(key.lower(), key, n, "def2-tzvpd", 3, 8))
    section = PAPER.split("**Self-consistent tests.**")[1].split("## Principal references")[0]
    names = (("PBE", r"\text{PBE}"), ("LZ17", r"\text{LZ17}"),
             ("LZ17-H", r"\text{LZ17-H}"), ("PBE-H", r"\text{PBE-H}"),
             ("LZ17-tau", r"\text{LZ17-}\tau"), ("RPBE", r"\text{RPBE}"),
             ("r2SCAN", r"\text{r}^2\text{SCAN}"))
    for model, label in names:
        values = []
        for j, panel in enumerate(columns):
            if j == 1 and model in {"RPBE", "r2SCAN"}:
                check(model not in panel, f"Unreported result for {model}")
                values.append(r"\text{--}")
            else:
                values.append(f"{mae(panel[model].values()):.2f}")
        line = "&".join([label, *values])
        check(line in section, f"Missing or changed row {line}")
        print(line)
    excluded = []
    for m in ("PBE", "LZ17-H"):
        sub = [v for k, v in qz[m].items() if k != "c2"]
        check(len(sub) == 139, "Sensitivity set")
        excluded.append(f"${mae(sub):.2f}$")
    check("139 remaining" in section and " and ".join(excluded) in section, "C2 sensitivity")
    print("Matched all 33 self-consistent MAEs, 2 missing cells and both C2 exclusions.")
    print("This calculation starts from saved energies. It does not solve the SCF equations.")


if __name__ == "__main__":
    main()
