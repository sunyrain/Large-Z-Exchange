"""Extract three transfer sets from the pinned GMTKN55 checkout. See W4.md."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
from w4_data import COMMIT, HERE

FILE = HERE/"transfer.json"
SETS = {"G2RC": (25, 47), "BH76": (76, 79), "SIE4x4": (16, 23)}
ELEMENTS = "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()


def parse(line):
    items = line.split()
    if items[0] != "$tmer" or items[-2] != "$w" or items.count("x") != 1:
        raise ValueError(line)
    i = items.index("x")
    names = []
    for key in items[1:i]:
        if not key.endswith("/$f"):
            raise ValueError(key)
        key = key[:-3]
        if "{" in key:
            m = re.fullmatch(r"(\w+)\{(,[+,\w.]+)\}", key)
            if not m:
                raise ValueError(key)
            names.extend(m[1]+s for s in m[2].split(","))
        else:
            names.append(key)
    assert all(re.fullmatch(r"[\w.+-]+", s) and ".." not in s for s in names)
    coeff = list(map(int, items[i+1:-2]))
    assert len(names) == len(set(names)) == len(coeff)
    return dict(terms=dict(zip(names, coeff)), kcal_mol=float(items[-1]))


def structure(folder):
    geom = []
    spin, charge = [int((folder/p).read_text()) if (folder/p).is_file() else 0
                    for p in (".UHF", ".CHRG")]
    for line in (folder/"coord").read_text(encoding="utf-8").splitlines():
        if line.startswith("$eht"):
            assert f"unpaired={spin}" in line and f"charge={charge}" in line
        elif line.strip() not in ("$coord", "$end", ""):
            x, y, z, symbol = line.split()
            geom.append([symbol.capitalize(), [float(x), float(y), float(z)]])
    n = sum(ELEMENTS.index(a[0]) for a in geom)-charge
    assert geom and 0 <= spin <= n and (n-spin) % 2 == 0, (folder, spin, n)
    return dict(twice_spin=spin, charge=charge, atoms_bohr=geom)


def check_balance(terms, systems):
    atoms = Counter()
    q = 0
    for name, coefficient in terms.items():
        for atom, _ in systems[name]["atoms_bohr"]:
            atoms[atom] += coefficient
        q += coefficient*systems[name]["charge"]
    # An isolated proton contributes zero energy to H2+ dissociation.
    if list(terms)[0] == "h" and list(terms)[1].startswith("h2+_"):
        atoms["H"] += 1
        q += 1
    assert not any(atoms.values()) and not q, (terms, atoms, q)


def collect(path):
    rev = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    if rev != COMMIT:
        raise ValueError(f"Expected {COMMIT}, found {rev}")
    subprocess.run(["git", "-C", str(path), "diff", "--quiet", "HEAD", "--", *SETS], check=True)
    tables = {}
    for subset, (nr, ns) in SETS.items():
        folder = path/subset
        reactions = {f"{subset}-{k:02d}": parse(s) for k, s in enumerate(
            (s for s in (folder/".res").read_text(encoding="utf-8").splitlines()
             if s.startswith("$tmer")), 1)}
        names = sorted(set().union(*(r["terms"] for r in reactions.values())))
        systems = {key: structure(folder/key) for key in names}
        assert (len(reactions), len(systems)) == (nr, ns)
        for row in reactions.values():
            check_balance(row["terms"], systems)
        tables[subset] = dict(systems=systems, reactions=reactions)
    return dict(source=f"https://github.com/grimme-lab/GMTKN55/tree/{COMMIT}",
                credit="Goerigk et al. (2017), GMTKN55 and original data authors. See W4.md.",
                license="https://creativecommons.org/licenses/by/4.0/",
                changes="Numeric reformatting and reaction identifiers. Missing charge and spin default to zero.",
                data=tables)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("repository", type=Path)
    result = collect(cli.parse_args().repository)
    FILE.write_text(json.dumps(result, indent=1)+"\n", encoding="utf-8", newline="\n")
    print("Extracted 117 transfer energies and 149 geometries.", sha256(FILE.read_bytes()).hexdigest())
