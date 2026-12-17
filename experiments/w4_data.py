"""Read only the numeric W4-11 benchmark data at a pinned GMTKN55 checkout.

The source reaction file contains shell commands. It is parsed as text, never run.
The accompanying W4.md gives the dataset license, attribution and modifications.
"""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
COMMIT = "8d485b37a1ca8837e395042671ca5ba4e0714691"
REFERENCE = HERE/"w4.json"


def collect(path):
    rev = subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()
    if rev != COMMIT:
        raise ValueError(f"Expected GMTKN55 commit {COMMIT}, found {rev}")
    subprocess.run(["git", "-C", str(path), "diff", "--quiet", "HEAD", "--", "W4-11"], check=True)
    root = path/"W4-11"
    reaction, systems = {}, {}
    for line in (root/".res").read_text(encoding="utf-8").splitlines():
        if not line.startswith("$tmer "):
            continue
        match = re.fullmatch(r"\$tmer \{([a-z0-9,-]+)\}/\$f\s+x\s+-1\s+([\d ]+)\$w\s+([\d.]+)\s*", line)
        if not match:
            raise ValueError(line)
        name, *symbols = match.group(1).split(",")
        terms = dict(zip(symbols, map(int, match.group(2).split()), strict=True))
        assert name not in reaction
        reaction[name] = dict(products=terms, kcal_mol=float(match.group(3)))
    for name in sorted(set(reaction).union(*(r["products"] for r in reaction.values()))):
        folder = root/name
        # The diborane folder has no sidecars. It is a neutral closed shell.
        spin, charge = ((0, 0) if name == "b2h6" else
                        tuple(int((folder/what).read_text()) for what in [".UHF", ".CHRG"]))
        geom = []
        for line in (folder/"coord").read_text().splitlines():
            if line.startswith("$eht"):
                assert f"unpaired={spin}" in line and f"charge={charge}" in line
            if line.startswith("$") or not line.strip():
                continue
            a, b, c, sym = line.split()
            geom.append([sym.capitalize(), [float(a), float(b), float(c)]])
        assert charge == 0
        systems[name] = dict(twice_spin=spin, atoms_bohr=geom)
    assert len(reaction) == 140 and len(systems) == 152
    for name, ref in reaction.items():
        assert Counter(atom[0].lower() for atom in systems[name]["atoms_bohr"]) == ref["products"]
        for atom in ref["products"]:
            assert len(systems[atom]["atoms_bohr"]) == 1
    return dict(source=f"https://github.com/grimme-lab/GMTKN55/tree/{COMMIT}/W4-11",
                credit="Goerigk et al. (2017), GMTKN55, and Karton et al. (2011), W4-11. See W4.md.",
                license="https://creativecommons.org/licenses/by/4.0/",
                changes="Numeric extraction and reformatting. Neutral singlet assumed for diborane.",
                systems=systems, reactions=reaction)


def load():
    data = json.loads(REFERENCE.read_text(encoding="utf-8"))
    return data["systems"], data["reactions"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("repository", type=Path)
    args = cli.parse_args()
    data = collect(args.repository)
    REFERENCE.write_text(json.dumps(data, indent=1)+"\n", encoding="utf-8", newline="\n")
    print("Extracted 152 geometries and 140 atomization energies.", sha256(REFERENCE.read_bytes()).hexdigest())
