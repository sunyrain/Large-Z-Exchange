"""Fixed test panel in Angstrom. No geometry optimization or effective core potential."""
from collections import Counter
from math import cos, radians, sin, sqrt

CLOSED = ("He", "Be", "Ne", "Mg", "Ar", "Ca", "Zn", "Kr")
SPIN = dict(H=1, Li=1, C=2, N=3, O=2, F=1, Si=2, Cl=1, B=1, P=3, S=2)  # 2S for isolated atoms
CENTRE = (0., 0., 0.)


def diatomic(a, b, r):
    return [(a, (0., 0., -r/2)), (b, (0., 0., r/2))]


def tetrahedron(a, r):
    return [(a, CENTRE)] + [
        ("H", tuple(r*t/sqrt(3) for t in xyz))
        for xyz in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    ]


def pyramidal(r, theta, center="N"):
    height = r*sqrt((1 + 2*cos(radians(theta)))/3)
    rad = sqrt(r*r - height*height)
    return [(center, CENTRE)] + [
        ("H", (rad*cos(radians(a)), rad*sin(radians(a)), height)) for a in (0, 120, 240)
    ]


def bent(r, theta, center="O", outer="H"):
    a = radians(theta/2)
    return [(center, CENTRE)] + [(outer, (s*r*sin(a), 0., r*cos(a))) for s in (1, -1)]


MOLECULES = {
    "H2": diatomic("H", "H", .7414),
    "LiH": diatomic("Li", "H", 1.595),
    "CH4": tetrahedron("C", 1.087),
    "NH3": pyramidal(1.012, 106.7),
    "H2O": bent(.9572, 104.52),
    "HF": diatomic("H", "F", .9168),
    "N2": diatomic("N", "N", 1.0977),
    "CO": diatomic("C", "O", 1.1283),
    "F2": diatomic("F", "F", 1.4119),
    "CO2": [("C", CENTRE), ("O", (0., 0., -1.160)), ("O", (0., 0., 1.160))],
    "SiH4": tetrahedron("Si", 1.48),
    "HCl": diatomic("H", "Cl", 1.2746),
}
def ethane():
    geom = []
    for side in (-1, 1):
        geom.append(("C", (0., 0., side*.7675)))
        for a in (0, 120, 240):
            r = 1.09*sqrt(8)/3
            phi = radians(a + (60 if side < 0 else 0))
            geom.append(("H", (r*cos(phi), r*sin(phi), side*(.7675+1.09/3))))
    return geom


def peroxide():
    phi, bend = radians(111.5), radians(94.8)
    a, h = .966*sin(bend), .7375 - .966*cos(bend)
    return [("O", (0., 0., -.7375)), ("O", (0., 0., .7375)),
            ("H", (a, 0., -h)), ("H", (a*cos(phi), a*sin(phi), h))]


TRANSFER = {
    "C2H2": [("C", (0., 0., t*.6015)) for t in (-1, 1)]
            + [("H", (0., 0., t*1.6645)) for t in (-1, 1)],
    "C2H4": [("C", (0., 0., t*.6695)) for t in (-1, 1)]
            + [("H", (s*.923, 0., t*1.233)) for s in (-1, 1) for t in (-1, 1)],
    "C2H6": ethane(),
    "HCN": [("H", (0., 0., -1.065)), ("C", CENTRE), ("N", (0., 0., 1.153))],
    "H2O2": peroxide(),
    "N2O": [("N", (0., 0., -1.128)), ("N", CENTRE), ("O", (0., 0., 1.184))],
    "CH3F": pyramidal(1.087, 110.1, "C") + [("F", (0., 0., -1.383))],
    "Cl2": diatomic("Cl", "Cl", 1.987),
    "BF3": [("B", CENTRE)] + [("F", (1.313*cos(radians(a)), 1.313*sin(radians(a)), 0.))
                             for a in (0, 120, 240)],
    "PH3": pyramidal(1.421, 93.5, "P"),
    "H2S": bent(1.336, 92.1, "S"),
    "SO2": bent(1.432, 119.5, "S", "O"),
}
ALL_MOLECULES = {**MOLECULES, **TRANSFER}
ATOMS = {name: [(name, CENTRE)] for name in (*CLOSED, *SPIN)}
SYSTEMS = {**ATOMS, **ALL_MOLECULES}
ELEMENTS = {name: Counter(sym for sym, _ in atoms) for name, atoms in ALL_MOLECULES.items()}
BASIS = "def2-tzvp"


def molecule(name, basis=BASIS):
    from pyscf import gto
    mol = gto.M(atom=SYSTEMS[name], unit="Angstrom", spin=SPIN.get(name, 0), charge=0,
                basis=basis, cart=False, verbose=0, max_memory=3500)
    assert mol.nelectron == sum(mol.atom_charges()) and not mol.has_ecp()
    return mol


def atomization(values, name):
    """Positive sign for the sum of isolated-atom energies minus the molecular energy."""
    return sum(k*values[sym] for sym, k in ELEMENTS[name].items()) - values[name]
