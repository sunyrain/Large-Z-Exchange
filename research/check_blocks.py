"""Finite-dimensional checks on the two-fermion space over six orbitals.

All operations use exact rational matrices. No self-consistent solver runs.
These examples test the sign and normalization of the local estimate.
"""
from itertools import combinations
from sympy import Matrix, Rational as Q, diag, eye, zeros

pairs = list(combinations(range(6), 2))


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def lift(B):
    """Matrix of dΓ(B) in the wedge basis. Work directly with exterior signs."""
    result = zeros(len(pairs))
    for col, (i, j) in enumerate(pairs):
        for k in range(6):
            for a, b, value in ((k, j, B[k, i]), (i, k, B[k, j])):
                if a == b:
                    continue
                row = pairs.index((min(a, b), max(a, b)))
                result[row, col] += value if a < b else -value
    return result


def states():
    # Off-diagonal coherences on disjoint pairs leave the one-body matrix
    # diagonal. The high, middle and low occupations are 25, 16 and 1 over 42.
    vect = zeros(len(pairs), 1)
    for i, c in enumerate((5, 4, 1)):
        vect[pairs.index((2*i, 2*i+1))] = c
    pure = vect*vect.T/42
    dephased = diag(*pure.diagonal())
    vect[pairs.index((2, 3))] *= -1
    return pure, dephased, (2*pure + vect*vect.T/42)/3


def compressions():
    # Compress genuine eight-dimensional projections to the active six-space.
    yield zeros(6)
    yield eye(6)
    for i in range(1, 8):
        v = Matrix([j+i for j in range(8)])
        w = Matrix([(-1)**j*(2*j+1) - i for j in range(8)])
        U = (eye(8) - 2*v*v.T/v.dot(v)) * (eye(8) - 2*w*w.T/w.dot(w))
        F = U[:, :i]*U[:, :i].T
        require(F == F.T == F*F, "projection")
        yield F[:6, :6]


def test(B, state, high, middle):
    def exp(Y):
        return (state*Y).trace()
    occ = [Q(a, 42) for a in (25, 25, 16, 16, 1, 1)]
    eta = diag(*occ)
    block = [0]*high + [1]*middle + [2]*(6-high-middle)
    T = Matrix(6, 6, lambda i, j: B[i, j] if block[i] > block[j] else 0)
    N, C = lift(B), lift(T)
    n = exp(N)
    require(n == (B*eta).trace(), "one-body expectation")
    omega = sum((occ[j]-occ[i])*T[i, j]**2 for i in range(6) for j in range(6))
    require(exp(C.T*C - C*C.T) == omega == exp(N*C - C*N), "two commutators")
    m = sum(B[i, i] for i in range(6) if block[i] != 2)
    b = sum(B[i, i]*(1-occ[i] if block[i] == 0 else occ[i])
            for i in range(6) if block[i] != 1)
    x2, var = exp(C*C.T), exp(N*N)-n*n
    require(0 <= omega <= m and n <= m+b and 0 <= x2 <= 2*m*b, "reverse block")
    require(var >= 0 and max(0, omega-var)**2 <= 4*omega*x2, "variance")
    free = (B*B*eta).trace() - (B*eta*B*eta).trace()
    ordered = exp(N*N-lift(B*B))
    deficit = free-var
    require(ordered >= 0 and deficit == n*n-ordered-(B*eta*B*eta).trace(), "ordered pairs")
    mid = sum(B[i, j]**2 for i in range(6) for j in range(6) if block[i] == block[j] == 1)
    require(free-omega <= mid+2*b, "charge of mixed and same-block pairs")
    require(deficit <= min(n, n*n), "elementary cap")
    require(max(0, deficit-mid-2*b)**2 <= 8*m*m*b, "local bound")
    require(max(0, deficit-mid)**2 <= 18*(m+b)**2*min(1, b), "integrable remainder")
    return bool(omega > 0 and x2 > 0)


def main():
    count = nontrivial = 0
    for B in compressions():
        for state in states():
            for high, middle in ((2, 2), (2, 0), (0, 4), (0, 6), (2, 4)):
                nontrivial += int(test(B, state, high, middle))
                count += 1
    require(count == 135 and nontrivial > 0, "case count")
    print(f"PASS  {count} exact fermionic examples, {nontrivial} with omega and x both positive")
    print("Checked one-body traces, commutators, ordered pairs and local estimates.")
    print("These examples do not establish asymptotic occupation-tail control.")


if __name__ == "__main__":
    main()
