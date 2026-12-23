"""Direct controls for exact reuse of binomial windows by ordinary powers."""

from itertools import combinations
from math import comb, gcd, prod

from flint import fmpz

from proth_eta_band34 import COUNT, EXPONENT, LIVE, LOWER, UPPER, current_mask, records, selected


def apply_operators(values, roots, start=0):
    """Coefficients of the operator product, truncating one term per factor."""
    out = list(values)
    for root in roots:
        out = [(j-root)*v+(j+1)*w
               for j, v, w in zip(range(start, start+len(out)-1), out, out[1:])]
    return out


def differential_checks():
    cases = 0
    for n in (15, 25, 49, 77, 121, 143, 169):
        for start in range(17):
            for roots in ((0, 3), (2, 5, 9), (0, 7, 11, 19)):
                k = range(start, start+len(roots)+1)
                target = [comb(n-1, j) for j in k]
                value, = apply_operators(target, roots, start)
                assert value == target[0]*prod(n-1-r for r in roots)
                assert value%n == (-1)**len(roots)*target[0]*prod(r+1 for r in roots)%n
                mixture = [sum((i+2)*comb(r, j) for i, r in enumerate(roots)) for j in k]
                assert apply_operators(mixture, roots, start) == [0]
                cases += 1
    # With a free U^-1, each prime power index recovers its predicted valuation.
    powers = 0
    for p in (3, 5, 7, 11):
        for e in range(1, 4):
            n = 2*p**e
            for f in range(1, e+1):
                j = p**f
                assert gcd(comb(n, j), p**e) == p**(e-f)
                assert comb(n, j) == comb(n-1, j)+comb(n-1, j-1)
                powers += 1
    return cases, powers


def determinant(matrix, p):
    """Independent elimination of the small ordinary-coefficient matrix over F_p."""
    value = 1
    for i, row in enumerate(matrix):
        if not row[i]:
            j = next((j for j in range(i+1, len(matrix)) if matrix[j][i]), None)
            if j is None:
                return 0
            matrix[i], matrix[j] = matrix[j], matrix[i]
            value = -value
            row = matrix[i]
        value = value*row[i]%p
        inverse = pow(row[i], -1, p)
        for other in matrix[i+1:]:
            multiple = other[i]*inverse%p
            for j in range(i, len(row)):
                other[j] = (other[j]-multiple*row[j])%p
    return value


def affine_checks():
    cases = retained = 0
    for power in (5, 7, 9):
        candidates = [1+(2+3*t)*(1 << power) for t in range(12)]
        labels = [n for n in candidates if all(n%q for q in range(2, 13))]
        for n in labels:
            anchors = [a for a in labels if a != n][:3]
            d = len(anchors)
            assert d and gcd(n, prod(anchors)*prod(y-x for x, y in combinations(anchors, 2))) == 1
            for end in (d, 13, 19, 31, 47):
                # After multiplying by U, the only missing-label case is U^n = 1.
                match = all(comb(n-1, k)%n == (-1)**k%n for k in range(end+1))
                assert match == all(n%q for q in range(2, end+1))
                retained += match
                cases += 1
    # Explicit weights for all subsets of actual anchors on one small progression.
    labels = [1+32*(2+3*t) for t in range(4)]
    modulus = prod(labels)
    assert all(gcd(x, y) == 1 for x, y in combinations(labels, 2))
    weights = []
    for n in labels:
        numerator = modulus//n
        denominator = prod(m-n for m in labels if m != n)
        weights.append(numerator*pow(denominator, -1, modulus)%modulus)
    fits = 0
    for mask in range(1 << len(labels)):
        active = [i for i in range(len(labels)) if mask >> i & 1]
        free = 1-sum(weights[i] for i in active)
        for end in (4, 7, 11, 17):
            packed = [free*(-1)**j+sum(weights[i]*comb(labels[i]-1, j) for i in active)
                      for j in range(end+1)]
            for i, n in enumerate(labels):
                match = all((v-comb(n-1, j))%n == 0 for j, v in enumerate(packed))
                assert match == (i in active or all(n%q for q in range(2, end+1)))
                fits += 1
    return cases, retained, fits


def archive_checks():
    mask = current_mask()
    cases = 0
    witnesses = set()
    for t, p in records():
        if not selected(mask, t):
            continue
        assert LOWER < p < UPPER and fmpz(p).is_prime()
        residue = (1+(2+3*t)*pow(2, EXPONENT, p*p))%(p*p)
        assert residue and residue%p == 0
        # Test eight different affine powers plus the free inverse term.
        anchors = [(t+i)%COUNT for i in range(1, 9)]
        stride = 3*pow(2, EXPONENT, p)%p
        top = [(1+(2+3*s)*pow(2, EXPONENT, p))%p for s in anchors]
        assert top == [(s-t)*stride%p for s in anchors]
        matrix = [[comb(a, k)%p for a in top] for k in range(1, len(top)+1)]
        fact = prod(prod(range(1, k+1)) for k in range(1, len(top)+1))
        expected = prod(top)*prod(y-x for x, y in combinations(top, 2))
        assert determinant(matrix, p)*fact%p == expected%p != 0
        # Lucas at index p, and the p-adic unit from the original top divided by p.
        lucas = ((residue-1)//p+1)%p
        assert lucas == residue//p != 0
        assert lucas*prod(top)%p != 0
        witnesses.add(t)
        cases += 1
        if cases == 256:
            break
    assert cases == 256
    return cases, len(witnesses)


def newton_checks():
    # Clear the last binomial denominator and compare derivatives at every degree.
    checks = 0
    for width in range(2, 9):
        c, h = 17, 24
        labels = [c+h*r for r in range(width)]
        scale = h**(width-1)*prod(range(1, width))
        weights = [0]*width
        for j in range(width):
            coefficient = (-1)**j*prod(labels[:j])*(scale//(h**j*prod(range(1, j+1))))
            for r in range(j+1):
                weights[r] += coefficient*comb(j, r)*(-1)**(j-r)
        for k in range(labels[-1]):
            left = sum(w*n*comb(n-1, k) for w, n in zip(weights, labels))
            right = prod(labels)*sum((-1)**r*comb(width-1, r)*comb(n-1, k)
                                     for r, n in enumerate(labels))
            assert left == right
            checks += 1
    return checks


if __name__ == "__main__":
    assert (LIVE-1)*(EXPONENT+28) < LIVE*EXPONENT
    print("Current labels, mandatory log mass above, dense bytes at least",
          LIVE, LIVE*EXPONENT, (LIVE*EXPONENT+7)//8)
    print("Window identities, prime-power valuations", differential_checks())
    print("Newton derivative coefficient checks", newton_checks())
    print("Missing powers, rough cases, explicit CRT fits checked", affine_checks())
    print("Archived factors and distinct labels", archive_checks())
