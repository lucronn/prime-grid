"""Small exact controls for simultaneous global binomial moment constraints."""

from math import comb, prod

from flint import nmod_poly
from gmpy2 import bincoef

from gfn_hasse_folds import EXAMPLES, candidate, coefficient, tiny_prime

CASES = {
    68: EXAMPLES[68],
    76: EXAMPLES[76],
    100: EXAMPLES[100],
    132: ((5, 25), (17, 17), (41, 41)),
    516: ((449, 449), (593, 593)),
}


def sums(row, n):
    values = [int(x)**2 for x in row.coeffs()]
    even, odd = sum(values[::2]), sum(values[1::2])
    return (even+odd) % n, (even-odd) % n


def panel():
    passed = [0, 0, 0]
    primes = 0
    for m in range(4, 1025, 4):
        n = candidate(m)
        d = (n-1)//2
        a, b = int(bincoef(n-1, d) % n), coefficient(n)
        if m <= 128:
            x = nmod_poly([0, 1], n)
            assert sums((1+x)**d, n) == (a, b)
        if tiny_prime(n):
            primes += 1
            assert (a, b) == (1, 2)
        else:
            passed[0] += a == 1
            passed[1] += b == 2
            passed[2] += (a, b) == (1, 2)
    print("Prime passes, composite count, composite passes ordinary/alternating/both",
          primes, 256-primes, *passed)


def solve_three(linear, square, rhs, p):
    """Solve a nondegenerate diagonal ternary equation with a nonzero gradient."""
    assert len(linear) == len(square) == 3 and all(v % p for v in square)
    tables = [[(a*i*i+b*i) % p for i in range(p)]
              for a, b in zip(square, linear, strict=True)]
    # Keep only roots where the last derivative is nonzero.
    last = {value: i for i, value in enumerate(tables[2]) if (2*square[2]*i+linear[2]) % p}
    for x, first in enumerate(tables[0]):
        for y, second in enumerate(tables[1]):
            z = last.get((rhs-first-second) % p)
            if z is not None:
                return [x, y, z]
    raise ValueError("No smooth ternary solution with the requested last pivot")


def atom(k, j, power):
    """Reciprocal outer block at distance j from k, with its full inner row."""
    x = nmod_poly([0, 1], power)
    a = (1+x)**((power-1)//2)
    value = a.left_shift((k-j)*power)
    if j:
        value += a.left_shift((k+j)*power)
    return value


def direction_data(base, changes, power):
    """Actual sums over Z/P, including all cross terms with the genuine row."""
    const = sums(base, power)
    lin, quad = [], []
    for change in changes:
        both = sums(base+change, power)
        delta = sums(change, power)
        lin.append(tuple((both[i]-delta[i]-const[i]) % power for i in (0, 1)))
        quad.append(delta)
    assert sums(sum(changes, base), power) == tuple(
        (const[i]+sum(v[i] for v in lin+quad)) % power for i in (0, 1))
    return const, lin, quad


def component(n, p, power, period, targets):
    """Use disjoint off-center pairs, then lift the coupled equations directly."""
    h = (n-1)//4
    x = nmod_poly([0, 1], power)
    k = (n//power-1)//4
    center, ordinary, alternating = targets
    row = (x+1)**(2*h)
    pivot = atom(k, 0, power)
    if period:
        pivot -= atom(k, period, power)*pow(2, -1, power)
    scale = (center-int(row[h]))*pow(int(pivot[h]), -1, power)
    base = row+pivot*(scale % power)
    changes = []
    for first in (2, 1):
        if period:
            # Each pair agrees modulo the probe period and has fixed parity.
            gap = max(period, 2)
            starts = (first, first+2*gap, first+4*gap)
            if gap == 4:
                starts = (first, first+2, first+8)
            assert max(starts)+gap < k
            changes.extend(atom(k, j, power)-atom(k, j+gap, power) for j in starts)
        else:
            changes.extend(atom(k, j, power) for j in (first, first+2, first+4))
    const, lin, quad = direction_data(base, changes, power)
    rhs = (ordinary-const[0], alternating-const[1])
    a = (power-1)//2
    # Reduced mod p only. Higher precision uses the coupled Jacobian below.
    plus = comb(2*a, a)
    minus = (-1)**(k+a//2)*comb(a, a//2)
    ratio = minus*pow(plus, -1, p) % p
    solution = []
    for sign, start in ((1, 0), (-1, 3)):
        for j in range(start, start+3):
            for terms in (lin, quad):
                assert (terms[j][1]-sign*ratio*terms[j][0]) % p == 0
        need = (rhs[0]+sign*rhs[1]*pow(ratio, -1, p))*pow(2, -1, p)
        solution += solve_three([v[0] for v in lin[start:start+3]],
                                [v[0] for v in quad[start:start+3]], need, p)

    def build():
        result = base
        for weight, change in zip(solution, changes, strict=True):
            result = result+change*weight
        return result

    def gradient(j):
        return tuple((lin[j][i]+2*solution[j]*quad[j][i]) % p for i in (0, 1))

    u, v = gradient(2), gradient(5)
    inverse = pow(u[0]*v[1]-u[1]*v[0], -1, p)
    step = p
    while step < power:
        actual = sums(build(), power)
        dx, rem = divmod(ordinary-actual[0], step)
        dy, rem2 = divmod(alternating-actual[1], step)
        assert not rem and not rem2
        solution[2] += step*((dx*v[1]-dy*v[0])*inverse % p)
        solution[5] += step*((u[0]*dy-u[1]*dx)*inverse % p)
        step *= p
    value = build()
    assert int(value[h]) == center % power
    assert sums(value, power) == (ordinary % power, alternating % power)
    return value


def assemble(n, parts, builder):
    assert prod(power for _, power in parts) == n
    total = nmod_poly([], n)
    for p, power in parts:
        assert tiny_prime(p) and p % 4 == 1
        cofactor = n//power
        row = builder(p, power)
        total += nmod_poly([int(v) for v in row.coeffs()], n)*(cofactor*pow(cofactor, -1, power))
    return total


def check_bands(row, n, width, targets):
    """Evaluate the two full polynomial products, independently of the solver."""
    d = (n-1)//2
    h = d//2
    a = row*row
    reflected = nmod_poly([int(v)*(-1)**j for j, v in enumerate(row.coeffs())], n)
    b = row*reflected
    assert tuple(int(v) for v in (row[h], a[d], b[d])) == tuple(t % n for t in targets)
    assert a == a.reverse(2*d) and b == b.reverse(2*d)
    for j in range(d+1, d+width+1):
        assert not a[j]+a[j-1]
        assert not j*b[j]-(j-1)*b[j-2]
    if targets == (2, 1, 2):
        wanted = nmod_poly([int(row[j//2])*(-1)**(j//2) if j % 2 == 0 else 0
                            for j in range(2*d+1)], n)
        assert all(a[j] == (-1)**j % n and b[j] == wanted[j]
                   for j in range(d-width, d+width+1))


def check_jets(row, n, prime, period, *, large=False):
    d = (n-1)//2
    x = nmod_poly([0, 1], n)
    delta = row-(1+x)**d
    assert delta and delta == delta.reverse(d) and delta.degree() <= d-prime
    jet = delta
    factor = x**0
    for j in range(2 if large else prime):
        if j:
            jet = jet.derivative()*pow(j, -1, n)
            factor *= 1+x
        assert factor*jet == delta*(comb(d, j) % n)
        if period:
            assert not jet % (x**period-1)
    return 2 if large else prime


def paired():
    count = bands = jets = 0
    for m, period in ((68, 0), (76, 1), (100, 2), (132, 4)):
        parts = CASES[m]
        n = candidate(m)
        small = min(p for p, _ in parts)
        k = (n//max(power for _, power in parts)-1)//4
        assert k >= 4*period+7
        for triple in ((2, 1, 2), (0, 0, 0), (n-1, 11, 29), (5, 25, 125)):
            row = assemble(n, parts, lambda p, power: component(n, p, power, period, triple))
            jets += check_jets(row, n, small, period)
            check_bands(row, n, (small-1)//2, triple)
            count += 1
            bands += 2*small
    print("Simultaneous CRT rows, derivative orders, full product coefficients", count, jets, bands)


def twist_component(p, q, period, center):
    """Change only outer coefficients in the central index class modulo period."""
    k = (q-1)//4
    assert 6*period < k
    x = nmod_poly([0, 1], p)
    original = (1+x)**(2*k)
    a = (1+x)**((p-1)//2)
    c = (center*pow(int(a[(p-1)//4]), -1, p)-int(original[k])) % p
    outer = [int(v) for v in original.coeffs()]
    total = sum(v*v for v in outer)

    def change(j, value):
        for pos in {k-j, k+j}:
            outer[pos] = (outer[pos]+value) % p

    change(0, c)
    change(period, -c*pow(2, -1, p))
    directions = [(period*i, period*(i+1)) for i in (1, 3, 5)]
    linear = [4*(outer[k+i]-outer[k+j]) for i, j in directions]
    values = solve_three(linear, [4]*3, total-sum(v*v for v in outer), p)
    for (i, j), amount in zip(directions, values, strict=True):
        change(i, amount)
        change(j, -amount)
    assert sum(v*v for v in outer) % p == total % p
    assert sum(outer) % p == pow(2, 2*k, p)
    stride = [0]*(2*k*p+1)
    stride[::p] = outer
    return a*nmod_poly(stride, p)


def twists():
    parts = CASES[516]
    n = candidate(516)
    x = nmod_poly([0, 1], n)
    d = (n-1)//2
    row = (1+x)**d
    period = 16
    # Construct one element of exact order 16 in each of the two fields.
    root = 0
    for p, q in parts:
        z = next(t for t in range(2, p) if pow(t, period//2, p) == p-1)
        root += z*(n//q)*pow(n//q, -1, q)
    root %= n
    assert pow(root, period//2, n) == n-1
    for center in (0, 2, n-1):
        changed = assemble(n, parts, lambda p, power: twist_component(p, n//p, period, center))
        assert int(changed[d//2]) == center != int(row[d//2])
        check_jets(changed, n, 449, period, large=True)
        a, b = row.coeffs(), changed.coeffs()
        diff = [(int(y)**2-int(x)**2) % n for x, y in zip(a, b, strict=True)]
        assert all(sum(diff[j::period]) % n == 0 for j in range(period))
        # Direct evaluation in the original coefficient basis, without folding.
        poly = nmod_poly(diff, n)
        assert all(not poly(pow(root, j, n)) for j in range(period))
    print("Three centers, 48 folded energy sums and 48 direct twists verified", n, root)


def failure():
    # At N=65 the component 13 has k=1. The first derivative equation and
    # reciprocity permit just one unknown outer coefficient once endpoints are fixed.
    x = nmod_poly([0, 1], 13)
    rows = [(1+x)**6*(1+i*x**13+x**26) for i in range(13)]
    hits = [row for row in rows if int(row[16]) == 2]
    assert len(hits) == 1 and sums(hits[0], 13) != (1, 2)
    print("N=65, targets incompatible mod 13, forced totals", sums(hits[0], 13))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable algebra checks")
    panel()
    paired()
    twists()
    failure()
    for depth in (1 << 42, 442_688_211_600 << 44):
        k = depth//4
        print("First t outside sufficient ambiguity bound, pair and squarefree full rotations",
              (k-7)//4+1, ((k-1)//(1 << 22)-3)//2+1)
