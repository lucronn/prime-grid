"""Use a finite diffusion support test to find and check Jacobi contradictions."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, prod
from random import Random
from time import process_time

from flint import ctx, fmpz, fmpz_mat


def jacobi(value, n):
    return int(fmpz(value).jacobi(fmpz(n)))


def equation(row, neg, m, bits):
    rhs = (neg << (m-1)) - sum(x*b for x, b in zip(row, bits, strict=True))
    assert rhs % 2 == 0
    return row + [rhs//2]


def panel(n, m, limit):
    """Generate all signed pair relations for shifted odd words up to limit."""
    assert limit**2 < n
    atoms = [j for j in range(2, limit + 1) if fmpz(j).is_prime()]
    signs = [jacobi(p, n) for p in atoms]
    if 0 in signs:
        return atoms, None
    bits = [int(sign < 0) for sign in signs]
    pairs = {x*y for x, y in combinations_with_replacement(range(1, limit+1, 2), 2)}
    relations = set()
    for u in pairs:
        shifted = u
        for shift in range(2*m-1):
            for v in (shifted, n-shifted):
                if v in pairs and (shift or u < v):
                    common = gcd(u, v)
                    relations.add((shift, u//common, v//common, int(v != shifted)))
            shifted = 2*shifted % n

    rows = []
    for shift, u, v, neg in sorted(relations):
        assert (u << shift) % n == (-1)**neg * v % n
        row = [shift]
        for p in atoms[1:]:
            exponent = 0
            while u % p == 0:
                u //= p
                exponent += 1
            while v % p == 0:
                v //= p
                exponent -= 1
            row.append(exponent)
        assert u == v == 1
        rows.append(equation(row, neg, m, bits))
    return atoms, rows


def lattice(rows, modulus):
    """Compute the subgroup of the walk, retaining the source for the last pivot."""
    size = len(rows[0])
    periods = [[modulus * (i == j) for j in range(size)] for i in range(size)]
    reduced = [[x % modulus for x in row] for row in rows]
    matrix = fmpz_mat(reduced + periods)
    form = matrix.hnf()
    step = int(form[size-1, size-1])
    assert step > 0 and modulus % step == 0
    if step == modulus:
        return None
    form, change = matrix.hnf(transform=True)
    multipliers = [int(change[size-1, i]) * (modulus//(2*step)) % modulus
                   for i in range(len(rows))]
    witness = [sum(a*b for a, b in zip(multipliers, column, strict=True))
               for column in zip(*rows, strict=True)]
    assert [x % modulus for x in witness] == [0]*(size-1) + [modulus//2]
    return [x//modulus for x in witness[:-1]]


def check_certificate(n, m, atoms, powers, modulus):
    value = prod(pow(p, a, n) for p, a in zip(atoms, powers, strict=True)) % n
    assert jacobi(value, n) == -1 and pow(value, modulus, n) in (1, n-1)
    assert pow(value, 1 << (m-1), n) == 1
    assert pow(value, (n-1)//2, n) == 1
    # Each nontrivial square root of one splits n.
    for _ in range(m-1):
        squared = pow(value, 2, n)
        if squared == 1:
            break
        value = squared
    factor = gcd(n, value-1)
    assert 1 < factor < n and n % factor == 0
    return factor


def detect(n, m, atoms, rows):
    if rows is None:
        return "trial", next(p for p in atoms if n % p == 0)
    if not rows:
        return "pass", None
    # Restrict to a small row basis before requesting an HNF transform.
    basis = [list(map(int, row)) for row in fmpz_mat(rows).hnf().tolist() if any(row)]
    if lattice(basis, 1 << (m-1)) is None:
        return "pass", None
    for depth in range(1, m):
        modulus = 1 << depth
        powers = lattice(basis, modulus)
        if powers is not None:
            factor = check_certificate(n, m, atoms, powers, modulus)
            return depth, factor
    raise AssertionError("lost a detected obstruction")


def parity_walk(rows):
    """Propagate literal integer path counts until the target or a closed support."""
    moves = [sum((x % 2) << i for i, x in enumerate(row)) for row in rows]
    target = 1 << (len(rows[0])-1)
    mass = Counter({0: 1})
    for length in range(1, len(rows[0])+2):
        next_mass = mass.copy()
        for source, count in mass.items():
            for move in moves:
                next_mass[source ^ move] += count
        assert next_mass.total() == (1 + len(rows))**length
        if next_mass[target]:
            return length, next_mass[target]
        if len(next_mass) == len(mass):
            return None, 0
        mass = next_mass
    raise AssertionError("binary support did not stabilize")


def small_tests():
    checks = 0
    for modulus in (2, 4, 8):
        # All pairs of equations in one unknown, including zero and nonunit rows.
        for a, b, c, d in product(range(modulus), repeat=4):
            feasible = any((a*y-b) % modulus == (c*y-d) % modulus == 0
                           for y in range(modulus))
            assert (lattice([[a, b], [c, d]], modulus) is None) == feasible
            checks += 1
    print("Exhaustive systems", checks)
    for m, limit in ((7, 24), (9, 30), (11, 32)):
        n = 1 + (29 << m)
        atoms, rows = panel(n, m, limit)
        depth, factor = detect(n, m, atoms, rows)
        length, count = parity_walk(rows)
        assert (depth == 1) == bool(count)
        print("Walk m, bound, rows, length, paths, depth, factor",
              m, limit, len(rows), length, count, depth, factor)


def controls():
    for m in range(7, 26, 2):
        n = 1 + (29 << m)
        record = []
        for limit in (24, 30, 48, 64, 96, 128, 192, 256):
            if limit**2 >= n:
                break
            atoms, rows = panel(n, m, limit)
            depth, factor = detect(n, m, atoms, rows)
            record.append((limit, len(rows or []), depth, factor))
            if depth != "pass":
                break
        prime = pow(3, (n-1)//2, n) == n-1
        assert prime == bool(fmpz(n).is_prime())
        assert not prime or depth == "pass"
        print(m, prime, record)


def family():
    elapsed = [0.0, 0.0]
    for first, last in ((11, 19), (21, 31)):
        group = [(m, s) for m in range(first, last+1, 2)
                 for s in range(1, 92, 6) if 29*s*s < 1 << m]
        counts = Counter()
        for m, s in group:
            n = 1 + ((29*s*s) << m)
            start = process_time()
            atoms, rows = panel(n, m, 128)
            depth, factor = detect(n, m, atoms, rows)
            elapsed[0] += process_time() - start
            start = process_time()
            prime = pow(3, (n-1)//2, n) == n-1
            elapsed[1] += process_time() - start
            assert prime == bool(fmpz(n).is_prime())
            assert not prime or depth == "pass"
            if depth != "pass":
                assert factor > 1 and factor < n and n % factor == 0
            counts["prime" if prime else depth] += 1
        print("Exponents", first, last, counts)
    print("Family panel and Proth CPU seconds", elapsed)


def grid_control():
    """Enumerate all shifted comparisons of a small ternary coefficient set."""
    b = 65
    m = 3*b + 2
    n = 1 + (29 << m)
    assert 4*3*116**3 * (1 << (4 + b//2)) < 1 << b
    assert not fmpz(n).is_prime() and pow(3, (n-1)//2, n) != n-1
    values = {a + (c << b) + (d << (2*b))
              for a, c, d in product((-1, 0, 1), repeat=3)}
    atoms = sorted({x for x in values if x > 0} | {2, 3, 29, 116})
    assert all(gcd(x, n) == 1 for x in atoms)
    bits = [int(jacobi(p, n) < 0) for p in atoms]
    rows = set()
    seen = {}
    comparisons = 0
    for i, j in combinations_with_replacement(range(len(atoms)), 2):
        residue = atoms[i] * atoms[j] % n
        for shift in range(2*m-1):
            key = min(residue, n-residue)
            neg = int(key != residue)
            if key in seen:
                u, v, prior, sign = seen[key]
                row = [0]*len(atoms)
                row[atoms.index(2)] = shift - prior
                row[i] += 1
                row[j] += 1
                row[u] -= 1
                row[v] -= 1
                rows.add(tuple(equation(row, neg ^ sign, m, bits)))
            else:
                seen[key] = (i, j, shift, neg)
            residue = 2*residue % n
            comparisons += 1
    rows.add((1,) + (0,)*len(atoms))  # Require log(1) = 0.
    assert detect(n, m, atoms, sorted(rows))[0] == "pass"
    print("Grid m, atoms, entries, classes, rows", m, len(atoms), comparisons, len(seen), len(rows))


M = 332_192_807
B_BITS = 735
DEGREE = 451_963
WORD_BITS = 92


def decompose(shift):
    q, remainder = divmod(shift + 334, B_BITS)
    assert 0 <= q <= 2*DEGREE
    return q, remainder-334


def bounds():
    d = DEGREE
    assert M == B_BITS*d + 2 and d % 2 == 1 and d < 2**19
    largest = 3073 + 6*(2**26 - 1)
    assert largest < 29**6 and 4*29*largest**2 < 2**65
    for a in range(1, 12, 2):
        u = next(x for x in range(-a, a+1) if (-1-M*x) % a == 0)
        v = (-1-M*u)//a
        assert -M*u - a*v == 1 and abs(v) <= M+1
    assert decompose(0) == (0, 0)
    assert decompose(2*M-2) == (2*d, 2)
    for q in (0, d-1, d, 2*d-1, 2*d):
        clearing = min(3, q//d+2)
        assert (q+2*d-2)//d <= clearing
        assert clearing-q//d <= 2
    assert 400+2*65 <= 530 and 334+3*65 <= 530
    assert 4*d*(1 << (2*WORD_BITS + 530)) < (1 << B_BITS)
    height = 2*M + 4*(WORD_BITS+19+65)
    linear = (M+1+11)*d*height
    projected = height + linear*(B_BITS+1)
    assert height < 2**30 and linear < 2**78 and projected < 2**89
    assert projected * 8*d*d < 2**130
    assert M < 2**29
    failure = 4*((WORD_BITS+1)*d+29)+1+131-M
    assert failure == -164_062_323
    print("Grid bits, degree, word bits, failure exponent", B_BITS, d, WORD_BITS, failure)


def folded_checks():
    """Check the full-exponent reduction at two independently known divisors."""
    rng = Random(451_963_735)
    d = DEGREE
    indices = [0, 1, d//2, d-2, d-1]
    shifts = [0, 400, 401, M-337, M-336, M, M+398, M+399, 2*M-2]
    shifts.extend(rng.randrange(2*M-1) for _ in range(32))
    checks = 0
    for index, p in ((46_982_847, 950_771_851), (50_631_519, 947_989_561)):
        k4 = 4*29*(3073 + 6*index)**2
        base = pow(2, B_BITS, p)
        assert (1 + k4*pow(base, d, p)) % p == 0
        for shift in shifts:
            q, t = decompose(shift)
            clearing = min(3, q//d+2)
            accumulator = Counter()
            expected = 0
            sides = ((q, max(t, 0), 1), (0, max(-t, 0), -1))
            for offset, weight, sign in sides:
                words = []
                for _ in range(2):
                    support = indices + rng.sample(range(2, d//2), 7)
                    words.append({i: rng.randrange(1-2**WORD_BITS, 2**WORD_BITS) for i in support})
                residues = [sum(a*pow(base, i, p) for i, a in word.items()) % p for word in words]
                expected += sign * prod(residues) * pow(2, shift if sign == 1 else 0, p)
                for i, x in words[0].items():
                    for j, y in words[1].items():
                        folds, pos = divmod(i+j+offset, d)
                        assert folds <= clearing
                        accumulator[pos] += sign*(x*y << weight)*(-1)**folds*k4**(clearing-folds)
            assert max(map(abs, accumulator.values())) < 1 << B_BITS
            reduced = sum(a*pow(base, i, p) for i, a in accumulator.items())
            assert (reduced - expected * k4**clearing * (1 << max(-t, 0))) % p == 0
            checks += 1
    print("Full-exponent reduction checks", checks)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    small_tests()
    controls()
    family()
    grid_control()
    bounds()
    folded_checks()
    print("CPU seconds", process_time()-start)
