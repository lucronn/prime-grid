"""Check adjacent even/odd paired squares at the terminal of the parity transform."""

from fractions import Fraction
from itertools import combinations
from random import Random

from gfn_half_fold_check import K, LIMIT, R, encode, half_fold, signed
from structure import progression_primes


def before_last(q):
    pad = max(q-K, 2*(K-q))
    radius = q
    for depth in range(17):
        if depth % 2:
            radius = q+pad+(radius*(q//2)+R-1)//R
        else:
            radius += (q*LIMIT+radius*(q//2))//R
        assert radius < LIMIT
    return radius


def rounded(x, t):
    return (x*t+LIMIT)//R


def bound(q, radius, t):
    """Both endpoints of each occupied quotient bin."""
    xs = [-radius, radius]
    for k in range(rounded(-radius, t), rounded(radius, t)):
        last = ((k+1)*R-LIMIT-1)//t
        assert -radius <= last < radius
        xs.extend([last, last+1])
    return max(abs(x-q*rounded(x, t)) for x in xs)


def ranges(q, n, t):
    radius = before_last(q)
    pad = max(q-K, 2*(K-q))
    if n == 8:
        radius = q+pad+(radius*(q//2)+R-1)//R
        assert t == 4 and radius < 3*K//2
    x = bound(q, radius, t)
    z = (q*LIMIT+x*(q//2))//R
    assert 2*max(x, z) < LIMIT
    # Only the complete dots must be signed. Prefixes can wrap modulo 2^64.
    dots = [((i+1)*x*x+(n-1-i)*x*z)//(1+(i % 2)) for i in range(n)]
    raw = [(v+LIMIT*q)//R for v in dots]
    if n == 8:
        for i, r in enumerate(raw):
            y = r if i % 2 else bound(q, r, 4)
            assert r < 3*K//2 and r+y < LIMIT
    else:
        # Fold every finished word to [-pad, q+pad]. This recovers the
        # original contract for a bias-corrected join at depth sixteen.
        assert q+2*pad < LIMIT
    return radius, x, z, max(dots), max(raw)


def paired(values, wrapped):
    """All nonexceptional strict rows active. Use unsigned prefix arithmetic."""
    m = len(values)//2
    mask = (1 << 64)-1
    even = [0]*m
    odd = [0]*m
    after_e = after_o = 0
    sums = [e+o for e, o in zip(values[::2], values[1::2])]
    upper = {i: wrapped[2*i]+wrapped[2*i+1] for i in range(m//2+1, m)}
    for row in range(m):
        ee = after_o
        mixed = 0 if row == m-1 else after_o
        remaining = []
        for i in range(m):
            j = (row-i) % m
            if i >= j:
                continue
            e, o = values[2*i:2*i+2]
            a, b = (wrapped if i+j >= m else values)[2*j:2*j+2]
            ee = (ee+e*a) & mask
            if row == m-1:
                # This is the only O-O row with a different wrap than E-E.
                even[0] = (even[0]+o*wrapped[2*j+1]) & mask
                mixed = (mixed+e*b+o*a) & mask
            else:
                remaining.append((o, b))
                other = upper[j] if i+j >= m else sums[j]
                mixed = (mixed+sums[i]*other) & mask
        even[row] = (ee-after_e) & mask
        if row == m-1:
            odd[row] = mixed
        else:
            after_e = after_o = ee
            for o, b in remaining:
                after_o = (after_o+o*b) & mask
            odd[row] = (mixed-after_o) & mask
    even = [(2*x) & mask for x in even]
    for i in range(m):
        row = 2*i % m
        e, o = values[2*i:2*i+2]
        a, b = (wrapped if 2*i >= m else values)[2*i:2*i+2]
        even[row] += e*a
        even[row+1] += o*b
        odd[row] += e*b
    return [((x+(1 << 63)) & mask)-(1 << 63) for row in zip(even, odd) for x in row]


def check(q, n, radius, rng):
    order = (1 << 22)//n
    seed = next(x for x in range(2, 128) if pow(x, q//2, q) == q-1)
    root = pow(seed, (q-1)//order, q)
    assert pow(root, order//2, q) == q-1
    t = 4 if n == 8 else (R+q//2)//q
    cases = [[0]*n, [radius]*n, [-radius]*n, [(-1)**i*radius for i in range(n)]]
    for edge in (LIMIT//t, 3*LIMIT//t):
        if edge+1 <= radius:
            cases.append([(-1)**i*(edge+i%3-1) for i in range(n)])
    cases.extend([rng.randint(-radius, radius) for _ in range(n)] for _ in range(6))
    for exponent in (1, order-1, 2*rng.randrange(order//2)+1):
        twist = pow(root, exponent, q)
        w, quotient = encode(twist, q)
        for raw in cases:
            if n == 8:
                values = [half_fold(x, q) for x in raw]
            else:
                values = [x-q*rounded(x, t) for x in raw]
            wrapped = [None]*(n//2)+[x*w-q*rounded(x, quotient) for x in values[n//2:]]
            dots = paired(values, wrapped)
            for k, dot in enumerate(dots):
                direct = oracle = 0
                for i in range(n):
                    j = (k-i) % n
                    oracle += raw[i]*raw[j]*(twist if i+j >= n else 1)
                    if i <= j:
                        scale = 1 if i == j or k % 2 else 2
                        y = wrapped[j] if i+j >= n else values[j]
                        direct += scale*values[i]*y
                assert dot == direct
                correction = signed(dot*(2-q))
                word = (dot >> 32)-((correction*q) >> 32)
                assert abs(word) < LIMIT
                if n == 16:
                    word -= q*(word >> 30)
                assert (R*(1+k % 2)*word-oracle) % q == 0
    return len(cases)*3*n


def prices(m):
    """Incremental narrow expense and wide savings vs the direct parity square."""
    pairs = list(combinations(range(m), 2))
    for mask in range(1 << (m-1)):
        active = {i for i in range(m-1) if mask >> i & 1}
        strict = [(i, j) for i, j in pairs if (i+j) % m in active]
        sums = len({x for pair in strict for x in pair})
        sums += len({j for i, j in strict if i+j >= m})
        # Every active row touches two even outputs. For the rest choose
        # independently between doubling a dot and reusing doubled inputs.
        required = active | {i+1 for i in active}
        best = 4*m
        for bits in range(1 << m):
            doubled = {i for i in range(m) if bits >> i & 1}
            if not required <= doubled:
                continue
            inputs = sum(len({i for i, j in pairs if (i+j+b) % m not in doubled})
                         for b in (0, 1))
            best = min(best, inputs+2*len(doubled))
        narrow = sums+4*len(active)+best-(2*m-2)
        yield narrow, len(strict)


def main():
    for m in (4, 8):
        table = list(prices(m))
        assert table[0] == (0, 0)
        crossover = min(Fraction(n, w) for n, w in table[1:])
        assert crossover == Fraction(*table[-1])
        assert crossover > Fraction(130, 78)
        print(2*m, "nonempty masks, full narrow/wide delta, first tie",
              len(table)-1, table[-1], crossover)
    rng = Random(202612214084)
    fields = [q for q in progression_primes(1 << 19, 1103626241) if q >= 810024961]
    assert len(fields) == 64
    for n in (8, 16):
        words = 0
        peaks = []
        for q in fields:
            t = 4 if n == 8 else (R+q//2)//q
            row = ranges(q, n, t)
            assert row[-2] < 1 << 63 and row[-1] < LIMIT
            peaks.append(row)
            words += check(q, n, row[0], rng)
        print(n, "words and maximum bounds", words, *map(max, zip(*peaks)))
    bad = [q for q in fields if ranges(q, 16, 4)[-1] >= LIMIT]
    assert len(bad) == 29
    print("Quotient-four range certificates missed", len(bad))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable terminal checks")
    main()
