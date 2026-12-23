"""Bound the explicit Lucas modulus for any batch from the screened strip."""
from itertools import combinations
from math import gcd, lcm, prod

from flint import ctx, fmpz

from grid_record_strip import A, J, LIMIT, P, S, V, bounds, load_mask, sparse


def norm_modulus(a, p, s, v, w, m, n):
    """Absolute norm after eliminating the two large powers of 2."""
    j = p + (s-1)//2
    shift = m*(j-1) - n*(p-1)
    square = 2*a*a
    d = v-w
    # Represent x+y*b for b^2 = square. Raise 2b-d to n.
    x, y = fmpz(1), fmpz(0)
    for _ in range(n):
        x, y = 2*square*y-d*x, 2*x-d*y
    x <<= max(0, -shift)
    y <<= max(0, -shift)
    term = fmpz(-v-w)**m * fmpz(square)**(n//2) << max(0, shift)
    if n % 2:
        y -= term
    else:
        x -= term
    modulus = abs(x*x-square*y*y)
    assert modulus > 0
    return modulus


def shared(a, p, s, v, w, modulus):
    """Exact gcd for distinct survivors at a cutoff above their separation."""
    j = p + (s-1)//2
    common = int(modulus.gcd(2+(v+w)*pow(fmpz(2), j, modulus)))
    return gcd(common, sparse(a, p, s, v, common))


def controls():
    pairs = hits = count = 0
    for p, s, a in ((15, 29, 9), (19, 37, 51), (23, 43, 119), (27, 49, 279)):
        radius, j = bounds(a, p, s)
        trial = lcm(*range(1, 2*radius+1))
        base = (a*((1 << p)-1))**2 << s
        numbers = {}
        for v in range(-radius, radius+1):
            value = base - (1+(v << j))**2
            if gcd(value, trial) == 1:
                numbers[v] = value
        count += len(numbers)
        overlap = 1
        for v, w in combinations(numbers, 2):
            expected = gcd(numbers[v], numbers[w])
            modulus = norm_modulus(a, p, s, v, w, 1, 2)
            assert shared(a, p, s, v, w, modulus) == expected
            if expected > 1:
                assert gcd(overlap, expected) == 1
                modulus = norm_modulus(a, p, s, v, w, 2, 3)
                assert shared(a, p, s, v, w, modulus) == expected
                overlap *= expected
                hits += 1
            pairs += 1
        assert prod(numbers.values()) == overlap*lcm(*numbers.values())
    print("small survivors, pairs, nontrivial pair gcds", count, pairs, hits)


def production():
    assert bounds(A, P, S) == (V, J) and LIMIT > 2*V
    m, n = 444, 667
    shift = m*(J-1)-n*(P-1)
    assert shift == 1736
    # V < b < V+1 bounds both real conjugates of the norm argument.
    envelope = (4*V+2)**n + ((2*V)**m * (V+1)**n << shift)
    pair_bits = (envelope**2).bit_length()
    assert pair_bits == 60_258
    assert 4*V+2 > 2**27 and 1116*27 >= pair_bits//2
    assert n*(pair_bits//2-1) + shift*1115 < J-1 and gcd(m, n) == 1

    flags = load_mask()
    count = int(flags.sum())
    assert count == 4_982_329
    # Deterministic sample at both boundaries and around the center.
    left = [i-V for i in range(256) if flags[i]][:4]
    right = [V-i for i in range(256) if flags[2*V-i]][:4]
    center = [i for i in range(-256, 257) if flags[V+i]]
    labels = left + sorted(center, key=abs)[:8] + right
    assert len(set(labels)) == 16
    largest = hits = 0
    for v, w in combinations(labels, 2):
        modulus = norm_modulus(A, P, S, v, w, m, n)
        largest = max(largest, modulus.bit_length())
        assert modulus < envelope**2
        hits += shared(A, P, S, v, w, modulus) > 1
    print("screened labels", labels)
    print("nontrivial gcds in 120 production pairs, maximum norm bits", hits, largest)

    # N(v) > (2*a^2-V^2-1)*2^(2j) at every position.
    bits = 2*J + (2*A*A - V*V - 1).bit_length() - 1

    def width(k):
        return max(k*bits//2, k*bits - pair_bits*k*(k-1)//2)

    steps = S + 2*P - 2
    annual_bits = 320_000_000_000 * 8 * 365 * 24 * 3600
    cap = 2*annual_bits//(steps*bits)
    eligible = [k for k in range(cap+1) if width(k)*steps <= annual_bits]
    print("per candidate exponent, pair bound, full lcm bits", bits, pair_bits, width(count))
    print("full pool write years, one-year cap", width(count)*steps/annual_bits, max(eligible))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    controls()
    production()
