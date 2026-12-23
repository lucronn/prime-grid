"""Same-unit-root disagreements in the leading Witt aggregates."""

from collections import Counter
from math import isqrt

from quadratic_line_radius_strip_singular_grid_blocktheta import POLYNOMIALS


PRIMITIVE = {**POLYNOMIALS, 13: 0x201B, 15: 0x8003, 17: 0x20009}


def field(n):
    """Index nonzero elements by powers of X and certify the full cycle."""
    q = 1 << n
    powers, index = [], [-1]*q
    a = 1
    for exponent in range(q-1):
        assert a and index[a] == -1
        powers.append(a)
        index[a] = exponent
        a <<= 1
        if a >= q:
            a ^= PRIMITIVE[n]
    assert a == 1
    mask = 0
    for j in range(n):
        value = 0
        for i in range(n):
            value ^= powers[(j << i) % (q-1)]
        assert value in (0, 1)
        mask |= value << j
    traces = [(t & mask).bit_count() % 2 for t in powers]
    return powers, index, traces


def curve_traces(n, powers, traces):
    """Walsh transform of (-1)^Tr(1/y), with zero entry omitted."""
    q = 1 << n
    walsh = [0]*q
    for i, y in enumerate(powers):
        walsh[y] = 1-2*traces[-i]
    for bit in range(n):
        half = 1 << bit
        for start in range(0, q, 2*half):
            for i in range(start, start+half):
                a, b = walsh[i], walsh[i+half]
                walsh[i], walsh[i+half] = a+b, a-b
    # The bits of the query are Tr(X^i),...,Tr(X^(i+n-1)).
    dual = sum(traces[j] << j for j in range(n))
    result = []
    for i in range(q-1):
        x = -walsh[dual]
        assert x % 4 == 1 and x*x < 4*q
        result.append(x)
        dual = (dual >> 1) | (traces[(i+n) % (q-1)] << (n-1))
    return result


def terms(top):
    indices = {}
    for i in range(3, 1 << (top-2), 2):
        s = i.bit_length()-1+3*(i.bit_count()-1)
        if s <= top:
            indices[i] = 1 << (s-4)
    return indices


def difference(indices, ell, top):
    """Expand both binomials by Lucas and fold the output onto odd powers."""
    result = Counter()
    for i, bit in indices.items():
        for degree, offset in ((i, ell*i), (ell*i, i)):
            subset = degree
            while True:
                power = offset+subset
                result[power//(power & -power)] ^= bit
                if not subset:
                    break
                subset = (subset-1) & degree
    for s in range(4, top+1):
        largest = max(e for e, bits in result.items() if bits & (1 << (s-4)))
        assert largest == (ell+1)*(1 << (s-3))+1
    return {i: bit for i, bit in result.items() if bit}


def evaluate(indices, traces):
    size = len(traces)
    values = bytearray(size)
    for i, bit in indices.items():
        for j in range(size):
            if traces[i*j % size]:
                values[j] ^= bit
    return values


def check(n):
    top = n//2
    q = 1 << n
    powers, index, traces = field(n)
    curves = curve_traces(n, powers, traces)
    indices = terms(top)
    values = evaluate(indices, traces)
    assert all(values[2*i % (q-1)] == v for i, v in enumerate(values))
    periods = [(q-1)//((1 << j)-1) for j in range(1, n) if n % j == 0]
    full = [all(i % p for p in periods) for i in range(q-1)]
    witnessed = Counter()
    for ell in (3, 5):
        folded = evaluate(difference(indices, ell, top), traces)
        multiplicity = bytearray(q-1)
        stats = Counter()
        for i in range(1, q-1):
            other = index[powers[i] ^ 1]
            a = (i*ell+other) % (q-1)
            b = (i+other*ell) % (q-1)
            multiplicity[a] += 1
            assert a != b and curves[a] == curves[b] and traces[a] == traces[b]
            delta = values[a] ^ values[b]
            assert delta == folded[i]
            if delta and full[a] and full[b]:
                first = 3+(delta & -delta).bit_length()
                stats[first, curves[a] % 3] += 1
                witnessed[first] += 1
        if ell == 3:
            assert all(count == 2*int(x % 3 == 0) for count, x in zip(multiplicity, curves))
        for s in range(4, top+1):
            count = sum(bool(v & (1 << (s-4))) for v in folded)
            d = (ell+1)*(1 << (s-3))+1
            assert 0 < count and (2*count-q)**2 <= (d-1)**2*q
        print("n, degree, top, differences, first at top on full orbits (0,+,-)",
              n, ell, top, count, [stats[top, r] for r in (0, 1, 2)])
    assert all(witnessed[s] for s in range(4, top+1))


def target():
    # Work in units L=2^(s-2); L>=2^30 and sqrt(q)/L=2^27 sqrt(2).
    n, s = 332_192_845, 166_096_397
    assert n-2*(s-2) == 55 and s-2 >= 30
    L = 1 << 30
    lower = (1 << 27)*isqrt(2*L*L)
    d = 3*L+1
    error = [((1 << 26)-1)*2*L, 3+2*((1 << 23)-1)*(3*d+1),
             35+2*((1 << 21)-1)*(12*d+4)]
    assert all(6*c < 5*lower for c in error)
    assert 30+(12*n).bit_length() < n-n//3
    print("Upper error fractions (3,5 nonzero,5 one sign)", [c/lower for c in error])


if __name__ == "__main__":
    for n in (9, 11, 13, 15, 17):
        check(n)
    target()
