"""Signed row carries, resonance counts and exact miniature conic charts."""

from collections import Counter
from math import comb, isqrt

from prime_norm_window_batch import valuation
from prime_norm_window_joint import direct, even_root, labels, psi, tag, value
from prime_norm_window_polyhedra import rotate


def rows(target, m):
    result = [None]*m
    for v in range(m):
        x = even_root(target-psi(v), m)//2
        inverse = pow(4*x+1, -1, m)
        slope = (1-9*v)*inverse % m
        carry = (target-value(2*x, v))//m*inverse % m
        assert result[slope] is None
        result[slope] = x, v, carry, inverse
    return result


def lifted(target, slope, modulus):
    """Solve (9+8σ²)(4x+1)²=72ν+17 on the branch 4x+1=1 mod 4."""
    denom = 9+8*slope*slope
    constant = slope*slope-1-9*target
    x, width = 0, 2
    while True:
        x -= (denom*(2*x*x+x)+constant)*pow(denom*(4*x+1), -1, width)
        x %= width
        if width == modulus:
            break
        width = min(width*width, modulus)
    a = 4*x+1
    v = (1-slope*a)*pow(9, -1, modulus) % modulus
    assert (value(2*x, v)-target) % modulus == 0
    return x, v


def differences(values):
    return [b-a for a, b in zip(values, values[1:])]


def packets(target, data, m, p, stats):
    """Compare noncanonical polynomial offsets with the actual canonical row."""
    step = 1 << p
    size = m//step
    for a in range(step):
        x0, v0, start, inv = data[a]
        x, v = lifted(target, a, m*m)
        assert (x % m, v % m) == (x0, v0)
        denom = 9+8*a*a
        d = (4*x+1)*pow(denom, -1, m) % m
        e = -8*a*d*pow(denom, -1, m) % m
        beta = -d % size
        alpha = 2*a*beta % size
        linear = 2*(v0-v)//size+(2*a*beta-alpha)//size
        quad = (step*step//m)*(d+2*beta)
        cubic = (step**3//m)*e
        rstep = 8*a*step*inv*pow(denom, -1, m) % m
        canonical, tilted = [], []
        for j in range(size):
            slope = a+step*j
            xj, vj, actual, reciprocal = data[slope]
            xwrap, xr = divmod(x0+step*alpha*j, m)
            vwrap, vr = divmod(v0+step*beta*j, m)
            assert (xr, vr) == (xj, vj)
            offset = (start+linear*j+quad*j*j+cubic*j**3) % m
            assert (offset+xwrap-2*slope*vwrap) % m == actual
            assert (inv+rstep*j) % m == reciprocal
            stats["unwrapped error"] += offset != actual
            stats["cubic needed"] += cubic*j**3 % m != 0
            stats["rank step"] += (rstep*j) % m != 0
            stats["points"] += 1
            canonical.append(actual)
            tilted.append(offset)
        if size >= 5:
            for batch in (canonical, tilted):
                delta = batch
                for _ in range(4):
                    delta = differences(delta)
                nonzero = any(x % m for x in delta)
                if batch is tilted:
                    assert not nonzero
                else:
                    stats["canonical fourth"] += nonzero
        stats["packets"] += 1


def correlations():
    stats = Counter()
    for s in range(4, 15, 2):
        m = 1 << s
        size = isqrt(m)
        target = -2*pow(9, -1, m) % m + m*(s+1)
        data = rows(target, m)
        bits = sum((row[2] & 1) << j for j, row in enumerate(data))
        assert bits ^ rotate(bits, m//2, m) == 2*((1 << m)-1)//3
        # All odd slopes are complemented. One more difference is constant.
        assert bits ^ rotate(bits, m//2, m) ^ rotate(bits, 1, m) ^ rotate(bits, m//2+1, m) == (1 << m)-1
        freqs = []
        for a in range(size):
            x, _ = lifted(target, a, 2*m)
            d = (4*x+1)*pow(9+8*a*a, -1, 2*m) % (2*m)
            raw = -a*d
            freq = (raw+size//2) % size
            freqs.append(freq)
            intercept = x//(2*size)
            for j in range(size):
                slope = a+j*size
                observed = (bits >> slope) & 1
                assert observed == int((intercept+j*freq) % size >= size//2)
                stats["omitted midpoint"] += observed != int((intercept+j*raw) % size >= size//2)
                lifted_x, lifted_v = lifted(target, slope, 2*m)
                assert (lifted_x % m, lifted_v % m) == data[slope][:2]
                assert observed == lifted_x//m
                assert lifted(target+m, slope, 2*m)[0]//m != observed
                stats["parities"] += 1
        assert len(set(freqs)) == size
        worst = 0
        for shift in range(1, m):
            mismatch = (rotate(bits, shift, m) ^ bits).bit_count()
            if shift % size == 0:
                assert mismatch == m//2
            worst = max(worst, abs(m-2*mismatch))
            stats["shifts"] += 1
        print("width, max normalized correlation", s, worst/m)
        for p in sorted({s//2, s//2+1, (2*s+2)//3}):
            packets(target, data, m, p, stats)
        if size <= 32:
            for h in range(1, size):
                for u in range(1, size, 2):
                    for v in range(1, size, 2):
                        count = sum((u*freqs[a]+v*freqs[(a+h) % size]) % size == 0
                                    for a in range(size))
                        expected = 1 << valuation(u+v) if valuation(u+v) <= valuation(h) else 0
                        assert count == expected
                        stats["resonances"] += 1
    assert stats["unwrapped error"] and stats["cubic needed"] and stats["canonical fourth"]
    print("slope checks", dict(stats))


def taylor():
    stats = Counter()
    for p in range(1, 7):
        step = 1 << p
        target = 7*step+5
        modulus = 1 << (16*p+25)
        for origin in range(step):
            values = [even_root(target-psi(origin+step*j), modulus)//2 for j in range(23)]
            delta = values
            coeffs = []
            for degree in range(17):
                coeffs.append(delta[0])
                if degree in (2, 4, 8, 16):
                    exact = degree*p+3*degree//2-2
                    assert all(valuation(x) == exact for x in delta)
                    for j in range(degree, len(values)):
                        estimate = sum(comb(j, n)*coeffs[n] for n in range(degree))
                        assert (estimate-values[j]) % (1 << exact) == 0
                        stats["predicted"] += 1
                    stats["power cases"] += 1
                delta = differences(delta)
            h = valuation(18*origin-2)
            for n in range(2, 17):
                if n % 2 == 0:
                    exact = n*p+3*n//2-2
                else:
                    exact = n*p+3*(n-1)//2+min(h, p)+(h == p)
                next_errors = [sum(comb(j, k)*coeffs[k] for k in range(n))-values[j]
                               for j in range(n, len(values))]
                assert min(valuation(x) for x in next_errors if x) == exact
                stats["all orders"] += 1
                stats["quadratic"] += n == 3
                stats["leading cancellation"] += n % 2 == 1 and h == p
    print("Taylor", dict(stats))


def centered(x, modulus):
    return (x+modulus//2) % modulus-modulus//2


def full_charts():
    stats = Counter()
    for a in (3, 4):
        q = 3 << a
        length = 1 << (3*a+3)
        ninth = pow(9, -1, length)
        third = pow(3, -1, length)
        base = -2*ninth % (1 << a)
        for b, n in ((4, 3), (2, 4)):
            targets = labels(base, q, b, n)
            assert max(targets.values()) < length
            roots, bad = {}, {}
            for j, target in targets.items():
                delta = 72*target+16
                bad[j] = 1+delta//2
                roots[j] = (bad[j]-delta**2//8) % (4*length)
                assert (roots[j]**2-delta-1) % (8*length) == 0
                assert roots[j] % 4 == 1
            seen = {j: set() for j in targets}
            found = set()
            for t in range(length):
                inverse = pow(1+2*t*t, -1, length)
                coords = []
                for j, target in targets.items():
                    root = roots[j]
                    v = centered((1+root*t*inverse)*ninth, length)
                    x = centered((-(root+3)//4+root*t*t*inverse)*third, length)
                    assert (value(2*x, v)-target) % length == 0
                    seen[j].add(v)
                    if 2*x*x+x <= target and psi(v) <= target:
                        assert value(2*x, v) == target
                        found.add((2*x, v, j))
                    shortcut = centered((-(bad[j]+3)//4+bad[j]*t*t*inverse)*third, length)
                    stats["missing square"] += shortcut != x
                    stats["addresses"] += 1
                    coords.append((x, v))
                for axis in zip(*coords):
                    assert all(x % length == 0 for x in differences(differences(differences(axis))))
                    stats["quadratic rank"] += len(axis) >= 4
            assert all(len(values) == length for values in seen.values())
            expected = direct(targets)
            assert found == expected and tag(found, b, 1) == tag(expected, b, 1)
            stats["sites"] += len(found)
            stats["tags"] += 1
    assert stats["missing square"] and stats["sites"]
    print("rational", dict(stats))


def prices():
    for s in (110730948, 110731008):
        q = s//2
        loss_bits = (256*(q+1)**3).bit_length()
        assert loss_bits <= 86
        assert 67+87-q < -2*27682658
        assert 1+134-q < -27682658
        print("s, correlation below 2^, balanced exponent", s, loss_bits-q, q)
    assert 16*117*2**48 < 2**60
    assert 2*30+16 <= 80


if __name__ == "__main__":
    prices()
    correlations()
    taylor()
    full_charts()
