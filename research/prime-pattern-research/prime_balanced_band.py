"""Bounds and small exact controls for prime divisors near the binary square root."""

from collections import Counter
from fractions import Fraction as Q
from math import factorial, gcd, isqrt, lcm


def target():
    s = 166_096_404
    parts = 2**20
    z_bits = s//4-2048
    assert s % 4 == 0 and s+1 < 2**28
    assert 160*parts < 2**28
    error_bits = 28+2*z_bits+3328+s//2+70-(s-2)
    assert error_bits == -668
    assert Q(19**129, factorial(129)) < Q(1, 10**50)
    assert Q(".068")+Q(1, 10**50) < Q(".0681")
    # Integral area bound with ln(2) > .69 and endpoint cost < 2^-1000.
    area_ratio = Q(160, z_bits)*(1+1/(parts*Q(".69")))+Q(1, 2**1000)
    raw = area_ratio+Q(1, 2**668)
    surviving = Q(".0681")*area_ratio+Q(1, 2**668)
    assert raw < Q(".00005") and surviving < Q(".00000027")
    fraction = surviving*10**8/(4_972_340*Q(".999319"))
    years = 4_972_340*fraction*Q("26.11")/Q("365.25")
    print("Selberg exponent, rounding exponent", z_bits, error_bits)
    print("Raw, jointly TF26, selected, T4-years", *(float(x) for x in
          (raw, surviving, fraction, years)))


def prime(n):
    return n >= 2 and all(n % j for j in range(2, isqrt(n)+1))


def boxes(m):
    for p in (m//4, m//2, m, 2*m):
        width = p//4
        for start in range(p, 2*p, width):
            stop = start+width
            lower = m*m//(2*stop)
            upper = (m*m+start-1)//start
            yield range(start, stop), range(lower, upper)


def inverse_count(ps, fs, r, d, m):
    modulus = 2*m
    constant = (m+1)*pow(r*d, -1, modulus) % modulus
    low = (fs.start+d-1)//d
    high = (fs.stop+d-1)//d
    total = 0
    for x in range((ps.start+r-1)//r, (ps.stop+r-1)//r):
        if x % 2:
            y = constant*pow(x, -1, modulus) % modulus
            total += (high-1-y)//modulus-(low-1-y)//modulus
    return total


def controls(s):
    m = 2**s
    trials = (3, 5, 7)
    selberg = 1+sum(Q(1, p-1) for p in trials)
    weights = {1: Q(1)}
    weights.update({p: -Q(p, p-1)/selberg for p in trials})
    square = Counter()
    for a, left in weights.items():
        for b, right in weights.items():
            square[lcm(a, b)] += left*right
    assert sum(w/r for r, w in square.items()) == 1/selberg
    mu = {1: 1, 3: -1, 5: -1, 7: -1, 15: 1, 21: 1, 35: 1, 105: -1}
    hits = set()
    counts = Counter()
    for ps, fs in boxes(m):
        pairs = [(p, f) for p in ps for f in fs if p*f % m == 1]
        valid = [(p, f) for p, f in pairs if p*f % (2*m) == m+1]
        counts["wrong parity"] += len(pairs)-len(valid)
        counts["valid pairs"] += len(valid)
        counts["long boxes"] += max(len(ps), len(fs)) > 2*m
        expanded = [Q(0), Q(0)]
        for r, weight in square.items():
            for d, mobius in mu.items():
                count = inverse_count(ps, fs, r, d, m)
                assert count == sum(p % r == 0 and f % d == 0 for p, f in valid)
                error = count-Q(len(ps)*len(fs), 4*m*r*d)
                assert abs(error) < 80*(s+1)**2*(isqrt(2*m)+1)+10
                counts["scaled boxes"] += 1
                counts["shared conditions"] += gcd(r, d) > 1 and count > 0
                expanded[0] += weight*mobius*count
                if d != 105:
                    expanded[1] += weight*mobius*count
        pointwise = [Q(0), Q(0)]
        for p, f in valid:
            score = sum(w for d, w in weights.items() if p % d == 0)**2
            clean = gcd(f, 105) == 1
            upper = clean+int(f % 105 == 0)
            assert score >= prime(p) and upper >= clean
            pointwise[0] += score*clean
            pointwise[1] += score*upper
            if prime(p) and m*m//2 < p*f < m*m:
                hits.add((p*f, p))
        assert pointwise == expanded
    actual = {(n, p) for k in range(m//2+1, m, 2) for n in (m*k+1,)
              for p in range(m//4, 4*m) if n % p == 0 and prime(p)}
    assert hits == actual
    counts["hits"] = len(hits)
    counts["clean hits"] = sum(gcd(n, 105) == 1 for n, p in hits)
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all inverse and weight checks")
    target()
    combined = Counter()
    for exponent in range(6, 11):
        result = controls(exponent)
        print(exponent, dict(result))
        combined.update(result)
    print("All", dict(combined))
    assert combined["wrong parity"] and combined["shared conditions"]
