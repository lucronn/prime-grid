"""Prime supply, signed-byte Fourier compatibility and short terminal twists."""

from collections import Counter
from math import gcd, isqrt, log2, prod


N = 1 << 21
BASE = 896_520_550_016
GUARD = 5443 * BASE**8
HALF = isqrt(N * (BASE**4 // 2 - 1)**4) + 1
CONTROL = [1 + k*2**19 for k in (2105, 2102, 2097, 2090, 2084, 2081,
                                2070, 2067, 2049, 2015, 2010)]


def prime(q):
    return q > 2 and all(q % a for a in range(3, isqrt(q)+1, 2))


def degree(q):
    """Irreducible degree in X^N+1, with native binomials on the + side."""
    bit = 1 if q % 4 == 1 else -1
    part = (q-bit) & -(q-bit)
    d = max(1 if bit == 1 else 2, 2*N // part)
    assert pow(q, d, 2*N) == 1 and (d == 1 or pow(q, d//2, 2*N) != 1)
    return d


def candidates(width, conjugates):
    # Include two levels above the first feasible conjugate bound.
    step = 2**(width-8)
    signs = (1, -1) if conjugates else (1,)
    return sorted((q for sign in signs for q in range(step+sign, 2**width, step)
                   if prime(q)), key=lambda q: (degree(q), -q))


def minimum(fields, threshold, width):
    """Keep the maximum product at every total direct terminal cost."""
    first = []
    for q in fields:
        first.append(q)
        if prod(first) >= threshold:
            break
    assert prod(first) >= threshold
    bound = sum(degree(q)+1 for q in first)
    states = {0: (1, ())}
    for q in fields:
        weight = degree(q)+1
        for old, (product, chosen) in list(states.items()):
            cost = old + weight
            if cost <= bound and states.get(cost, (0,))[0] < q*product:
                states[cost] = q*product, chosen + (q,)
    best = min(cost for cost, (p, _) in states.items() if p >= threshold)
    # One omitted field and the cheapest possible companions already cost more.
    count = ((threshold-1).bit_length()+width-1)//width
    omitted = 2*(2*N // 2**(width-8))
    assert len(fields) >= count and sum(degree(q) for q in fields[:count-1])+omitted+count > best
    return states[best][1]


def summary(fields, forced=None):
    degrees = forced or [degree(q) for q in fields]
    terms = sum(d+1 for d in degrees)*N//2
    layers = sum((N//d).bit_length()-1 for d in degrees)
    width = sum((q.bit_length()+7)//8 for q in fields)
    peak = max(d*(q//2)**2 for q, d in zip(fields, degrees))
    print(Counter(degrees), len(fields), round(log2(prod(fields)), 6), terms,
          layers, width*N//2**20, peak.bit_length()+1)


def root(q, size):
    seed = next(a for a in range(2, q) if pow(a, (q-1)//2, q) == q-1)
    w = pow(seed, (q-1)//size, q)
    assert pow(w, size//2, q) == q-1
    return w


def tile(q):
    """Relaxation allowing ±128 in all slots and arbitrary diagonal weights."""
    def folded(x):
        return min(x % q, -x % q)

    ratios = {}
    for a in range(1, 129):
        inverse = pow(a, -1, q)
        for b in range(1, 129):
            if gcd(a, b) == 1:
                ratios[folded(b*inverse)] = (a, b)
    z = root(q, 16)
    i = z**4 % q
    usable = {x for x in ratios if folded(i*x) in ratios}
    if not usable:
        return False, False, False

    # Check a genuine signed 4x4 witness against all input signs.
    for x in sorted(usable):
        a, c = ratios[x]
        b, d = ratios[folded(i*x)]
        if max(a, b, c, d) < 128 and max(a+b, c+d)*(q-1) < 2**31:
            break
    else:
        raise AssertionError(q)
    if (a*d-c*b*i) % q:
        d = -d
    assert (a*d-c*b*i) % q == 0
    for row in range(4):
        entries = []
        for col in range(4):
            scale = pow(c*pow(a, -1, q), row % 2, q)*(a if col % 2 == 0 else b)
            entries.append(folded(scale * pow(i, row*col, q)))
        assert max(entries) <= 127 and sum(entries)*(q//2) < 2**31
    eight = any(folded(x*z*z) in usable for x in usable)
    pairs = {folded(x*y) for x in usable for y in usable}
    linked = any(folded(z*x) in pairs for x in pairs)
    return True, eight, linked


def twists(q):
    d = degree(q)
    residues = {}
    for t in range(1, 128):
        code = pow(t, (q-1)//d, q)
        if pow(code, d//2, q) == q-1:
            residues.setdefault(code, t)
    # Primitive order 2N/d twiddles occupy exactly the primitive d-th codes.
    classes = {pow(root(q, d), j, q) for j in range(1, d, 2)}
    assert set(residues) <= classes
    return max(residues.values()) if len(residues) == d//2 else None


def main():
    print("Guards", log2(HALF), log2(GUARD))
    summary(CONTROL, [8]*11)
    for width in (24, 16):
        for conjugates in (False, True):
            fields = candidates(width, conjugates)
            peak = max(degree(q) for q in minimum(fields, GUARD, width))
            available = [q for q in fields if degree(q) <= peak]
            assert prod(q for q in fields if degree(q) < peak) < HALF
            print("Basis", width, conjugates, peak, len(available))
            for guard in (HALF, GUARD):
                summary(minimum(fields, guard, width))

    narrow = [q for q in candidates(24, False) if degree(q) <= 32]
    assert len(narrow) == 20
    print("14 best below 32 inclusive", log2(prod(sorted(narrow, reverse=True)[:14])))
    for d in (4, 8, 16, 32):
        eligible = [q for q in narrow if degree(q) <= d]
        print("Degree cap", d, len(eligible), log2(prod(eligible)))
    flags = {q: tile(q) for q in narrow}
    single, eight, linked = ([q for q in narrow if flags[q][i]] for i in range(3))
    print("Isolated four, eight orbit, linked candidates", single, eight, linked)
    assert len(single) == 14 and prod(single) < HALF
    assert not eight and set(linked) == {786433, 1179649}
    caps = {q: twists(q) for q in narrow}
    short = [q for q in narrow if caps[q] is not None and caps[q] <= 107]
    assert len(short) == 15 and prod(short) >= GUARD
    summary(short)
    assert all((1+(degree(q)-1)*caps[q])*(q//2)**2 < 2**63 for q in short)
    print("Short classes", sum(x is not None for x in caps.values()), short,
          sum(2*(N-N//degree(q)) for q in short))
    low = [q for q in narrow if degree(q) <= 8]
    assert max(CONTROL)**10 * 2**24 < HALF
    hybrid = CONTROL[:8]+low
    summary(hybrid, [8]*8+[degree(q) for q in low])
    assert prod(hybrid) >= GUARD


if __name__ == "__main__":
    main()
