"""Check the terminal inverse scale, compact handoff and first forward bounds."""

from math import prod
from random import Random

from gfn_anchor_grid import N, PRIMES, SHIFT, axes


R = 1 << 32
Q = prod(PRIMES)
COFACTORS = tuple(Q//q for q in PRIMES)+(Q,)
CAP = tuple((q*R+q*q)//(2*R) for q in PRIMES)+(7,)
GUARD = 495*Q//1000


def center(x, q):
    return (x+q//2) % q-q//2


def mont(x, q):
    low = center(x*(2-q), R)
    assert (x-low*q) % R == 0
    return (x-low*q)//R


def times(x, w, q):
    return mont(x*center(w*R, q), q)


def fold(x, q):
    return x+q if x < 0 else x-q


def inverse_paths():
    """Track plain ancestors across the final two local runs of the paired engine."""
    runs = []
    for sibling in range(2):
        words = [None]*16
        for depth in (3, 2, 1, 0):
            half = 8 >> depth
            for group in range(1 << depth):
                for k in range(half):
                    i = 2*half*group+k
                    j = i+half
                    if depth == 3:
                        path = 8*sibling+group
                    else:
                        assert (words[i] is None) != (words[j] is None)
                        path = words[i] if words[i] is not None else words[j]
                    words[i], words[j] = (None, path) if group&1 else (path, None)
        runs.append(words)
    assert all((a is None) == (b is None) for a, b in zip(*runs, strict=True))
    labels = []
    for i in range(16):
        # The second sibling exits Base=2 with inverse_mask(3) = 8.
        a, b = runs[0][i], runs[1][i ^ 8]
        assert (a is None) != (b is None)
        labels.append(a if a is not None else b)
    assert sorted(labels) == list(range(16))
    print("Disjoint plain paths per 32 outputs", len(labels))


def bounds():
    """Allow every old coefficient cap and the off-guard correction bound."""
    mass = sum(CAP)
    short = sum(CAP[:4])
    full_max = short_max = 0
    for q in PRIMES:
        full = mass*(q//2)+R
        partial = short*(q//2)+2**55
        assert max(full, partial) < 2**63
        z = full//R+q//2+1
        w = partial//R+q//2+1
        assert z < 2*q and z < R//2
        assert w+3*q//4 < R//2
        assert (q//2)*w+w+3*q//4 < q*R//2
        assert 7*q < 2*R
        assert (1 << 29)+2+3*abs(q-(1 << 30)) < q
        full_max, short_max = max(z, full_max), max(w, short_max)
    print("Full and short row bounds", full_max, short_max)


def last_root(q, scale):
    """Both orientations of the last pair remain compact with adjusted roots."""
    nonresidue = next(x for x in range(2, 128) if pow(x, (q-1)//2, q) == q-1)
    root = pow(nonresidue, (q-1)//4, q)
    assert root**2 % q == q-1
    small = 3*q//4
    count = 0
    for left in (-q, -1, 0, 1, q):
        for right in (-small, -1, 0, 1, small):
            for a, b in ((left, right), (right, left)):
                plain = times(a+b, scale, q)
                weighted = times(b-a, root*scale, q)
                assert (plain-scale*fold(a+b, q)) % q == 0
                assert (weighted-scale*times(b-a, root, q)) % q == 0
                assert 4*max(abs(plain), abs(weighted)) < 3*q
                count += 1
    return count


def first_split(q):
    """The first paired forward split restores the old signed envelope."""
    edge = 7*q//4
    values = (-edge, -q, -1, 0, 1, q, edge)
    checks = 0
    for plain in values:
        for weighted in values:
            for coefficient in (q//2, -(q//2)):
                x, y = fold(plain, q), mont(weighted*coefficient, q)
                assert abs(x) <= q and 4*abs(y) < 3*q
                assert 4*max(abs(x+y), abs(x-y)) < 7*q
                checks += 1
    return checks


def counterexample():
    q = PRIMES[0]
    scale = R**2//(N//2)
    residue = 2*pow(R, -1, q) % q
    # A legal compact representative for the interface alone.
    wrong = residue+fold(mont(-1, q), q)
    assert 4*residue < 3*q and wrong == 1_573_978_113 > q
    # Now demand the actual scaled root output. Change the previous sign.
    source = residue*pow(scale, -1, q) % q
    actual = times(source, scale, q)
    prev = mont(1, q)
    assert source == 153_043_469 and actual == -526_254_081 and prev == 349_241_344
    internal = actual+fold(prev, q)
    assert internal == -1_401_749_506 < -q and 4*abs(internal) < 7*q
    assert fold(internal, q) == actual+prev
    print("Abstract and scaled-root strict failures", wrong, internal)


def compact(x, q, rng):
    word = center(x, q)
    alternate = word-q if word > 0 else word+q
    if rng.randrange(2) and 4*abs(alternate) < 3*q:
        return alternate
    return word


def plan(shared, u, a):
    s = prod(PRIMES[j] for j in shared)
    scales, weights = [], []
    for j, q in enumerate(PRIMES):
        if j in shared:
            factor = a*R**2*pow(N//2, -1, q) % q
            numerator = R**2
        else:
            factor = a*R**4*pow(s*u*u*(N//2), -1, q) % q
            numerator = s*R**2
        scales.append(factor)
        weights.append(center(numerator*pow(a*COFACTORS[j], -1, q), q))
    return scales, weights


def exercise(shared, u, a, rng):
    s = prod(PRIMES[j] for j in shared)
    base = s*u
    scales, weights = plan(shared, u, a)
    roots = sum(last_root(q, w) for q, w in zip(PRIMES, scales, strict=True))
    whole = [(a*m+base//2)//base for m in COFACTORS]
    aligned = [a+SHIFT*((a*(m-s)+s*SHIFT//2)//(s*SHIFT)) for m in COFACTORS]
    rows = [[center(v, q) for v in whole] for q in PRIMES]
    limits = []
    for j in shared:
        total = sum(abs(v)*t for v, t in zip(rows[j], CAP, strict=True))+R
        assert 4*total <= 3*R*PRIMES[j]
        limits.append(.5+total/(R*PRIMES[j]))

    coefficients = [0, -1, GUARD, -GUARD, base, -base]
    coefficients.extend(rng.randrange(-GUARD, GUARD+1) for _ in range(250))
    slots = []
    for i, x in enumerate(coefficients):
        raw, t = [], []
        for j, q in enumerate(PRIMES):
            prior = pow(R, -3, q) if j in shared else u*u*pow(R, -5, q)
            word = compact(x*(N//2)*prior*scales[j], q, rng)
            raw.append(word)
            t.append(mont(word*weights[j], q))
            assert abs(t[j]) <= CAP[j] and (t[j]*COFACTORS[j]-x) % q == 0
        # Use the exact integer lift and rational floor to isolate the new handoff.
        subtotal = sum(v*m for v, m in zip(t, COFACTORS[:-1], strict=True))
        assert (x-subtotal) % Q == 0
        t.append((x-subtotal)//Q)
        assert abs(t[-1]) <= 7
        previous = coefficients[i-1] if i else -coefficients[-1]
        numerator = a*(x*base+previous)*65536+rng.randrange(65536)*base**2
        quotient = numerator//(65536*base**2)
        correction = quotient-sum(v*w for v, w in zip(t, whole, strict=True))
        short = u*quotient-sum(v*w for v, w in zip(t, aligned, strict=True))
        assert abs(correction) < R and abs(short) < 2**55
        z = []
        for j, q in enumerate(PRIMES):
            if j in shared:
                value = correction+sum(v*w for v, w in zip(rows[j], t, strict=True))
            else:
                value = short+sum(center(aligned[k], q)*t[k] for k in shared)
            z.append(mont(value, q))
            sent = z[j] if j in shared else z[j]+raw[j]
            assert abs(sent) < R//2
            assert (sent*R-quotient*(1 if j in shared else u)) % q == 0
        slots.append((quotient, z, raw))

    failed = 0
    for i, (quotient, z, raw) in enumerate(slots):
        prior, before, source = slots[i-1]
        sign = -1 if i == 0 else 1
        expected = a*coefficients[i]-base*quotient+sign*prior
        for j, q in enumerate(PRIMES):
            if j in shared:
                v = sign*before[j]
                combined = raw[j]+v
                internal = raw[j]+fold(v, q)
                failed += abs(internal) > q
                assert 4*abs(internal) < 7*q < 2*R
                assert abs(fold(internal, q)) <= q
                # The strict versions only use the true sum for comparison here.
                single = combined+(-q if v >= -raw[j] else q)
                multiplier = ((v >> 1)+(raw[j] >> 1)+2**28) >> 29
                uniform = combined-multiplier*q
                for result in (fold(internal, q), single, uniform):
                    assert abs(result) <= q and (result*R-expected) % q == 0
                assert (internal*R-expected) % q == 0
            else:
                value = center(-base, q)*z[j]+sign*(before[j]+source[j])
                result = mont(value, q)
                assert abs(result) < q and (result*R**2-u*expected) % q == 0
    print("Group, multiplier, peak full-row ratio, strict failures", shared, a, max(limits), failed)
    return roots, len(slots)*len(PRIMES), failed


def study():
    inverse_paths()
    bounds()
    counterexample()
    print("Forward edge checks", sum(first_split(q) for q in PRIMES))
    left, right = axes()
    rng = Random(20261221565)
    roots = outputs = bad = 0
    for i in (0, -1):
        _, first, x = left[i]
        _, second, y = right[i]
        shared = tuple(sorted(first+second))
        for a in (1, 3):
            checks, words, failed = exercise(shared, SHIFT*x*y, a, rng)
            roots += checks
            outputs += words
            bad += failed
    assert (roots, outputs, bad) == (2200, 11264, 1120)
    print("Root pairs, field outputs, strict failures", roots, outputs, bad)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the exact signed range checks")
    study()
