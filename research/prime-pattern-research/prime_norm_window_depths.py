"""Checks for tracing complete signed intervals down the ternary tower."""

from collections import Counter, defaultdict
from math import gcd, isqrt
from random import Random

from flint import arb, ctx, fmpz

from structure import primes_through
from prime_norm_half_jump import first, second
from prime_norm_half_lottery_carries import rotate
from prime_norm_window_directions import valuation
from prime_norm_window_phases import reduced, theta
from prime_norm_window_ternary import axis, square_root


def shifts(size, root, D):
    """Odd r with |r|<2M and D dividing r + Z/2."""
    start = 1-2*size
    r = start+2*((-root-start)*pow(2, -1, D) % D)
    return range(r, 2*size, 2*D)


def projected(size, root, D, R):
    w = 0
    for r in shifts(size, root, D):
        w ^= theta((root+r)//D, R)
    return w


def numerator(value, D, R):
    """Terms of the shifted interval and its reflection after tracing."""
    return theta(2*((value+D//2)//D), R)


def phases(n, Q, K):
    return [square_root(n-3*y*y, K)*pow(2, -1, Q) % Q for y in range(Q//3)]


def interval_tests():
    stats = Counter()
    for size, n in ((8, 2), (16, 2), (40, 2), (24, 3), (64, 4), (128, 4)):
        K = 2*n
        Q = 3**K
        for target in (0, 3, 66, 78, 3*(size**2//12), 3*(size**2//10)):
            label = 32*target+31
            for t in axis(size, 8):
                y = 16*t+3
                root = square_root(label-3*y*y, K)*pow(2, -1, Q) % Q
                direct = [r for r in range(1-2*size, 2*size, 2)]
                exact = sum(first(r)+second(t) == target for r in axis(size, 2))
                raw = [j for j in direct if (root+j) % Q == 0]
                if size**2 <= Q and target < Q//2:
                    assert len(raw) == exact
                    stats["integer"] += 1
                if 2*size < Q:
                    assert len(raw) == int(abs(2*((root*pow(2, -1, Q)) % Q)-Q) < 2*size)
                for d in range(1, K):
                    D = 3**d
                    R = Q//D
                    roots = shifts(size, root, D)
                    assert list(roots) == [r for r in direct if not (root+r) % D]
                    packet = projected(size, root, D, R)
                    start = numerator(2*size+root, 2*D, R)
                    stop = numerator(2*size-root, 2*D, R)
                    # Shift endpoints by their modular halves before rounding.
                    half = root*pow(2, -1, Q) % Q
                    left = numerator(size+half, D, R)
                    right = numerator(size-half, D, R)
                    assert reduced(rotate(packet, 1, R) ^ rotate(packet, -1, R)
                                   ^ left ^ right, R) == 0
                    stats["ordinary halves"] += bool(reduced(start ^ stop ^ left ^ right, R))
                    if roots:
                        center = (roots[0]+roots[-1])//2
                        k = (root+center)//D
                        count = len(roots)
                        assert reduced(rotate(packet, 1, R) ^ rotate(packet, -1, R)
                                       ^ theta(k+count, R) ^ theta(k-count, R), R) == 0
                        stats["central null"] += k % R == 0
                        stats["geometric null"] += count % R == 0
                    before = len(roots)
                    after = len(shifts(size, root, 3*D))
                    if R == 3:
                        assert reduced(packet, R) == (before-after) % 2
                        stats["bottom differs"] += reduced(packet, R) != len(raw) % 2
                    if D > 2*size:
                        assert before <= 1
                        assert bool(reduced(packet, R)) == bool(before-len(raw))
                    stats["traces"] += 1
                    stats["multiple"] += before > 1
    assert stats["ordinary halves"] and stats["bottom differs"] and stats["multiple"]
    assert stats["geometric null"]
    print("intervals", dict(stats))


def fiber_chart_tests():
    """Exact overlaps for independent choices on a unit-Y class."""
    stats = Counter()
    for depth, size in ((4, 8), (6, 16), (6, 24)):
        Q = 3**depth
        U = isqrt(Q)
        free = axis(size, 8)
        for label in (31, 2143, 2527):
            roots = phases(label, Q, depth)
            for d in range(2, depth//2+1):
                D = 3**d
                p, R = D//3, Q//D
                for y0 in range(p):
                    if not y0 % 3:
                        continue
                    active = {(16*t+3)//p % R for t in free if (16*t+3) % p == y0}
                    if not active:
                        continue
                    ell = len(active)
                    assert ell <= U//D
                    wave = [projected(size, roots[y0+p*i], D, R) for i in range(R)]
                    misses = sum(not reduced(wave[i], R) for i in active)
                    for i in active:
                        if not reduced(wave[i], R):
                            root = roots[y0+p*i]
                            allowed = shifts(size, root, D)
                            center = (allowed[0]+allowed[-1])//2
                            assert (root+center) % Q == 0
                            assert bool(shifts(size, root, Q)) == bool(center % 2)
                            stats["even midpoint"] += center % 2 == 0
                    for j in range(depth-d+1):
                        g = 3**j
                        m = R//g
                        for c in (0, 1, 2, 3, 6, 9):
                            if c >= m or (g > 1 and gcd(c, m) != 1):
                                continue
                            hits = nulls = 0
                            for a in range(g):
                                for b in range(m):
                                    indicator = amplitude = 0
                                    for i in range(m):
                                        pos = a+g*i
                                        k = g*(c*i*i+b*i) % R
                                        amplitude ^= rotate(wave[pos], k, R)
                                        if pos in active:
                                            indicator ^= 1 << k
                                    nonzero = bool(reduced(amplitude, R))
                                    hits += nonzero and bool(reduced(indicator, R))
                                    nulls += not nonzero
                            if g == R:
                                assert hits == ell-misses
                                stats["omissions"] += misses
                            else:
                                assert hits > ell
                            if g > 1:
                                assert nulls == 1
                            stats["outputs"] += R
                            stats["charts"] += 1
    assert stats["omissions"] and stats["even midpoint"]
    print("fiber charts", dict(stats))


def common_chart_tests():
    stats = Counter()
    for depth, size, labels in ((4, 16, (31, 127)), (6, 16, (2143, 2527))):
        Q = 3**depth
        q = Q//3
        for label in labels:
            roots = phases(label, Q, depth)
            for d in range(1, depth):
                D = 3**d
                p, R = D//3, Q//D
                # Embed all traced values into the common order-q ring.
                amplitudes = []
                for root in roots:
                    bits = projected(size, root, D, R)
                    amplitudes.append(word_from_lifts(bits, p))
                chirps = range(q) if q <= 27 else (0, 1, 2, 3, 6, 9)
                for c in chirps:
                    zero = 0
                    for b in range(q):
                        value = 0
                        for y, v in enumerate(amplitudes):
                            if v:
                                value ^= rotate(v, c*y*y+b*y, q)
                        if b % 3:
                            stats["unit"] += 1
                            if not reduced(value, q):
                                assert d == 1 and c % 3 == 0
                                zero += 1
                        else:
                            stats["nonunit nulls"] += not reduced(value, q)
                    assert zero <= 2
                    stats["unit nulls"] += zero
                    stats["common charts"] += 1
                if depth != 6 or d < 3:
                    continue
                for step in range(1, d-1):
                    g = 3**step
                    s = p//g
                    for y0 in range(g):
                        if y0 % 3 == 0:
                            continue
                        for c in (1, 2, 4):
                            for b in range(s):
                                survivors = 0
                                for v in range(R):
                                    value = 0
                                    for i in range(q//g):
                                        k = g*(c*i*i+(b+s*v)*i)
                                        value ^= rotate(amplitudes[y0+g*i], k, q)
                                    survivors += bool(reduced(value, q))
                                assert survivors in (0, R-1, R)
                                stats["mixed groups"] += 1
                                stats["one cancellation"] += survivors == R-1
    assert stats["nonunit nulls"] and stats["unit nulls"] and stats["one cancellation"]
    print("common charts", dict(stats))


def word_from_lifts(bits, step):
    out = 0
    while bits:
        place = bits & -bits
        out |= 1 << (step*(place.bit_length()-1))
        bits ^= place
    return out



def normal_energy(x):
    return (3*x*x+x)//2


def free_energy(t):
    return 8*t*t+3*t


def modular_counts(size, P, subset):
    a = (2*size+1)//3
    normal = [normal_energy(x) for x in range(-(a//2), a//2+1)]
    free = [free_energy(t) for t in axis(size, 8) if not subset or t % 3 == 1]
    counts = Counter((g+f) % P for g in normal for f in free)
    return normal, free, counts


def corr(values, P):
    return Counter((a-b) % P for a in values for b in values)


def quadratic_tests():
    stats = Counter()
    rng = Random(236)
    for size in (16, 64, 256):
        for subset in (False, True):
            previous = 0
            for j in range(1, 10):
                P = 3**j
                normal, free, counts = modular_counts(size, P, subset)
                total = len(normal)*len(free)
                left = P*sum(c*c for c in counts.values())
                right = previous or total**2
                ra, rb = corr(normal, P), corr(free, P)
                assert left == P*sum(v*rb[-a % P] for a, v in ra.items())
                # The primitive character energy is the difference of two depths.
                assert left >= right
                na = sum(v*v for v in ra.values())
                nb = sum(v*v for v in rb.values())
                sa = sum(v*v for v in corr(normal, P//3).values())
                sb = sum(v*v for v in corr(free, P//3).values())
                assert (left-right)**2 <= (P*na-P//3*sa)*(P*nb-P//3*sb)
                previous = left
                stats["energy panels"] += 1
                stats["variance positive"] += left > total*total
                poor = {u for u in range(P) if 2*counts[u]*P < total}
                assert len(poor)*total**2 <= 4*P*(left-total**2)
                for words in (7, 32, 256):
                    slope = 2**rng.randrange(8)*5*7
                    start = rng.randrange(P)
                    bad = sum((start+slope*i) % P in poor for i in range(words))
                    assert bad <= len(poor)*((words+P-1)//P)
                    stats["word intervals"] += 1
                    stats["no wrap"] += words < P
                if P < 3*size:
                    continue
                # Direct completed graph, since the normal quadratic is a permutation.
                roots = {normal_energy(x) % P: x for x in range(P)}
                assert len(roots) == P
                for u in (0, 1, 2, P//3-1, rng.randrange(P)):
                    bound = len(normal)//2
                    recovered = sum(min(x, P-x) <= bound for x in
                                    (roots[(u-f) % P] for f in free))
                    assert recovered == counts[u]
                    stats["graph count"] += 1
    for radius in (1, 2, 7, 13, 39):
        values = range(-radius, radius+1)
        pairs = Counter(a*a+b*b for a in values for b in values)
        exact = sum(count*count for count in pairs.values())
        assert exact <= 256*radius**2*(1+(2*radius).bit_length())
        for p in (9, 27, 81, 243, 729):
            bound = (1+2*radius**2//(p//3))*exact
            for shift in (0, p//3, 2*p//3):
                folded = Counter(((a+shift)**2+(b+shift)**2) % p
                                 for a in values for b in values)
                assert sum(count*count for count in folded.values()) <= bound
                stats["dual energies"] += 1
    print("quadratics", dict(stats))


def physical():
    n = 104795162
    m = 166096402
    log2 = arb(2).log()
    log3 = arb(3).log()
    log_ratio = n*log3-m*log2
    assert arb("1.0188") < log_ratio.exp() < arb("1.0191")
    depth = 139726857
    margin = arb(4*m)/3-(depth-1)*log3/log2
    assert margin > 42 and margin < 43
    assert (depth-1)*log3+1 < 2**28
    assert 120*2**56 < 2**63
    assert 2**42 > (2**37+12)*24
    # Simultaneous failure margins, expressed in base-two logarithms.
    high = 3*n//2
    ratio = ((high-1)*log3-3*m*log2/2)/log2
    assert ratio < -1 and 3*log_ratio.exp()**3 < 4
    assert 2*n < 2**28 and 15*2**22 < 2**26
    for loss in (184, 178):
        first = 2*ratio-396
        second = ratio-m//2
        log_bound = loss+54+1+max(first, second)
        assert log_bound < -150
        print("loss exponent", loss, "simultaneous log2 bound", log_bound)
    print("uniform graph depth", depth, "margin", margin,
          "mean square depth", high, "remaining trits", 2*n-high)



def guards():
    guards = [int(p) for p in primes_through(2**19) if p > 2 and p % 3 == 2]
    # Use the actual small-prime part of the repeated TF25 prescription.
    K = 209590324
    rows = {}
    for drop in range(1, 5):
        offsets = range(-(3**drop//4), 5*3**drop//8+1)
        missing = set(offsets)-{0}
        rows[drop] = {}
        for p in guards:
            modulus = p*p
            root = 11 if p == 5 else 172096
            n = -root*24*pow(2, 332192817, modulus) % modulus
            gap = 32*pow(3, K-drop, modulus) % modulus
            k0 = (-n*pow(gap, -1, p)) % p
            for k in range(offsets.start+(k0-offsets.start) % p, offsets.stop, p):
                if k in missing and (n+k*gap) % modulus:
                    rows[drop][k] = (p, (n+k*gap) % modulus//p)
                    missing.remove(k)
            if not missing:
                break
        print("guard depth", drop, "unguarded in block", sorted(missing))
    assert rows[1][1] == (3041, 385)
    assert rows[2][3] == rows[1][1]
    # Two more offsets for the wider axis.
    for k, p, quotient in ((2, 5, 4), (3, 5231, 1456)):
        n = -(11 if p == 5 else 172096)*24*pow(2, 332192817, p*p)
        assert (n+32*k*pow(3, K-1, p*p)) % (p*p) == p*quotient
    print("physical guards", rows[1][1], (5, 4), (5231, 1456))


def one_sided():
    stats = Counter()
    for size, depth in ((16, 6), (64, 8), (128, 9), (256, 10)):
        Q = 3**depth
        b = Q//3
        counts = Counter(first(r)+second(t) for r in axis(size, 2) for t in axis(size, 8))
        start = 3*((size**2+11)//12)
        for target in range(start, size**2//3, 3*max(1, size**2//720)):
            n = 32*target+31
            components = [0, 0, 0]
            for t in axis(size, 8):
                root = square_root(n-3*(16*t+3)**2, depth)*pow(2, -1, Q) % Q
                for sign in (1, -1):
                    k = sign*root
                    # Positive odd shifts only, lifting at most one per tier.
                    j = 1+2*((-k-1)*pow(2, -1, b) % b)
                    for r in range(j, 2*size, 2*b):
                        components[((r+k)//b) % 3] += 1
            shifts_found = sum(v for x, v in counts.items() if (x-target) % b == 0)
            assert sum(components) == shifts_found
            assert components[0] == counts[target]
            if Q > size**2 and target < b:
                assert shifts_found == counts[target]+counts[target+b]
            stats["extra aliases"] += shifts_found != counts[target]+counts[target+b]
            stats["addresses"] += 1
            if shifts_found == counts[target]:
                assert reduced(sum((x % 2) << i for i, x in enumerate(components)), 3) == counts[target] % 2
                stats["clean"] += 1
                stats["extra trace losses"] += counts[target] % 2
            else:
                stats["alias"] += 1
                stats["wrong reduction"] += bool(components[1] % 2 or components[2] % 2)
    assert stats["wrong reduction"] and stats["extra trace losses"] and stats["extra aliases"]
    print("one sided", dict(stats))


def protected():
    stats = Counter()
    for base in (31, 223):
        for w in range(1, 1800, 16):
            if w % 3 == 0:
                continue
            value = base*w*w
            count = 0
            for y in range(1, isqrt(value//3)+1, 2):
                x = isqrt((value-3*y*y)//4)
                count += x % 2 == 1 and 4*x*x+3*y*y == value
            if w % base:
                assert count % 2 == 1
                stats["coprime"] += 1
            else:
                stats["excluded"] += count % 2 == 0
    for depth, size in ((6, 512), (7, 2048)):
        Q = 3**(2*depth)
        h = Q//9
        # Full signed product indexed in units of 96.
        a = (2*size+1)//3
        normal = [normal_energy(x) for x in range(-(a//2), a//2+1)]
        free = [free_energy(t) for t in axis(size, 8)]
        counts = bytearray(Q//3)
        for g in normal:
            for f in free:
                counts[g+f] ^= 1
        assert max(normal)+max(free) < Q//3
        entries = [e for e in range(17*size**2//192, 9*size**2//96)
                   if 2*(96*e+31) > 17*size**2 and fmpz(96*e+31).is_prime()]
        assert all(counts[e] == 1 for e in entries)
        stats["prime test coefficients"] += len(entries)
        for s in range((size**2+11)//12, (size**2+11)//12+60):
            n = 96*s+31
            if n % 5 == 0:
                continue
            for e in entries:
                v = 96*e+31
                if (v+96*h) % 11 or not (v+96*h) % 121:
                    continue
                if (2*n-v) % 5 or not (2*n-v) % 25:
                    continue
                assert counts[e+h] == counts[2*s-e] == counts[(2*s-e-h) % (3*h)] == 0
                d = 1+valuation(e-s, 3)
                assert (e-s)//3**(d-1) % 3
                stats["protected"] += 1
                stats["exact lifts"] += (v+96*h) % 121 == 22 and (v-2*n) % 25 == 5
    assert stats["protected"] and stats["exact lifts"] and stats["excluded"]
    print("protected", dict(stats))



def shortened():
    stats = Counter()
    size, C = 712, 243
    Q = 9*C*C
    b = Q//3
    for offset in range(48):
        target = 3*(size**2//12+1+offset)
        n = 32*target+31
        expected = 0
        for t in axis(size, 8):
            remainder = n-3*(16*t+3)**2
            if remainder > 0:
                x = isqrt(remainder)
                expected += x*x == remainder and x % 4 == 2
        cut_start = -(7*size//64)
        cutoff = (7*size+63)//64
        for radius, free in ((8*C, axis(size, 8)), (2*size, axis(size, 8)),
                             (3*size//2, range(cut_start, cutoff))):
            first = [0]*3
            second = [0]*3
            for t in free:
                root = square_root(n-3*(16*t+3)**2, 12)*pow(2, -1, Q) % Q
                for sign in (1, -1):
                    j = 1+2*((-sign*root-1)*pow(2, -1, b) % b)
                    if j >= radius:
                        continue
                    first[((j+sign*root)//b) % 3] += 1
                    second[((sign*j+root)//b) % 3] += 1
                stats["short sites"] += 1
            extra = 0
            if radius == 8*C:
                for t in free:
                    value = n+32*Q-3*(16*t+3)**2
                    x = isqrt(value)
                    extra += x*x == value and x % 4 == 2 and x < 2*radius
            assert first[0] == second[0] == expected+extra
            assert sum(first) == sum(second)
            stats["period aliases"] += extra
            stats["reversal"] += first != second
            stats["panels"] += 1
            if radius == 3*size//2:
                assert sum(first) == expected
                stats["guard free"] += 1
    assert stats["reversal"] and stats["guard free"] == 48 and stats["period aliases"]
    print("shortened", dict(stats))



def dyadic():
    stats = Counter()
    for size, depth in ((16, 6), (64, 8), (128, 9)):
        Q = 3**depth
        q = Q//3
        free = range(-(7*size//64), (7*size+63)//64)
        counts = Counter(first(r)+second(t) for r in axis(size, 2) for t in axis(size, 8))
        start = 3*((size**2+11)//12)
        for target in range(start, start+3*max(3, size//4), 3):
            values = wrong = 0
            n = 32*target+31
            for t in free:
                y = 16*t+3
                root = square_root(n-3*y*y, depth)*pow(2, -1, Q) % Q
                assert root % 3 == 2
                values ^= 1 << ((root-2)//3)
                wrong ^= 1 << ((Q-root-2)//3 % q)
            step = 1
            while step < size//2:
                values = rotate(values, step, q) ^ rotate(values, -step, q)
                wrong = rotate(wrong, step, q) ^ rotate(wrong, -step, q)
                step *= 2
            trace = sum(((values >> (i*q//3)) & 1) << i for i in range(3))
            assert trace == counts[target] % 2
            stats["wrong root"] += (wrong & 1) != trace
            stats["addresses"] += 1
            stats["marks"] += trace
    assert stats["wrong root"] and stats["marks"]
    print("dyadic", dict(stats))



if __name__ == "__main__":
    ctx.prec = 144
    interval_tests()
    fiber_chart_tests()
    common_chart_tests()
    quadratic_tests()
    physical()
    guards()
    one_sided()
    shortened()
    dyadic()
    protected()
