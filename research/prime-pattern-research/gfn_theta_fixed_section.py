"""Fixed odd inputs to dyadic sections at nearby and distant depths."""

from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from math import gcd, isqrt, lcm

from structure import primes_through


Q = 65537
L = 1 << 22
S = 44*L
XS = [p for p in primes_through(444557) if p >= 409237]
YS = [y for y in range(96509, 104804) if gcd(y, 6) == 1]


def circle(x):
    # Delta times T^4 has an odd square and four times a positive square.
    square = 1+x*x
    return sum(isqrt(square-b*b)**2 == square-b*b for b in range(2, x+1, 2))


def divisors(n):
    total = 1
    p = 5
    while p*p <= n:
        power = 1
        while n % p == 0:
            power += 1
            n //= p
        total *= power
        p += 4
    return total*(2 if n > 1 else 1)


def tiny():
    for length, maximum in ((4, 31), (8, 11), (16, 3)):
        count = square_hits = ones = critical = 0
        for d in range(1, maximum+1, 2):
            for depth in range(2, 9, 2):
                x = d**(length//2) << (depth//2)
                n = 1+x*x
                value = circle(x)
                assert 2*value == divisors(n)
                count += 1
                ones += value % 2
                if depth % 4 == 2 and d % 5:
                    assert n % 5 == 0
                    square_hits += n % 25 == 0
                    if n % 25 and value % 2:
                        assert depth == 2
                        critical += 1
        assert critical and count > ones > 0
        print("Power, labels, odd, square hits, critical exceptions",
              length, count, ones, square_hits, critical)
    assert (1+(5**4 << 6)) % 5 and (1+(3**2 << 6)) % 5


def quotient(a):
    y = pow(a, Q-1, Q*Q)
    assert y % Q == 1
    return (y-1)//Q


def packed(residues):
    freq = [0]*Q
    for c in residues:
        freq[c] += 1
    return Decimal(''.join(f"{x:07d}" for x in reversed(freq)))


def phases(left, right):
    # No carries between seven-digit output blocks, even at the entire area.
    assert len(left)*len(right) < 10**7
    with localcontext() as context:
        context.prec = 14*Q
        product = packed(left)*packed(right)
        digits = str(product).zfill(14*Q)
    assert len(digits) == 14*Q and digits.isdigit()
    coeff = [int(digits[i:i+7]) for i in range(14*Q-7, -1, -7)]
    freq = [a+b for a, b in zip(coeff, coeff[Q:])]
    assert sum(freq) == len(left)*len(right)
    return freq


def phase(depth):
    assert depth % 32 == 16
    return depth//16 * pow(64, -1, Q) % Q


def exceptions(depth, left, right):
    lookup = defaultdict(list)
    for y, c in zip(YS, right):
        lookup[c].append(y)
    pairs = [(x, y) for x, c in zip(XS, left) for y in lookup.get((phase(depth)-c) % Q, ())]
    for x, y in pairs:
        assert (pow(x*y, L, Q*Q)*pow(2, depth, Q*Q)+1) % (Q*Q) == 0
    return pairs


def nearby():
    assert len(XS) == len(YS) == 2766 and Q in primes_through(Q)
    left, right = [quotient(x) for x in XS], [quotient(y) for y in YS]
    freq = phases(left, right)
    print("Minimum, maximum, first minimum phase", min(freq), max(freq), freq.index(min(freq)))
    by_depth = {}
    for offset in (-16, 16, 48, 16+32*Q):
        depth = S+offset
        pairs = set(exceptions(depth, left, right))
        assert len(pairs) == freq[phase(depth)]
        by_depth[offset] = pairs
        multiplier = pow(2, depth, Q*Q)
        for x in XS[:64]:
            for y in YS[:64]:
                value = (pow(x*y, L, Q*Q)*multiplier+1) % (Q*Q)
                assert value % Q == 0 and (value == 0) == ((x, y) in pairs)
        print("Offset, phase, square count", offset, phase(depth), len(pairs))
    assert by_depth[-16].isdisjoint(by_depth[16])
    assert by_depth[48].isdisjoint(by_depth[-16] | by_depth[16])
    assert by_depth[16] == by_depth[16+32*Q] and by_depth[16]
    assert (pow(2, S+8, Q)+1) % Q
    return left, right, freq


def guard_primes():
    primes = set(primes_through(2_000_000))
    out = []
    for p in primes:
        if p % 64 != 1:
            continue
        r = (p-1)//((p-1) & (1-p))
        if r in primes and pow(2, 16*r, p) == p-1 and pow(2, 16, p) != p-1:
            if pow(2, p-1, p*p) != 1:
                out.append((r, p))
    return sorted(out)


def common_zero(left, right, freq):
    target = freq.index(min(freq))
    j = (64*target-1) * pow(2, -1, Q) % Q
    group = exceptions(16+32*j, left, right)
    assert len(group) == 74
    remaining = [x*y for x, y in group]
    period = Q
    seen = {Q}
    chosen = []
    for r, p in guard_primes():
        if r in seen or p in seen:
            continue
        assert pow(2, 32, p) != 1 and pow(2, 32*r, p) == 1
        step = pow(2, 32, p)
        residue = -(1 << 16) % p
        recovery = {}
        for k in range(r):
            recovery[residue] = k
            residue = residue*step % p
        assert len(recovery) == r
        bins = defaultdict(list)
        for d in remaining:
            if d % p:
                bins[recovery[pow(d, -L, p)]].append(d)
        if not bins:
            continue
        k = max(bins, key=lambda t: (len(bins[t]), -t))
        j += period*((k-j)*pow(period, -1, r) % r)
        period *= r
        seen.update((p, r))
        chosen.extend((d, p) for d in bins[k])
        remaining = [d for d in remaining if d not in bins[k]]
        if not remaining:
            break
    assert not remaining and len(chosen) == 74
    for t in range(75):
        depth = 16+32*(j+t*period)
        if depth <= S:
            continue
        assert phase(depth) == target
        hits = [(pow(2, depth, p*p)*pow(d, L, p*p)+1) % (p*p) for d, p in chosen]
        assert all(hit % p == 0 for hit, (_, p) in zip(hits, chosen))
        if all(hits):
            break
    assert depth.bit_length() < 1024 and all(hits)
    print("CRT guards, max guard, exponent bits, t", (len(seen)-1)//2,
          max(p for _, p in chosen), depth.bit_length(), t)
    print("Explicit all-zero depth", depth)


def factors(m):
    p = 3
    while p*p <= m:
        if m % p == 0:
            yield p
            while m % p == 0:
                m //= p
        p += 2
    if m > 1:
        yield m


def long_period_guards():
    counts = []
    trial = primes_through(127)[1:]
    for i in range(60_000):
        m = (1 << 30)+1+2*i
        r = (m << 31)+1
        p = (r << 23)+1
        if any(r % t == 0 or p % t == 0 for t in trial):
            continue
        if not any(pow(b, (r-1)//2, r) == r-1 for b in (3, 5, 7)):
            continue
        if pow(2, p-1, p) != 1 or gcd(pow(2, 2*L, p)-1, p) != 1:
            continue
        if pow(2, p-1, p*p) == 1 or pow(2, (r-1)//16, r) == 1:
            continue
        if any(pow(2, (r-1)//a, r) == 1 for a in factors(m)):
            continue
        assert r > 1 << 61 and r*r > p and m < 1 << 31
        counts.append((r, p))
        if len(counts) == 32:
            break
    print("Tested odd m and guards retained", i+1, len(counts))
    return counts


def small_period():
    hit = missed = lifts = 0
    for length, r in ((4, 5), (8, 7)):
        p = 2*length*r+1
        for d in range(1, p):
            positions = [j for j in range(r)
                         if (pow(d << (2+3*j), length, p)+1) % p == 0]
            if pow(d, (p-1)//2, p) == 1:
                assert not positions
                missed += 1
                continue
            assert len(positions) == 1
            hit += 1
            j = positions[0]
            values = [(pow(d << (2+3*(j+t*r)), length, p*p)+1) % (p*p)
                      for t in range(p)]
            assert all(v % p == 0 for v in values) and values.count(0) == 1
            lifts += p
    assert hit and missed
    print("Small period hits, square-sign misses, lifts", hit, missed, lifts)


def cofactor_controls():
    tests = exact = 0
    for length, limit in ((4, 7), (8, 3), (16, 1)):
        for d in range(1, limit+1, 2):
            for e in range(2, 13, 2):
                n = (d**length << e)+1
                if n >= 10_000:
                    continue
                step = n*n
                for p in factors(n):
                    step = step//p*(p-1)
                for j in (1, 2, 3):
                    shift = j*step
                    assert shift % 2 == 0 and pow(2, shift, n*n) == 1
                    assert ((n-1)*pow(2, shift, n*n)+1) % (n*n) == n
                    tests += 1
                    if shift < 20_000:
                        m, remainder = divmod(((n-1) << shift)+1, n)
                        assert not remainder and gcd(m, n) == 1 and isqrt(m)**2 < m
                        exact += 1
    assert exact
    print("Shared-depth tests, exact nonsquares", tests, exact)


def recurrence_controls():
    total = 0
    for size in range(1, 7):
        common = (1 << (size-1).bit_length())*lcm(*(2**i-1 for i in range(1, size+1)))
        for mask in range(1 << size):
            for state in range(1 << size):
                first = {}
                while state not in first:
                    first[state] = len(first)
                    state = (state >> 1) | (((state & mask).bit_count() % 2) << (size-1))
                transient = first[state]
                period = len(first)-transient
                assert transient <= size and common % period == 0
                if not mask:
                    assert period == 1
                total += 1
        assert max(0, (1 << (size-1)) >> (size-1)) == 1
        assert (1 << (size-1)) >> size == 0
    # 2^(48/L) <= 1/(1-48/L). A sharper exponential upper bound
    # uses log(2) < .694. Check inward shifts on either axis.
    scale = 1_000*L
    for axis in (XS, YS):
        assert axis[-2]*scale < axis[-1]*(scale-694*48)
        assert axis[0]*scale < axis[1]*(scale-694*48)
    print("Finite linear recurrence checks", total)


def signatures():
    guards = long_period_guards()
    left, right = dict.fromkeys(XS, 0), dict.fromkeys(YS, 0)
    decomposed = {}
    for y in YS:
        rem = y
        odd = []
        for v in factors(y):
            while rem % v == 0:
                rem //= v
                if v in odd:
                    odd.remove(v)
                else:
                    odd.append(v)
        assert rem == 1
        decomposed[y] = odd
    counts = []
    for index, (r, p) in enumerate(guards):
        values = {v for y in right for v in decomposed[y]} | left.keys()
        sign = {v: int(pow(p, (v-1)//2, v) != 1) for v in values}
        left = {x: 2*tag+sign[x] for x, tag in left.items()}
        right = {y: 2*tag+sum(sign[v] for v in decomposed[y]) % 2 for y, tag in right.items()}
        for tags in (left, right):
            for z in list(tags)[:8]:
                assert (1 if tags[z] % 2 else 0) == (pow(z, (p-1)//2, p) == p-1)
        shared = set(left.values()) & set(right.values())
        left = {x: tag for x, tag in left.items() if tag in shared}
        right = {y: tag for y, tag in right.items() if tag in shared}
        tally = Counter(left.values())
        counts.append(sum(tally[tag] for tag in right.values()))
        if not shared:
            break
    print("Uncovered products", counts)
    assert counts[-1] == 0
    print("Final guard", index+1, r, p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    tiny()
    common_zero(*nearby())
    small_period()
    cofactor_controls()
    recurrence_controls()
    signatures()
