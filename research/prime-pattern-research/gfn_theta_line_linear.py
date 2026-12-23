"""Linear positive inverse intervals, arithmetic fixtures and model prices."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from itertools import product
from math import gcd, isqrt, prod


BITS = 332192835
EXECUTION = D(".0040042001")
FLOOR = D(".500087571661")
WHEELS = {
    25: (170000000, 113700000),
    26: (112000000, 123192776),
}


def schedule(size, depth):
    caps = [1, *(1 << i for i in range(depth))]
    groups = []
    for i, cap in enumerate(caps):
        slots = len(caps)-i
        quotient, extra = divmod(size, slots)
        if quotient < cap:
            groups.extend([quotient]*(slots-extra)+[quotient+1]*extra)
            break
        groups.append(cap)
        size -= cap
    assert groups[0] == 1 and all(0 < a <= b for a, b in zip(groups, caps))
    assert all(groups[j] <= sum(groups[:j]) for j in range(1, len(groups)))
    return groups[::-1]


def walk(word, groups):
    calls = visits = offset = 0
    for g in groups[:-1]:
        active = word >> offset & ((1 << g)-1)
        calls += 1
        visits += g
        if active.bit_count() % 2:
            while g > 1:
                left = g//2
                lower = active & ((1 << left)-1)
                calls += 1
                visits += left
                if lower.bit_count() % 2:
                    active, g = lower, left
                else:
                    active >>= left
                    g -= left
            return active, calls, visits
        offset += g
    return word >> offset, calls, visits


def trees():
    panels = tested = failures = 0
    for depth in range(2, 5):
        caps = [1, *(1 << i for i in range(depth))]
        energies = {}
        for groups in product(*(range(1, cap+1) for cap in caps)):
            size = sum(groups)
            energies[size] = min(energies.get(size, size**2), sum(x*x for x in groups))
        for size, energy in energies.items():
            groups = schedule(size, depth)
            assert energy == sum(g*g for g in groups)
            panels += 1
            for word in range(1 << size):
                hit, calls, visits = walk(word, groups)
                offset = 0
                odd = False
                for g in groups:
                    odd |= bool((word >> offset & ((1 << g)-1)).bit_count() % 2)
                    offset += g
                assert hit == odd and calls <= depth and visits < size
                failures += word != 0 and not hit
                tested += 1
    print("Trees, supports, missed nonempty", panels, tested, failures)


def cert(n, shift):
    e = (n-1)//2
    # Independent left-to-right exponentiation with negative base.
    result = 1
    for bit in bin(e)[2:]:
        result = result**2 % n
        if bit == "1":
            result = (-3*result) % n
    assert result == pow(3, e, n)
    if result != n-1:
        return False
    return discriminator(n, shift)


def discriminator(n, shift):
    t = 1 << shift
    k = (n-1)//t
    if k < t:
        return True
    s = k % t
    ab = k//t
    delta = s*s-4*ab
    return delta < 0 or isqrt(delta)**2 != delta


def inverse(H, count, drop_lower=False, trim=False):
    last = 3*count-2
    out = [1]*count
    for d in range(2, isqrt(1+H*last)+1):
        if gcd(d, H) != 1:
            continue
        r = -pow(H, -1, d) % d
        if trim:
            r %= 1 << last.bit_length()
        if r % 3 == 1 and r <= last and (drop_lower or d*d <= 1+H*r):
            out[(r-1)//3] += 1
    return out


def oriented(H, count):
    out = [1]*count
    for d in range(1, H, 3):
        if gcd(d, H) == 1:
            e = pow(d, -1, H)
            k = (d*e-1)//H
            if e % 3 == 2 and k <= 3*count-2:
                assert k % 3 == 1
                out[(k-1)//3] += 1
    return out


def fixtures():
    total = positives = broken = too_far = squares = 0
    truncated = full = 0
    seen, earlier = set(), set()
    for ps in ((5,), (5, 7), (5, 7, 11), (5, 7, 11, 13)):
        count = (ps[-1]+2)//3
        shifts = (13, 14) if ps[-1] == 13 else range(6, 13)
        for shift in shifts:
            t = 1 << shift
            for w in ((1, 5) if ps[-1] == 13 else (1, 5, 7, 11)):
                H = t*prod(ps)*w
                if H % 3 != 1 or 2*(1+(3*count-2)*H) >= t**3:
                    continue
                block = {1+H*(1+3*j) for j in range(count)}
                if ps[-1] == 13 and block & earlier:
                    continue
                seen.update(block)
                earlier.update(1+H*(1+3*j) for j in range(count+9))
                exact = []
                for j in range(count):
                    n = 1+H*(1+3*j)
                    pairs = [d for d in range(1, isqrt(n)+1) if n % d == 0]
                    assert (len(pairs) == 1) == cert(n, shift)
                    assert all(d == 1 or 1 < d < H and n//d < H for d in pairs)
                    exact.append(len(pairs))
                    positives += len(pairs) == 1
                    squares += (len(pairs) > 1 and len(pairs) % 2)
                    total += 1
                got = inverse(H, count)
                assert got == exact
                if H <= 20000:
                    assert oriented(H, count) == exact
                    full += 1
                truncated += inverse(H, count, trim=True) != exact
                broken += inverse(H, count, True) != exact
                if ps[-1] == 13:
                    continue
                extra = count+9
                literal = []
                for j in range(extra):
                    n = 1+H*(1+3*j)
                    literal.append(sum(n % d == 0 for d in range(1, isqrt(n)+1)))
                too_far += inverse(H, extra) != literal
        print("Through", ps[-1], "cumulative inputs, unique, primes, damage, false, full",
              total, len(seen), positives, broken, too_far, truncated, squares, full)
    assert total > 107 and total > positives > 0 and broken and too_far and truncated and full
    examples = 0
    for shift in range(3, 9):
        t = 1 << shift
        for a in range(1, t//2):
            for b in range(1, t//2):
                n = (1+t*a)*(1+t*b)
                if 2*n < t**3:
                    assert not discriminator(n, shift)
                    examples += 1
    print("Discriminant controls", examples)
    if not squares:
        for h in range(16, 10000, 48):
            n = 1+h
            num = sum(n % d == 0 for d in range(1, isqrt(n)+1))
            if num > 1 and num % 2:
                assert inverse(h, 1) == [num]
                print("Separate ordinary false", n, num)
                break
        else:
            raise AssertionError("square control missing")


def rate(b, density):
    error = 1/(2*(D(".69314")*b)**2)
    return D("1.781")*b*(1-error)*density/333192839


def loss(b, size):
    _, start = WHEELS[b]
    big = D(1 << b)
    false = D(size)*(1/(D(".031")*big*(start-384)*D(".69314"))+D(2)**-191)
    joint = D("1.2")**2/(big-1)
    assert false < D("1e-6") and joint < D("1e-7")
    return false, joint


def bound(b, size, depth, density, cap=None):
    groups = schedule(size, depth)
    c = D(sum(x*x for x in groups))/size**2
    if cap is None:
        cap = c+D(".005")
    assert c <= cap
    t = size*rate(b, density)
    assert t < D("1.2") and cap*D("1.2")**2 < 1 and cap*D("1.2") < 1
    bad = sum(loss(b, size))+EXECUTION+D("1e-36")+D(2)**-128
    return c, t, 1-(-t+cap*t*t/2).exp()-bad


def prices():
    print("Wheel 22 maximum")
    top = D("1.782")*29*(1+1/(2*(D(".69314")*29)**2))/332192808
    assert 2**29-30-29*isqrt(2**29) > 333192839
    assert 1-(1-top)**(2**22) < D(".482")
    print(top, 2**22*top, 1-(1-top)**(2**22))
    for b, size, depth, cap in ((25, 2**23, 23, ".34"),
                                (26, 5400000, 25, ".15"),
                                (26, 5420000, 25, ".15")):
        print("Case", b, size, depth, "debits", *loss(b, size))
        for density in (D(1), D(".99")):
            c, t, score = bound(b, size, depth, density, D(cap))
            print("rho, c, t, net", density, *(str(z)[:18] for z in (c, t, score)))
            if size != 5400000:
                assert score >= FLOOR
        operations = 2*BITS-WHEELS[b][0]
        if size != 5400000:
            for density in (D(1), D(".99")):
                p = rate(b, density)
                risk = EXECUTION+loss(b, size)[1]+D(2)**-128
                n = int(((1-FLOOR-risk).ln()/(1-p).ln()).to_integral_value(rounding=ROUND_CEILING))
                assert n <= size and 1-(1-p)**(n-1)-risk < FLOOR <= 1-(1-p)**n-risk
                years = (75*86400+(n+1)*operations*D(".0066899224")*2)/31557600
                print("Uniform", density, n, "modeled T4 years", round(years, 3))
        for multiplier in (1, 2, 3):
            one = operations*D(".0066899224")*multiplier
            left = 31557600-75*86400-2*one
            print("Proof, left, fixed, marginal", *(str(z)[:15] for z in
                  (one, left, left/depth, left/(size-1))))
    for b in WHEELS:
        for depth in (23, 24, 25):
            def value(n):
                return bound(b, n, depth, D(".99"))[2]
            lo, hi = 5000000, 6400000
            assert value(lo) < FLOOR <= value(hi)
            while lo+1 < hi:
                mid = (lo+hi)//2
                if value(mid) >= FLOOR:
                    hi = mid
                else:
                    lo = mid
            print("Cut depth first n, adjacent", b, depth, hi,
                  str(value(lo))[:18], str(value(hi))[:18], schedule(hi, depth)[:6])
            assert value(lo) < FLOOR <= value(hi)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 54
        prices()
        fixtures()
        trees()
