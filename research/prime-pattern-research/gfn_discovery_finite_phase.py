"""Bound actual positions exposed to a short later period on eight exponents."""

from math import ceil, exp, expm1, gcd, isqrt, log, log1p

START = 332_192_808
MAX_T = 6*((1 << 28)-1)+1
SUPPLY = 3_600_000
LIMIT = 1600
CUTOFF = 79
WIDTH = 8


def binary_sizes(limit):
    """Floor log2 Phi_r(2), using totients and parity of distinct prime count."""
    phi = list(range(limit+1))
    even = bytearray([1])*(limit+1)
    for p in range(2, limit+1):
        if phi[p] == p:
            for r in range(p, limit+1, p):
                phi[r] -= phi[r]//p
                even[r] ^= 1
    return [v-sign for v, sign in zip(phi, even)]


def check_sizes():
    # Exact integer division in the product formula, independent of the sieve.
    limit = 12*512
    sizes = binary_sizes(limit)
    values = [(1 << r)-1 for r in range(limit+1)]
    for r in range(1, limit+1):
        assert values[r].bit_length()-1 == sizes[r]
        for multiple in range(r+r, limit+1, r):
            values[multiple], rem = divmod(values[multiple], values[r])
            assert rem == 0
    order_count = sum((values[r].bit_length()-1)//CUTOFF for r in range(1, limit+1)
                      if r//gcd(r, 12) <= 512)
    assert order_count == 11_339
    print("Exact cyclotomic sizes, order cap", limit, order_count)


def allows_power(period, exponent, max_value, cutoff):
    """Can 1 < value <= max_value equal either sign of 2^exponent mod q?"""
    a = exponent % period
    # The two possible rotations of value +/- 2^a only need small shifts.
    return (max_value + (1 << min(a, cutoff)) > 1 << cutoff and
            (max_value << min(period-a, cutoff)) + 1 > 1 << cutoff)


def allows_quadratic(period, k, top, cutoff):
    """Odd signed period gives x^2 +/- c*x +/- 1 with c=2^((period+1)/2)."""
    powers = (2*k % period, (k+(period+1)//2) % period, 0)
    for origin in powers:
        a, b, c = ((exponent-origin) % period for exponent in powers)
        if max(a, b, c) < cutoff:
            if (top*top << a)+(top << b)+(1 << c) <= 1 << cutoff:
                return False
    return True


def possible(r, n, d, top, cutoff):
    """Bit masks for two opposite-root pairs (one bit only for linear t)."""
    period = r//gcd(r, 2)
    if d == 1:
        return int(allows_power(period, -n, top, cutoff) and
                   allows_power(period, -2*n, top*top, cutoff))
    assert d == 4 and n % 4 == 0
    k = n//4
    if period % 2:
        return 3 if allows_quadratic(period, k, top, cutoff) else 0
    if not allows_power(period, r//4-2*k, top*top, cutoff):
        return 0
    if r % 8:
        return 3
    first = allows_power(period, r//8-k, top, cutoff)
    second = allows_power(period, 3*r//8-k, top, cutoff)
    return int(first) + 2*int(second)


def gap(top, cutoff, stride):
    """Smallest phase distance at which a pair is not ruled out by size."""
    delta = 1
    while top*((1 << (stride*delta))+1) <= 1 << cutoff:
        delta += 1
    return delta


def window_bound(masks, same, different):
    # At physical size each orientation has at most one hit. For the reduced
    # controls allow multiple hits of each orientation at spacing >= same.
    total = 0
    for bit in (1, 2):
        available = 0
        for j, mask in enumerate(masks):
            if j >= available and mask & bit:
                total += 1
                available = j+same
    if total == 2 and same >= len(masks):
        if not any((left & 1) and (right & 2) and abs(i-j) >= different
                   for i, left in enumerate(masks) for j, right in enumerate(masks)):
            return 1
    return min(total, sum(bool(mask) for mask in masks))


def paired_bound(bound, masks, r, d, start, step, top, cutoff, same, different):
    """Exclude a second hit via the product and ratio at both positions."""
    if bound != 2 or (d == 4 and same < len(masks)):
        return bound
    period = r//gcd(r, 2)
    for i, left in enumerate(masks):
        if not left:
            continue
        for j in range(i+1, len(masks)):
            right = masks[j]
            if not right:
                continue
            offset = (j-i)*step//d
            if d == 1:
                if j-i < same:
                    continue
                ratio = -offset
            else:
                if j-i < different or (left == right and left != 3):
                    continue
                ratio = r//4-offset if r % 4 == 0 else None
            if ratio is not None:
                shift = min(ratio % period, -ratio % period)
                if shift and top*((1 << min(shift, cutoff))+1) <= 1 << cutoff:
                    continue
            combined = (2*start+(i+j)*step)//d
            if allows_power(period, -combined, top*top, cutoff):
                return 2
    return 1


def direct_control(cutoff, top, start, step, maximum):
    """Directly check every strike and both budgets on two small panels."""
    assert 2*top*top <= 1 << cutoff
    sizes = binary_sizes(maximum)
    primes = [q for q in range((1 << cutoff)+1, maximum+1, 2)
              if all(q % z for z in range(3, isqrt(q)+1, 2))]
    by_order = {}
    covered = set()
    for d in (1, 4):
        same = gap(top, cutoff, step//d)
        different = gap(top**2, cutoff, 2*step//d)
        count = double = 0
        for q in primes:
            strikes = []
            for j in range(WIDTH):
                n = start+j*step
                scale = 1 << n
                for t in range(3, top+1, 2):
                    if (scale*t**d+1) % q == 0:
                        strikes.append((j, t))
            if not strikes:
                continue
            order = 1
            a = 2
            while a != 1:
                a = 2*a % q
                order += 1
            by_order.setdefault(order, set()).add(q)
            covered.add((d, gcd(order, 8)))
            masks = [possible(order, start+j*step, d, top, cutoff) for j in range(WIDTH)]
            for width in range(2, WIDTH+1):
                bound = window_bound(masks[:width], same, different)
                tighter = paired_bound(bound, masks[:width], order, d, start, step, top,
                                        cutoff, same, different)
                assert sum(j < width for j, _ in strikes) <= tighter <= bound
            assert len(set(j for j, _ in strikes)) == len(strikes)
            for j, t in strikes:
                assert masks[j]
                if d == 4 and order % 8 == 0:
                    x = (t << ((start+j*step)//4)) % q
                    index = 1 if x*x % q == pow(2, order//4, q) else 2
                    assert masks[j] & index
            count += len(strikes)
            double += len(strikes) > 1
            if cutoff == 7 and d == 4 and q == 137:
                assert strikes == [(0, 5), (4, 3)]
                assert (5 << 1)**2 % q == -((3 << 5)**2) % q
                assert top*(1+(1 << 4)) <= 1 << cutoff
        print("Small cutoff, d, primes, strikes, multiple", cutoff, d, len(primes), count, double)
    assert all(len(seen) <= sizes[r]//cutoff for r, seen in by_order.items())
    return covered


def target():
    assert 2*MAX_T**2 <= 1 << CUTOFF
    sizes = binary_sizes(12*LIMIT)
    totals = {d: [0]*WIDTH for d in (1, 4)}
    pooled = {1: 0, 4: 0}
    paired = {1: 0, 4: 0}
    thresholds = {}
    raw = 0
    gaps = {d: (gap(MAX_T, CUTOFF, 12//d), gap(MAX_T**2, CUTOFF, 24//d)) for d in (1, 4)}
    print("Physical gaps", gaps)
    for e in range(1, LIMIT+1):
        for s in (1, 2, 3, 4, 6, 12):
            r = e*s
            if gcd(r, 12) != s:
                continue
            budget = sizes[r]//CUTOFF
            raw += budget
            if not budget:
                continue
            for d in (1, 4):
                masks = [possible(r, START+12*j, d, MAX_T, CUTOFF) for j in range(WIDTH)]
                for j, mask in enumerate(masks):
                    if mask:
                        totals[d][j] += budget
                bound = window_bound(masks, *gaps[d])
                pooled[d] += budget*bound
                paired[d] += budget*paired_bound(bound, masks, r, d, START, 12, MAX_T,
                                                 CUTOFF, *gaps[d])
        for d in (1, 4):
            if 201*max(totals[d]) >= SUPPLY:
                thresholds.setdefault((d, "any"), e)
            if 201*pooled[d] >= WIDTH*SUPPLY:
                thresholds.setdefault((d, "pool"), e)
            if 201*paired[d] >= WIDTH*SUPPLY:
                thresholds.setdefault((d, "paired"), e)
        if e == 512:
            print("Order-only cap", raw)
            assert raw == 11_339
            assert max(totals[1]) == 9546 and max(totals[4]) == 10_592
            assert paired == {1: 19_253, 4: 20_419}
            for d in (1, 4):
                print("Degree, phase caps, pooled, paired", d, totals[d], pooled[d], paired[d])
                sensitivity(max(totals[d]), SUPPLY)
                sensitivity(paired[d], WIDTH*SUPPLY)
    print("First periods not excluding 0.5%", thresholds)


def sensitivity(hits, population):
    lift = population/(population-hits)
    p = exp(.5772156649015329)*79/332_192_807*lift
    jobs = ceil(log(.5)/log1p(-p))
    years = (jobs+1)*332_192_807*.006480088699308169/31_557_600
    print("Lift, P13, jobs, T4-years", lift, -expm1(13*log1p(-p)), jobs, years)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    check_sizes()
    coverage = direct_control(7, 7, 4, 4, 4096) | direct_control(11, 31, 260, 12, 32768)
    assert len(coverage) == 8
    print("Covered (degree, gcd of order with 8)", sorted(coverage))
    sensitivity(0, SUPPLY)
    target()
