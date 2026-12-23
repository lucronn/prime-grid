"""Certify complementary-power omissions and bound terminal work at equal odds."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd, prod

import gmpy2 as mp
from flint import fmpz

import gfn_phase_transfer as phase
import gfn_symmetric_carry as carry
from gfn_doubled_order import factors
from structure import primes_through


GATES = {
    (1, 11, 4): "d66a1a7c3ff77e089f319058124047b4a27423848be221411d9ef669ab191df4",
    (1, 13, 4): "21844c1dbc3819e76cc726191b130d1cffaf550b9f39f39b18daec4f4d4b140b",
    (1, 17, 4): "bd222e735ddf2396eb02da53b11e112fd4a9769bc06079844d0cc48bb0579edd",
    (1, 17, 5): "de722c483c4203b565bf6685abf6af71bf5106af4e891084964400631665bfc1",
    (4, 385, 3): "cedd48de052ccf082cbcf0664fdf06e4619220c14cf6878991fb6a11aa2cce0d",
}
SCALE = 1 << 768
L = 1 << 23


def prefix(s, d, k, rounding):
    """Enclose the normalized power using only leading bits, with a guard."""
    with mp.context(precision=128, round=mp.RoundUp):
        top = int(mp.ceil(L*(mp.log2(d)-s*(k-1))))
    assert 0 < top < 10_000_000
    with mp.context(precision=top+832, round=rounding):
        ratio = mp.mpfr(d)/(1 << (s*(k-1)))
        return mp.floor((ratio**L)*SCALE)


def gap(w):
    # Only the verified rational inequality is needed from this recurrence.
    numer, denom = w, SCALE
    p0, p, q0, q = 0, 1, 1, 0
    while q <= 1 << 335:
        a, rem = divmod(numer, denom)
        numer, denom = denom, rem
        p0, p = p, p0+a*p
        q0, q = q, q0+a*q
    assert q < 1 << 365 and gcd(p, q) == 1
    error = abs(w*q-p*SCALE)
    assert error*q < SCALE
    assert (SCALE-(error+q)*(1 << 333))*(1 << 367) > q*SCALE
    return q.bit_length()


def gates():
    for key, digest in GATES.items():
        lower = prefix(*key, mp.RoundDown)
        assert lower == prefix(*key, mp.RoundUp)
        w = int(lower % SCALE)
        assert sha256(w.to_bytes(96, "big")).hexdigest() == digest
        print("Shift, omitted, k, denominator bits", *key, gap(w))
    assert 17**4 < 2**17 and 385*8 < 2**12
    assert 255**256 < 2**2047 and L//256 > 333
    assert carry.L == L and 1 << 39 < carry.LOW < carry.HIGH < 1 << 40
    # Upper exponent bounds using d0 < 2^(17/4) or d0 < 2^3 and R >= 1.
    cases = [(3, 17, 0), (4, 12, 0), (4, 17, 3*L-367)]
    for k, quarter_bits, log_r in cases:
        power = (1 << k)-1
        log_u = quarter_bits*(L//4)+333
        bound = k*(1+L)+power*(log_u-L+2)-(1 << (k-1))*log_r
        assert bound < 39*L
        print("k, quarter bits of d0, lower log R, upper log N over L",
              k, quarter_bits, log_r, round(bound/L, 6))
    assert 17**2 < 2**9 and 333+367+3 < L//2
    assert 385 < 1 << 9 and 333+367+2 < 3*L


def impossible(n, f, u, k, residue):
    """Both inequalities are necessary for k prime occurrences."""
    if residue*f >= k*u:
        return True
    degree = 1 << k
    return n*f**(degree-1)*residue**(degree//2) >= (2*f)**k*(k*u)**(degree-1)


def synthetic():
    rows = recurrences = extra = 0
    for k in range(3, 7):
        for f in (2, 4, 8, 16):
            for a in combinations_with_replacement(range(1, 9), k):
                qs = [1+f*x for x in a]
                n = prod(qs)
                raw = prod(x-1 for x in qs)
                common = gcd(n-1, raw//f**(k-1))
                for required in {common, f}:
                    u = (n-1)//required
                    t, rem = divmod(raw, required*f**(k-1))
                    assert not rem
                    r = (u-1) % f**(k-1)+1
                    assert not impossible(n, f, u, k, r)
                    extra += raw % (required*f**k) != 0
                    rows += 1
                    a_prefix = q_prefix = 1
                    for j, q in enumerate(qs):
                        delta = a_prefix*u-t*q_prefix*f**(k-j-1)
                        assert 0 < delta*q < a_prefix*u*(k-j)
                        assert j or delta >= r
                        a_prefix *= a[j]
                        q_prefix *= q
                        recurrences += 1
    assert extra
    print("Synthetic cases, prefix inequalities, invalid extra F", rows, recurrences, extra)


def safe(n, f, u):
    if u*u >= n:
        return False
    k = 3
    while f**(k-1) < u:
        r = (u-1) % f**(k-1)+1
        if not impossible(n, f, u, k, r):
            return False
        k += 1
    return True


def check_small():
    for length in (4, 8, 16):
        counts = Counter()
        for s in range(1, 6):
            f = 1 << (s*length)
            for d in range(5, 200, 2):
                if d % 3 == 0:
                    continue
                parts = factors(d)
                m = f*d**length
                n = m+1
                prime = bool(fmpz(n).is_prime())
                sign = pow(3, m//2, n) == m
                failed = {r for r in parts if pow(3, m//(2*r), n) == m}
                full = sign and not failed
                assert not full or prime
                assert not prime or sign
                counts["inputs"] += 1
                counts["prime"] += prime
                counts["inconclusive"] += prime and not full
                for mask in range(1 << len(parts)):
                    kept = [r for i, r in enumerate(parts) if mask & (1 << i)]
                    omitted = prod(r**v for r, v in parts.items() if r not in kept)
                    u = omitted**length
                    if not safe(n, f, u):
                        continue
                    w = prod(kept)
                    h = pow(3, m//(2*w), n)
                    if kept:
                        result = carry.check_tree(h, n, kept)[0]
                    else:
                        result = h == m
                    assert result == (sign and failed.isdisjoint(kept))
                    assert not result or prime
                    assert not full or result
                    counts["certificates checked"] += 1
                    counts["omissions"] += omitted > 1
                    counts["repeated omitted"] += any(v > 1 and r not in kept for r, v in parts.items())
                    counts["beyond old"] += u > f*f
                    counts["empty"] += not kept
                    counts["additional proofs"] += result and not full
        print("L, small certificates", length, dict(counts))


def axis_histograms(shift):
    if shift == 1:
        axes = ((632161, 659273), (659293, 686495))
        get_axis = phase.four.disjoint.axis
    else:
        axes = ((237377, 247389), (219468, 228725))
        get_axis = phase.four.axis
    hist = []
    supports = []
    for low, high in axes:
        with redirect_stdout(None):
            _, rows = get_axis(low, high)
        if shift == 1:
            rows = [[phase.four.disjoint.SEEDS[i] for i in row] for row in rows]
        supports.append([set(row)-{2} for row in rows])
        hist.append(Counter(map(len, supports[-1])))
    print("Shift, axis histograms", shift, *(sorted(h.items()) for h in hist))
    pairs = Counter()
    for l, nl in hist[0].items():
        for r, nr in hist[1].items():
            pairs[min(l+r, 9)] += nl*nr
    # Revisit only pairs whose separate counts could reach eight. Lower
    # cells keep the relaxed upper bound, even in the presence of overlap.
    right = {size: [b for b in supports[1] if len(b) == size] for size in hist[1]}
    revised = pairs.copy()
    for a in supports[0]:
        for size, group in right.items():
            total = len(a)+size
            if total < 8:
                continue
            revised[min(total, 9)] -= len(group)
            for b in group:
                revised[max(7, len(a | b))] += 1
    assert revised[9] == (657 if shift == 1 else 5)
    assert sum(revised.values()) == sum(pairs.values()) and max(revised) == 9
    return pairs, revised


def structure_bounds():
    # Lower envelopes of sorted odd prime powers, allowing repeated supports
    # in this relaxation (for example 5 and 25).
    powers = set()
    for p in primes_through(53)[2:]:
        value = p
        while value <= 53:
            powers.add(value)
            value *= p
    assert prod(sorted(p for p in primes_through(53) if p >= 5)[:10]) > carry.HIGH//2
    assert prod(sorted(x for x in powers if x > 17)[:8]) > carry.HIGH//2
    assert 256**5 > carry.HIGH//16
    assert 17*17 > 255 and 13*13 < 255
    assert 256*prod(sorted(x for x in powers if x > 17)[:6]) > carry.HIGH//16
    low_nine = prod(primes_through(31)[2:])
    assert low_nine*5 > carry.HIGH//16
    assert low_nine*37 > 11*(carry.HIGH//16)
    assert low_nine*5*37 > 7*(carry.HIGH//2)
    assert low_nine*37*41 > 35*(carry.HIGH//2)


def retained(shift, method, size):
    if method == "all":
        return size
    if shift == 1:
        if method == "old bound":
            return size
        if size == 9:
            return 8
        return 7 if size == 8 and method == "gates" else size
    if size == 9 and method == "gates":
        return 6
    if size >= 8:
        return size-2
    return size-1 if size >= 5 else size


def terminal(size, bits):
    """Upper bounds for the existing decreasing, floor-half binary tree."""
    levels = size.bit_length()-1
    width = 37*size+bits
    deep = 2*size-(1 << (levels+1))
    extra = 0
    if deep:
        extra = 37*deep+bits-1
        if size in (3, 5, 7, 9):
            # In these trees the deeper leaves are exactly the smallest powers.
            extra = (width*deep-1)//size
    last = min(49, (width-1)//size)
    limit = levels*(width-1)+extra+last
    calls = 2*size-1
    return carry.pool.upward(carry.seconds((limit, limit, calls, calls)))


def savings(pairs, shift, method, n, original):
    # Charge the n most expensive rows, including duplicate and ineligible rows.
    bits = 40-shift
    costs = [terminal(retained(shift, method, size), bits) for size in range(1, 10)]
    assert costs == sorted(costs) and max(costs) <= original
    left = n
    discount = D(0)
    for size in sorted(pairs, reverse=True):
        count = min(left, pairs[size])
        last = 3*(original-costs[size-1])
        discount += count*last
        left -= count
        if not left:
            return discount, last
    raise AssertionError("short raw list")


def prices():
    structure_bounds()
    with redirect_stdout(None):
        fees = carry.prices()
    assert terminal(9, 39) == fees[-1]
    for shift in (1, 4):
        loose, pairs = axis_histograms(shift)
        print("Raw pair bounds, exact counts at eight and nine", sorted(pairs.items()))
        print("One terminal copy by size", *(terminal(m, 40-shift) for m in range(1, 10)))
        if shift == 1:
            plan, base, batches, size = phase.budget.FULL, 12353, 2, phase.four.disjoint.SIZE
            gaps = [carry.HEIGHT-1-phase.budget.order.length(2*d) for d in phase.four.disjoint.RANKS]
        else:
            plan, base, batches, size = phase.four.PLAN, 14086, 3, phase.four.SIZE
            gaps = [carry.HEIGHT-1-phase.budget.order.length(16*d) for d in phase.four.ENDS]
        with redirect_stdout(None):
            screen = phase.budget.screen_price(base, D(1), batches=batches, axes=size)
        for index, rate in enumerate((D(1), D(".99"))):
            with redirect_stdout(None):
                plan_row = phase.build(shift, rate, fees)
                archived = phase.budget.quote(gaps, screen, rate, phase.budget.JOINT[index],
                                              fees, supply=plan)
            n = plan_row.n
            archived += plan_row.high*L*(phase.budget.PLAIN-phase.budget.MIXED)/phase.YEAR
            for label, m, p in (("archived", phase.budget.MIXED, phase.budget.PLAIN),
                                ("peak", phase.M, phase.P), ("adverse", phase.ADVERSE, phase.P)):
                original = archived if label == "archived" else plan_row.bill(m, p)
                slope = (4 if m >= p else 5) if shift == 4 else 0
                price = plan_row.other+carry.MIXED*m+carry.PLAIN*p
                price += 318*(phase.budget.BOUNDARY if label == "archived" else phase.UPDATED)
                def credit(loss):
                    return plan_row.old_discount*min((price-slope*L*(m-p)-loss)/plan_row.old_price,
                                                     m/phase.budget.MIXED)
                def quote(histogram, method):
                    amount, last = savings(histogram, shift, method, n, fees[-1])
                    discount = amount+credit(last)-credit(0)
                    if method == "gates":
                        discount -= 10  # one fixed preparation allowance for the entire list
                    return original-discount/phase.YEAR

                methods = ("all", "old bound", "positive", "gates")
                bills = [quote(pairs, method) for method in methods]
                assert all(cost <= quote(loose, method) for method, cost in zip(methods, bills))
                print(shift, rate, label, n, "original, all, old bound, positive, gates, new seconds",
                      *(round(q, 8) for q in (original, *bills)),
                      round((bills[1]-bills[-1])*phase.YEAR, 3))
                assert bills[-1] < bills[1] <= bills[0] < original


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and interval assertions")
    with localcontext() as ctx:
        ctx.prec = 60
        gates()
        synthetic()
        check_small()
        prices()
