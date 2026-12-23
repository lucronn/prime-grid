"""Integer range certificate for three scaled quartets and one restoring quartet."""

from itertools import product

from gfn_discovery_parity_check import output_limit
from gfn_discovery_parity_grid import PRIMES
from gfn_half_fold_check import K, LIMIT, R, folded_bound, raw_bounds, signed


WIDE = 1 << 63


def folded_peak(bound, q, rounded):
    """Scan both ends of each occupied quotient bin, including half ties."""
    bias = K//2 if rounded else 0
    low, high = LIMIT, -LIMIT
    upper = min(bound, LIMIT-1)
    for quotient in range((-bound+bias)//K, (upper+bias)//K+1):
        left = max(-bound, quotient*K-bias)
        right = min(upper, (quotient+1)*K-bias-1)
        for x in (left, right):
            if rounded:
                assert ((x >> 29)+1) >> 1 == quotient
            else:
                assert x >> 30 == quotient
            result = x-quotient*q
            assert signed(result) == result
            low = min(low, result)
            high = max(high, result)
    if rounded:
        return max(-low, high)
    # For a biased fold the relevant error is the excess outside [0,q].
    return max(-low, high-q)


def weighted(bound, q):
    # |Rw-qt| <= floor(q/2). The rounded quotient adds at most q/2.
    return (LIMIT*q+bound*(q//2))//R


def corrected(bound, q, pad):
    # A floor product lies between -e and q+e. Combine it with the biased fold.
    error = (bound*(q//2)+R-1)//R
    assert max(q+pad, q+error) < LIMIT
    return q+pad+error


def finish_check(t, q, bound):
    """The additive quartet and the subtractive octet differ at one low word."""
    m = signed((q-2)*signed(t))
    c = signed((2-q)*signed(t))
    plus, minus = t+q*m, t-q*c
    assert max(abs(plus), abs(minus)) < WIDE
    assert plus % R == minus % R == 0
    a, b = plus//R, minus//R
    assert b == (t >> 32)-((q*c) >> 32)
    assert a == b-(q if signed(t) == -LIMIT else 0)
    assert (a*R-t) % q == 0 and max(abs(a), abs(b)) <= bound < LIMIT


def quartet(bound, q, weight):
    """The absolute row sum bounds every prefix in any accumulation order."""
    assert bound < LIMIT and weight <= 4*(q//2)
    cap = LIMIT*(weight+q)
    assert cap < WIDE
    output = cap//R
    # Exercise all 16 input corners with a synthetic row saturating the
    # weight budget. These are arithmetic probes, independent of root choices.
    base, extra = divmod(weight, 4)
    row = [base+(i < extra) for i in range(4)]
    assert max(row) <= q//2
    for signs in product((-1, 1), repeat=4):
        total = 0
        for sign, coefficient in zip(signs, row, strict=True):
            total += sign*bound*coefficient
            assert abs(total) <= bound*weight < WIDE
        finish_check(total, q, output)
    for tie in (-LIMIT, 0, LIMIT):
        for delta in (-1, 0, 1):
            finish_check(tie+delta, q, output)
    return output, cap


def terminal(bound, q):
    # Half folds add K/2 before shifting signed values, so equality fails.
    assert bound < 3*K//2
    x = folded_peak(bound, q, True)
    z = weighted(x, q)
    assert x == folded_bound(bound, q) and max(2*x, z) < LIMIT
    # Output k has k+1 ordinary and 7-k wrapped ordered products.
    # This counts doubled off-diagonal contributions twice.
    totals = [(k+1)*x*x+(7-k)*x*z for k in range(8)]
    assert max(totals)+LIMIT*q < WIDE
    raw = [(total+LIMIT*q)//R for total in totals]
    assert raw == raw_bounds(q, x, 0xff) and max(raw) < 3*K//2
    join = max(value+folded_peak(value, q, True) for value in raw)
    assert join < LIMIT
    return x, max(totals), max(raw), join


def inverse_limit(q, pad):
    # Sibling outputs can have the same type at 16. Bound both excesses by
    # max(pad, ceil(q/4)), since their input was strictly below LIMIT.
    bound = q+2*max(pad, (q+3)//4)
    peak = bound
    for _ in range(8):
        assert bound < LIMIT
        # From here on the two children always have opposite types.
        restored = corrected(bound, q, pad)
        bound = restored+weighted(restored, q)
        peak = max(peak, restored, bound)
    assert peak < LIMIT
    # Depth zero rounds with two shifts, avoiding a signed addition of K/2.
    output = max(folded_peak(bound, q, True), weighted(bound, q))
    assert output == output_limit(q) and output < q
    return peak, output


def ranges(q):
    assert q % (1 << 19) == 1 and q*(q-2) % R == R-1
    pad = folded_peak(LIMIT, q, False)
    assert pad == max(q-K, 2*(K-q))
    forward = q+weighted(q, q)
    peak = forward
    weight = (19*q-1)//50
    for _ in range(3):
        shallow, _ = quartet(forward, q, weight)
        assert 100*shallow <= 69*q
        first = shallow+weighted(shallow, q)
        forward = first+weighted(first, q)
        peak = max(peak, forward)
    d13 = corrected(forward, q, pad)
    d14 = d13+weighted(d13, q)
    restored, wide = quartet(d14, q, 4*(q//2))
    assert 2*restored <= 3*q
    d17 = corrected(restored, q, pad)
    peak = max(peak, d14, restored, d17)
    assert peak < LIMIT
    x, partial, raw, join = terminal(d17, q)
    inverse, output = inverse_limit(q, pad)
    return dict(shallow=shallow, second_skip=forward, d14=d14, restore=restored,
                wide=wide, d17=d17, forward=peak, folded=x, partial=partial,
                raw=raw, join=join, inverse=inverse, output=output)


def negative_controls(q, bound):
    # Relaxing .38 to .40 loses the uniform two-skip certificate.
    loose = (LIMIT*(q+(2*q-1)//5))//R
    for _ in range(2):
        loose += weighted(loose, q)
    assert loose >= LIMIT
    # A synthetic restoring row with four maximal weights. Tune the sum of
    # the inputs to make the raw low word 2^18 and signed m exactly -2^18.
    unit = 1 << 18
    h = q//2
    period = R//unit
    adjustment = (4*bound-pow(h//unit, -1, period)) % period
    assert 0 <= bound-adjustment <= bound < LIMIT
    total = (4*bound-adjustment)*h
    assert total % R == unit and signed((q-2)*total) == -unit
    unsigned = total+q*(R-unit)
    assert total < WIDE and unsigned >= WIDE and unsigned//R >= LIMIT
    finish_check(total, q, 3*q//2)
    assert (1+q*signed(2-q)) % R != 0  # wrong correction sign on t=1
    print("Rejected .40 bound, unsigned numerator", loose, unsigned)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable quartet range assertions")
    assert len(set(PRIMES)) == len(PRIMES) == 64
    data = {q: ranges(q) for q in PRIMES}
    for name in data[PRIMES[0]]:
        print(name, "peak, q", *max((row[name], q) for q, row in data.items()))
    print("Minimum output slack", min(q-row["output"] for q, row in data.items()))
    largest = max(PRIMES)
    negative_controls(largest, data[largest]["d14"])
