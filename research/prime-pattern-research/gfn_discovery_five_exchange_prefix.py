"""Unsigned square finish and biased prefix division on the five exchanged fields.

Use terminal in place of gfn_skip_divide8.terminal. Run with assertions enabled
for the interval proof, direct polynomial checks and signed overflow controls.
"""

from random import Random

from gfn_skip_divide8 import (K, LIMIT, MODULI, ORDER, R, half, layers, octet,
                              reference, root, terminal as previous, times, wide_fold)


FIXED = MODULI[:5]


def biased(x, q):
    """Arithmetic shift and low-word multiply-add on a signed input."""
    assert -LIMIT <= x < LIMIT
    result = x-q*(x >> 30)
    assert -(q-K) <= result < q+(q-K)
    return result


def unsigned_octet(values, sign, w, q):
    """Use all 36 triangular terms, including doubled off-diagonal terms."""
    x = [half.half_fold(value, q) for value in values]
    z = {j: times(sign*x[j], w, q, True) for j in range(4, 8)}
    sums = [0]*8
    for i in range(8):
        for j in range(i, 8):
            a = x[i] if i == j else 2*x[i]
            b = z[j] if i+j >= 8 else x[j]
            k = (i+j) % 8
            sums[k] += a*b
            assert abs(a) < LIMIT and abs(sums[k]) < 1 << 63

    words = []
    for total in sums:
        # q*(2-q) == 1 mod R. Keep u unsigned for the high product.
        # The other high word is from the *signed* triangular sum.
        u = ((total % R)*(2-q)) % R
        value = (total >> 32)-((u*q) >> 32)
        assert R*value == total-u*q and -LIMIT <= value < LIMIT
        words.append(value)
    return words


def prefixes(raw, t, c, q):
    partial = []
    acc = 0
    for word in raw:
        acc = biased(acc+word, q)
        partial.append(acc)
    factor = t*pow(pow(c, 8, q)-t, -1, q) % q
    return partial, times(acc, factor, q, True)


def common_fold(x, q):
    """Return wide_fold(x,q)-q in one add, logical shift and low multiply-add."""
    # In a 32-bit implementation add and multiply modulo R. The bias absorbs
    # the extra q because floor((x+3K/2)/K) = 1 + floor((x+K/2)/K).
    shifted = x+3*K//2
    assert 0 <= shifted < R
    result = x-q*(shifted >> 30)
    assert half.signed(result) == result
    return result


def terminal(left, right, w, c, q, preweighted, fault=None):
    """Return the same 16 residues and signed envelope as the signed terminal."""
    assert q in FIXED and c % q and len(left) == len(right) == 8
    adjusted = w*pow(c, -8, q) % q if preweighted and fault != "root" else w
    pair = []
    for values, sign in ((left, 1), (right, -1)):
        raw = unsigned_octet(values, sign, adjusted, q)
        if not preweighted:
            for i in range(1, 8):
                raw[i] = times(raw[i], pow(c, i, q), q, True)
        pair.append(prefixes(raw, w if fault == "sign" else sign*w, c, q))
    (a, da), (b, db) = pair
    common = common_fold(da+db, q)
    difference = half.half_fold(da-db, q)
    inverse = pow(w, -1, q)
    plain, weighted = [], []
    for x, y in zip(a, b, strict=True):
        # Combine the three operands in unsigned arithmetic before narrowing.
        # The intermediate sum x+y by itself may exceed the signed range.
        total, delta = x+y+common, x-y+difference
        assert max(abs(total), abs(delta)) < LIMIT
        plain.append(biased(total, q))
        weighted.append(times(delta, inverse, q, False))
    pad = (q+3)//4
    assert all(-pad <= v <= q+pad for v in plain+weighted)
    return plain+weighted


def bounds():
    peaks = []
    for q in FIXED:
        assert K < q and q*(2-q) % R == 1
        assert (q-1) % ORDER == 0 and (q-1) % (8*ORDER)
        forward = layers(q, False)
        inverse = layers(q, True)
        assert max(forward+inverse) < LIMIT
        x = half.folded_bound(forward[-1], q)

        def rounded(magnitude):
            assert magnitude < LIMIT and magnitude*LIMIT+LIMIT < 1 << 63
            return (LIMIT*q+magnitude*(q//2))//R

        z = rounded(x)
        # Row k contains k+1 ordinary and 7-k wrapped ordered terms. Their
        # absolute sum bounds every intermediate triangular accumulation.
        acc = max((k+1)*x*x+(7-k)*x*z for k in range(8))
        assert 2*x < LIMIT and acc+(R-1)*q < 1 << 63
        low, high = -((acc+(R-1)*q)//R), acc//R
        assert -LIMIT <= low <= high < LIMIT

        # Every arithmetic-shift bin maps inside [-e, q+e-1].
        e = q-K
        for d in range(-2, 2):
            for v in (d*K, (d+1)*K-1):
                assert biased(v, q) == v-d*q
        p = q+e-1
        direct = max(e-low, p+high)
        standalone = max(direct, p+rounded(-low))
        pair = 2*rounded(p)
        assert max(direct, standalone) < LIMIT and pair < 3*K//2
        h = half.folded_bound(pair, q)
        for d in (-1, 0, 1):
            for v in (max(-pair, d*K-K//2), min(pair, d*K+K//2-1)):
                assert common_fold(v, q) == wide_fold(v, q)-q
                assert half.half_fold(v, q) == wide_fold(v, q)
        # x+y-q is in [-q-2e,q+2e-2], x-y in [-q-2e+1,q+2e-1].
        join = q+2*e+h
        assert q+h < LIMIT and join < LIMIT
        pad = (q+3)//4
        assert max(e, (join*(q//2)+R-1)//R) <= pad
        assert inverse[0] == q+2*pad and rounded(inverse[-1]) <= 3*q//4
        peaks.append((acc, -low, high, direct, standalone, pair, join))
        print("q, preweighted, standalone, correction pair, join", q, direct,
              standalone, pair, join)
    print("Peak accumulator, -raw min, raw max, preweighted, standalone, pair, join",
          *map(max, zip(*peaks, strict=True)))


def replay(bases):
    rng = Random(20261223197)
    cases = changed = failures = 0
    for q in FIXED:
        omega = root(q, ORDER)
        for w in (root(q, 8), omega, pow(omega, ORDER-1, q)):
            for base in bases:
                c = base % q
                for values in half.samples(layers(q, False)[-1], q, rng):
                    a = reference(values[:8], w, c, q)
                    b = reference(values[8:], -w, c, q)
                    expected = [(x+y)*pow(c, i+1, q) % q
                                for i, (x, y) in enumerate(zip(a, b, strict=True))]
                    expected.extend((x-y)*pow(c, i+1, q)*pow(w, -1, q) % q
                                    for i, (x, y) in enumerate(zip(a, b, strict=True)))
                    for preweighted in (False, True):
                        data = values
                        if preweighted:
                            data = [times(x, pow(c, i % 8, q), q, True)
                                    for i, x in enumerate(values)]
                        args = data[:8], data[8:], w, base, q, preweighted
                        old = previous(*args)
                        new = terminal(*args)
                        assert [v % q for v in old] == [v % q for v in new] == expected
                        changed += sum(x != y for x, y in zip(old, new, strict=True))
                        cases += 1
                # Last sample is random. Both faults must change the output.
                for fault in ("root", "sign"):
                    assert [v % q for v in terminal(*args, fault)] != expected
                    failures += 1
    assert changed and cases and failures
    print("Terminal pairs, checked words per method, changed lifts, faults caught",
          cases, 16*cases, changed, failures)


def overflow_controls(base):
    """Legal preweighted octets that defeat two tempting simplifications."""
    witnesses = ((9, 123, 6), (22, 91, 6), (18, 53, 53), (29, 45, 13), (21, 65, 18))
    for q, (offset, exponent, impulse) in zip(FIXED, witnesses, strict=True):
        w = pow(root(q, ORDER), exponent, q)
        adjusted = w*pow(base, -8, q) % q
        values = [-K//2-offset]*8
        signed = octet(values, 1, adjusted, q, False)
        unsigned = unsigned_octet(values, 1, adjusted, q)
        assert all(a-b in (0, q) for a, b in zip(signed, unsigned, strict=True))
        p = 0
        for v in signed[:7]:
            p = biased(p+v, q)
        first = p+signed[7]
        # With a single nonzero coefficient the two raw octets coincide.
        raw = unsigned_octet([-K//2-impulse]+[0]*7, 1, adjusted, q)
        a, da = prefixes(raw, w, base, q)
        b, db = prefixes(raw, -w, base, q)
        second = a[0]+b[0]+wide_fold(da+db, q)
        assert -LIMIT <= second-q < LIMIT
        for damaged in (first, second):
            assert damaged >= LIMIT and half.signed(damaged) % q != damaged % q
        print("q, signed-correction overflow, missing-bias overflow", q, first, second)


def counts():
    """Per 16 preweighted words. Compare identical joins, roots and raw products."""
    # Two ratio products, 14 prefix additions, a sum and a difference.
    # Include the two extra operands in every pair of final joins as adds.
    high, low, adds = 2, 4, 14+2+16
    # Previous: 18 rounded high products and 18 low multiply-adds.
    previous_counts = high+18, low+18, adds, 0
    # New: 16 floor folds, two biased rounded folds with one add each.
    new_counts = high, low+18, adds+2, 18
    # Signed alternative: use ((x >> 29)+1) >> 1 for each prefix quotient,
    # plus two narrow correction folds. Same low products as both above.
    shift_counts = high, low+18, adds+18, 34
    for label, row in (("previous", previous_counts), ("signed shift", shift_counts),
                       ("unsigned", new_counts)):
        h, lo, a, shifts = row
        print(label, "high, low, adds, shifts, price with free shifts",
              h, lo, a, shifts, h+lo+a/2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and overflow checks")
    from gfn_discovery_trits import first, second

    bases = first().radix, second().radix
    bounds()
    replay(bases)
    overflow_controls(bases[0])
    counts()
