"""Exact wrapped split with a geometric scale. Compare with ordinary parent squaring."""

from itertools import combinations, combinations_with_replacement, product
from random import Random

from gfn_family_sparse import ORDER, PRIMES, R, center, direct, encode, root


def form_covers():
    """One encoded copy per vertex, possibly two copies at a single vertex."""
    # The required pair ratios are those of (1,u,w,uw), up to signs.
    # An edge matched by the original copies requires equal scale errors.
    # Only equality among four errors matters, so enumerate all partitions.
    pairs = list(combinations(range(4), 2))
    checked = 0
    for errors in product(range(4), repeat=4):
        missing = [(i, j) for i, j in pairs if errors[i] != errors[j]]
        if errors[0] == errors[2] and errors[1] == errors[3] and missing:
            # Altering a single encoder cannot cover two disjoint missing pairs.
            assert all(any(i != k and j != k for i, j in missing) for k in range(4))
            checked += 1
    assert checked == 12


def check_scales():
    """Propagate the forced low-row equalities as integer exponents."""
    exponents = [0, 1]
    for k in range(2, 8):
        pairs = [(i, k-i) for i in range(1, k//2+1)]
        values = {exponents[i]+exponents[j] for i, j in pairs}
        assert values == {k}
        # 0+4 is absent, but 1+4=2+3 directly determines exponent 4.
        if k == 4:
            exponents.append(exponents[2]+exponents[3]-exponents[1])
        else:
            exponents.append(values.pop())
    assert exponents == list(range(8))


def packing(offset, reverse):
    """Sign-equivalent weights have one key. The unit uses a common slot."""
    start = offset-(8 if reverse else 0)
    forward = set(range(start, start+16))-{0}
    backward = set(range(-2*offset-15, -2*offset+1))-{0}
    return len(forward | backward), len(forward & backward), len(backward)


def table_plan():
    for reverse, offset in ((False, -5), (True, -2)):
        # Every plan improving on 16 slots must include a unit in the forward range.
        best = min(packing(s, reverse) for s in range(-15, 9))
        assert best == packing(offset, reverse)
        weights, reused, inverse_count = best
        print("Reversed, shift, pairs, decoded, inverse nonunits", reverse, offset, *best)
        for wide in (1, 2):
            gain = 8*(2+wide)+(2-reused)*wide-(inverse_count-8)
            print("Wide price, gross saving", wide, gain)
    print("Packed additional bytes per field", (15+16-3)*4*(ORDER//4))


def torus_pair(weight, q):
    high = (R*weight+q//2)//q
    low = (R*R*weight+q//2)//q-R*high
    assert -R//2 <= low < R//2 and abs(high) < R//2
    return high, low


def from_pair(x, pair):
    high, low = pair
    return center(x*high+(x*low+R//2)//R, R)


def split(data, t, w, q, reverse, offset, table):
    left, right = data[:8], data[8:]
    orient = w
    if reverse:
        left, right = right, left
        orient = pow(w, -1, q)
    outputs = [[], []]
    for i, (a, b) in enumerate(zip(left, right, strict=True)):
        power = pow(t, i+offset, q)
        first, second = center(power, q), center(power*orient, q)
        for value in (first, second):
            table[abs(value)] = torus_pair(abs(value), q)
        x = from_pair(a, torus_pair(first, q))
        y = from_pair(b, torus_pair(second, q))
        assert x == encode(a, power, q) and y == encode(b, power*orient, q)
        for values, sign in zip(outputs, (1, -1), strict=True):
            word = (center(x+sign*y, R)*q+R//2)//R
            assert word == center(power*(a+sign*orient*b), q)
            values.append(word)
    return outputs


def dot(values, sign):
    result = [0]*8
    for i, j in combinations_with_replacement(range(8), 2):
        copy = 1 if i == j else 2
        term = values[i]*values[j]*copy
        result[(i+j) % 8] += term*(sign if i+j >= 8 else 1)
    return result


def finish(dot_value, q):
    correction = center(dot_value*(2-q), R)
    out, rem = divmod(dot_value-q*correction, R)
    assert not rem and abs(out) < R//2
    return out


def price_and_range(q):
    h = q//2
    bound = 16*h*h
    assert bound+(R//2)*q < 1 << 63
    high = (bound+(R//2)*q)//R
    pad = max(q-R//4, 2*(R//4-q), (q+3)//4)
    assert high < R//2 and high*h <= R*pad and q+2*pad < R//2
    return bound, high, pad


def inverse(values, t, w, q, sign, reverse, offset=0):
    table = {}
    upper, lower = split(values, t, w, q, reverse, offset, table)
    seen = set(table)-{1}
    decoded = set()
    positive, negative = dot(upper, sign), dot(lower, -sign)
    bound, high, pad = price_and_range(q)
    result = []
    for j in range(16):
        i = j % 8
        total = positive[i]+negative[i]
        raw = total if j < 8 else 2*positive[i]-total
        assert abs(raw) <= bound
        y = finish(raw, q)
        assert abs(y) <= high
        gain = center(pow(t, -i-2*offset, q)*(1 if j < 8 else pow(w, -1, q)), q)
        if abs(gain) == 1:
            y *= gain
            word = y-q*(y >> 30)
        else:
            seen.add(abs(gain))
            if abs(gain) in table:
                decoded.add(abs(gain))
                quotient = table[abs(gain)][0]*(1 if gain > 0 else -1)
                recovered = (quotient*q+R//2)//R
                assert recovered == gain
            else:
                recovered = gain
                quotient = (R*gain+q//2)//q
            assert quotient == (R*gain+q//2)//q
            word = y*recovered-q*(y*quotient//R)
        assert -pad <= word <= q+pad
        result.append(word % q)
    assert (len(seen), len(decoded)) == packing(offset, reverse)[:2]
    return result


def audit():
    rng = Random(202612230681)
    form_covers()
    check_scales()
    table_plan()
    limits, fields = [], []
    correct = wrong = 0
    for q in PRIMES:
        if (q-1) % (8*ORDER):
            continue
        fields.append(q)
        limits.append(price_and_range(q))
        a = next(x for x in range(2, 128) if pow(x, q//2, q) == q-1)
        g = pow(a, (q-1)//ORDER, q)
        assert pow(g, ORDER//2, q) == q-1
        for e in (1, 3, 5, 7, ORDER-1, ORDER-3, 2*rng.randrange(ORDER//2)+1):
            w = pow(g, e, q)
            for sign in (1, -1):
                t = sign*w % q
                for _ in range(3):
                    t = root(t, q)
                assert pow(t, 8, q) == (sign*w) % q
                # Every nontrivial input weight t^i is distinct up to sign.
                for reverse in (False, True):
                    powers = list(range(8))+list(range(-8, 0) if reverse else range(8, 16))
                    assert len({abs(center(pow(t, i, q), q)) for i in powers}) == 16
                    gain = 2*pow(R, -1, q)*(pow(w, -2, q) if reverse else 1)
                    for offset in (0, -2 if reverse else -5):
                        vectors = [[x, y]*8 for x, y in product((-R//2, R//2-1), repeat=2)]
                        vectors += [[x]*8+[y]*8 for x, y in product((-R//2, R//2-1), repeat=2)]
                        vectors.extend([[0]*16, [rng.randrange(-R//2, R//2) for _ in range(16)]])
                        for values in vectors:
                            expected = [x*gain % q for x in direct(values, w, q)]
                            assert inverse(values, t, w, q, sign, reverse, offset) == expected
                            correct += 1
                        assert inverse(values, t, w, q, -sign, reverse, offset) != expected
                        wrong += 1
    assert len(fields) == 7
    print("Fields", fields)
    print("Max joined dot, signed finish and inverse pad", *map(max, zip(*limits)))
    print("Square checks and sign faults", correct, wrong)
    print("Gross arithmetic savings at both prices", *(8*(2+w)+2*w-7 for w in (1, 2)))
    # The compressed B bank spends three words per deep selector, plus a common unit.
    print("Additional literal bank bytes per field", (2*15+2*15-3)*4*(ORDER//4))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    audit()
