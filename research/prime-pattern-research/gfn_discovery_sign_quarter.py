"""Check an exact rotation filter with a guarded low-word projection."""

from collections import Counter
from hashlib import sha256
from random import Random
from struct import pack
import sys

from flint import fmpz
import gmpy2 as mp
import numpy as np

import gfn_group_seeds as grouped
from gfn_discovery_sign_price import POWER, RADIX, START, STEP, STOP, gate


E = POWER//4
LOW = (1 << 12)-1
FIELD = 1 << 20
WORD = (1 << 32)-1
ARCHIVE = (527523052675081, 27554068160954385, 702656393867886616,
           1026967081730065, 47858153398632466, 307390663561289787)


def schedule(q, i, mode):
    """Choose the dyadic scale and optional single-shift correction without keys."""
    options = []
    for s in range(1 if mode == 0 else 13):
        a = (i << (64-s)) % q
        remainder = (a*FIELD+q//2) % q-q//2
        options.append((abs(remainder << 12), s, 0, 0, remainder << 12))
        if mode == 2:
            sign = 1 if remainder >= 0 else -1
            for h in range(1, 13):
                delta = (remainder << 12)-sign*(q << (12-h))
                options.append((abs(delta), s, h, sign, delta))
    error, s, h, sign, delta = min(options)
    weight = i*pow(1 << s, -1, q) % q
    coefficients = []
    for j, bits in enumerate((64, 64, 32)):
        a = (weight << (32*j)) % q
        unit = 1 << (bits-12)
        coefficient = (a*unit+q//2)//q-a*unit
        coefficients.append(coefficient % (1 << bits))
    bound = -(-(((q-1) >> 64)*error)//(q << 12))
    bottom = 2+(bound if delta < 0 else 0)
    top = FIELD-2-(bound if delta > 0 else 0)
    assert 0 < bottom < top < FIELD
    return s, h, sign, coefficients, bottom, top


def orbit_tag(a, b, bits=12):
    """Exactly one quarter-turn has both low words even."""
    modulus = (1 << (bits-1))-1
    x = np.where(a & 1, -(a >> 1), a >> 1) & modulus
    y = np.where(b & 1, -(b >> 1), b >> 1) & modulus
    return np.where((a ^ b) & 1, (x << (bits-1)) | y, (y << (bits-1)) | x)


def project(values, q, i, plan):
    s, h, sign, coefficients, bottom, top = plan
    words = np.array([v & WORD for v in values], dtype=np.uint64)
    middle = np.array([(v >> 32) & WORD for v in values], dtype=np.uint64)
    high = np.array([v >> 64 for v in values], dtype=np.uint64)
    c0, c1, c2 = coefficients
    first = ((words+(1 << s)-1) >> s) & LOW
    packed = ((c0*words+c1*middle) >> 32)+c2*high
    if sign == 1:
        packed += high >> h
    elif sign == -1:
        packed -= high >> h
    fraction = packed & (FIELD-1)
    ambiguous = (fraction < bottom) | (fraction >= top)
    second = (-(packed >> 20)) & LOW
    guessed = second.copy()
    for j in np.flatnonzero(ambiguous):
        value = values[j]*i % q
        second[j] = ((value+(1 << s)-1) >> s) & LOW
    return orbit_tag(first, second), ambiguous, guessed, first, second


def verify(values, q, i, plan):
    tags, ambiguous, guessed, first, second = project(values, q, i, plan)
    scale = pow(1 << plan[0], -1, q)
    a = np.array([v*scale % q & LOW for v in values], dtype=np.uint64)
    factor = i*scale % q
    b = np.array([v*factor % q & LOW for v in values], dtype=np.uint64)
    assert np.array_equal(first, a) and np.array_equal(second, b)
    expected = np.zeros_like(a)
    count = np.zeros_like(a)
    for _ in range(4):
        even = (a | b) & 1 == 0
        expected[even] = (a[even] >> 1) | ((b[even] >> 1) << 11)
        count += even
        a, b = b, (1-a) & LOW
    assert (count == 1).all() and np.array_equal(tags, expected)
    wrong = guessed != second
    assert not (wrong & ~ambiguous).any()
    return tags, ambiguous, wrong


def roots(k):
    passed, root, last, _ = gate(k)
    assert passed and fmpz(1+STEP*k).is_prime()
    if last < 2:
        return None
    q = 1+STEP*k
    w = pow(2, -(k << (last-2)), q)
    i = root*pow(RADIX, -1, q) % q
    assert w*w % q == i and i*i % q == q-1
    return w, i


def fresh(seed=2026122101138):
    rng = Random(seed)
    chosen = []
    while len(chosen) < 64:
        k = rng.randrange(START, STOP)
        if fmpz(1+k*STEP).is_prime() and k not in chosen:
            chosen.append(k)
    print("Fresh k SHA256", sha256(pack("<64Q", *chosen)).hexdigest())
    return chosen


def check_plants(k, q, w, i, plan, y, right_key):
    base = next(a for a in range(2, 512) if pow(a, k*POWER, q) == q-1)
    z = pow(base, k, q)
    inverse = pow(16*y, -1, q)
    x = [pow(z, h, q)*inverse % q for h in (1, 3, 5, 7)]+[inverse]
    keys = [pow(v, E, q)*RADIX % q for v in x]
    assert set(keys[:4]) == {right_key*pow(i, j, q) % q for j in range(4)}
    tags = verify(keys+[right_key], q, i, plan)[0].tolist()
    assert len(set(tags[:4]+tags[-1:])) == 1
    tags[4] = tags[5]

    def confirm(a, _):
        return pow(16*y*x[a], POWER, q) == q-1

    hits, count, checks, _ = grouped.walk(tags[:5], tags[5:], confirm, 10)
    assert set(hits) == {(j, 0) for j in range(4)} and (count, checks) == (4, 5)
    edges = [a*(1 << plan[0])*pow(i, -1, q) % q for a in (1, 2, 4095, q-1, q-2)]
    assert verify(edges, q, i, plan)[1].all()


def panel(positions, x, y):
    total = Counter()
    corrections = [0]*3
    shifts = Counter()
    for k in positions:
        pair = roots(k)
        if pair is None:
            total["fallback joins"] += 1
            continue
        q = 1+STEP*k
        w, i = pair
        total["joins"] += 1
        powers = [int(mp.powmod(v, E, q))*RADIX % q for v in x]
        powers += [int(mp.powmod(16*v, -E, q))*w*RADIX % q for v in y]
        old = [pow(v, POWER, q)*RADIX % q for v in x]
        old += [-pow(16*v, -POWER, q)*RADIX % q for v in y]
        inverse = pow(RADIX**3, -1, q)
        assert all(pow(v, 4, q)*inverse % q == u for v, u in zip(powers, old))
        for mode in (0, 1):
            plan = schedule(q, i, mode)
            _, uncertain, _ = verify(powers, q, i, plan)
            corrections[mode] += int(uncertain.sum())
        plan = schedule(q, i, 2)
        shifts[plan[0]] += 1
        turned = [v*i % q for v in powers]
        orbit = powers+turned+[q-v for v in powers]+[q-v for v in turned]
        tags, uncertain, wrong = verify(orbit, q, i, plan)
        assert (tags.reshape(4, -1) == tags[:4800]).all()
        corrections[2] += int(uncertain[:4800].sum())
        total["wrong unguarded"] += int(wrong[:4800].sum())
        if total["joins"] == 1:
            check_plants(k, q, w, i, plan, y[0], powers[2400])
            bad = int(np.flatnonzero(wrong)[0]) if wrong.any() else None
            if bad is not None:
                print("Unguarded failure k, z, i, s", k, orbit[bad], i, plan[0])

        def confirm(a, b):
            return pow(16*x[a]*y[b], POWER, q) == q-1

        expected = None
        for name, words in (("full", grouped.tags(k, old)), ("quarter", tags[:4800].tolist())):
            hits, count, checks, walked = grouped.walk(words[:2400], words[2400:], confirm, 512)
            assert hits is not None
            if expected is None:
                expected = set(hits)
            assert set(hits) == expected
            total[name+" false"] += checks-count
            total[name+" hits"] += count
            total[name+" links"] += walked
    t = total["joins"]
    print("Results", dict(total), "shifts", sorted(shifts.items()))
    print("Exact corrections", corrections, [round(c/(4800*t), 8) for c in corrections])
    assert total["wrong unguarded"] > 0
    saved = 782*18-(2*18+2*21)-2*4800
    margin = t*saved-21*corrections[2]-24*21*(total["quarter false"]-total["full false"])
    print("Net integer products per recovered position, per key", margin/t, margin/(4800*t))
    if len(positions) == 64:
        print("Combined guard, tag, count gates", corrections[2]*100 < 4800*t,
              total["quarter false"] < 2*t, margin > 0)


def prefix_coefficients(q, i):
    """Use the three Montgomery cancellation limbs plus one more 29-bit shift."""
    z = i*RADIX % q
    t = -z*pow(q, -1, RADIX) % RADIX
    assert z+t*q == i*RADIX
    prefix = (t << 29)+(z << 29)//q
    assert prefix == (i << 116)//q

    def rounded(bits):
        return (prefix+(1 << (115-bits))) >> (116-bits)

    choices = []
    for s in range(10):
        upper = rounded(81-s)
        residual = min((1 << 31)-1, rounded(113-s)-(upper << 32))
        assert -(1 << 31) <= residual < 1 << 31
        delta = residual
        shifts = []
        for _ in range(2):
            sign = 1 if delta >= 0 else -1
            h = min(range(1, 17), key=lambda b: abs(abs(delta)-(1 << (32-b))))
            if abs(delta) <= abs(abs(delta)-(1 << (32-h))):
                break
            shifts.append((sign, h))
            delta -= sign << (32-h)
        choices.append((abs(delta), s, shifts, residual, delta))
    _, s, shifts, residual, delta = min(choices)
    a = (rounded(49-s)-(i << (49-s))) % (1 << 64)
    b = rounded(81-s) % (1 << 64)
    c = rounded(81-s) % (1 << 32)
    d = i*pow(1 << s, -1, q) % q
    for j, bits, expected in ((0, 64, a), (1, 64, b), (2, 32, c)):
        number = (d << (32*j)) % q
        scale = 1 << (bits-15)
        exact = (number*scale+q//2)//q-number*scale
        assert exact % (1 << bits) == expected
    top = (q-1) >> 64
    lo = 3+((top*max(0, 1-delta)+WORD) >> 32)
    hi = (1 << 17)-3-((top*max(0, 1+delta)+WORD) >> 32)
    return s, a, b, c, residual, shifts, lo, hi


def wide_project(values, q, i):
    s, a, b, c, residual, shifts, lo, hi = prefix_coefficients(q, i)
    low = np.array([v & WORD for v in values], dtype=np.uint64)
    mid = np.array([(v >> 32) & WORD for v in values], dtype=np.uint64)
    high = np.array([v >> 64 for v in values], dtype=np.int64)
    base = ((a*low+b*mid) >> 32).astype(np.int64)+c*high
    projected = base.copy()
    for sign, h in shifts:
        projected += sign*(high >> h)
    fraction = projected & ((1 << 17)-1)
    uncertain = (fraction < lo) | (fraction >= hi)
    projected[uncertain] = base[uncertain]+((residual*high[uncertain]) >> 32)
    fraction = projected & ((1 << 17)-1)
    exact = uncertain & ((fraction < 3) | (fraction >= (1 << 17)-3))
    x = (((low+(1 << s)-1) >> s) & 32767).astype(np.int64)
    y = (-(projected >> 17)) & 32767
    for j in np.flatnonzero(exact):
        y[j] = ((values[j]*i % q+(1 << s)-1) >> s) & 32767
    inverse = pow(1 << s, -1, q)
    factor = inverse*i % q
    assert x.tolist() == [v*inverse % q & 32767 for v in values]
    assert y.tolist() == [v*factor % q & 32767 for v in values]
    tags = orbit_tag(x, y, 15)
    assert np.array_equal(tags, orbit_tag(y, (1-x) & 32767, 15))
    return tags, uncertain, exact


def warp_panel(positions, x, y, wide):
    total = Counter()
    for k in positions:
        w, i = roots(k)
        q = 1+k*STEP
        values = [int(mp.powmod(v, E, q))*RADIX % q for v in x]
        values += [int(mp.powmod(16*v, -E, q))*w*RADIX % q for v in y]
        if wide:
            tags, uncertain, exact = wide_project(values, q, i)
        else:
            tags, exact, _, _, _ = project(values, q, i, schedule(q, i, 2))
            uncertain = np.zeros_like(exact)
        for label, mask in (("refine", uncertain), ("exact", exact)):
            total[label+" entries"] += int(mask.sum())
            total[label+" warps"] += int(mask.reshape(-1, 32).any(axis=1).sum())
        false_warps = set()

        def confirm(a, b):
            hit = pow(16*x[a]*y[b], POWER, q) == q-1
            if not hit:
                false_warps.add(b//32)
            return hit

        _, count, checks, walked = grouped.walk(tags[:2400].tolist(), tags[2400:].tolist(),
                                                confirm, 512)
        total["hits"] += count
        total["false"] += checks-count
        total["false warps"] += len(false_warps)
        total["links"] += walked
    n = len(positions)
    margin = n*(26*18-2*18-2*21-2*150)-total["refine warps"]-21*total["exact warps"]
    print("Wide, issue counts, conservative, optimistic", wide, dict(total),
          (margin-504*total["false"])/n, (margin-504*total["false warps"])/n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable projection checks")
    left, right = grouped.trial.axes()
    if sys.argv[1:] == ["--wide"]:
        warp_panel(fresh(), left[0], right[0], False)
        warp_panel(fresh(2026122101139), left[0], right[0], True)
    else:
        panel(ARCHIVE, left[0], right[0])
        panel(fresh(), left[0], right[0])
