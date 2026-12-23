"""Exact 32-bit column bounds and a signed, pruned, full-key replay."""

from collections import Counter
from hashlib import sha256
from math import gcd, prod
from random import Random

from flint import fmpz

from gfn_axis_pruning import plan
from gfn_five_sums import ENDPOINTS
from gfn_group_seeds import POWER, RADIX, trial
from gfn_strided_mask import ALL, STEP


BASE = 1 << 18
WORD = (1 << 32)-1
SCALE = 1 << 104
DROP = SCALE//RADIX
RAW = ("23ecf6eaf51b396b2148e5545bb3d4e7d89f8ce47a3db21e939c4552b0da9303",
       "6da3363a91246ae1aa21eb45c96fab55de7b046dfd4f0276f0e230739f2a5706")
POWERED = ("7a9143c2410cd284f4364d9ce84b9b14a05618e922de5f4097fc1d65755e65ad",
           "daa23243e3c565f56f001d0aa072b95a11b7ecbd19965e79158b717af62ec85e")


def unsigned_control(groups):
    """Try the earlier five unsigned columns without changing the contiguous groups."""
    failures = []
    for ps in groups:
        recip = [((1 << 99)+p//2)//p for p in ps]
        # The extremum is a realizable choice of digits modulo the group product.
        worst = max(sum((p-1)*((d >> shift) % BASE) for p, d in zip(ps, recip))
                    for shift in (0, 18, 36, 54))
        failures.append(worst)
    assert [v > WORD for v in failures] == [False]*4+[True]*4
    print("Unsigned low bounds before carries", failures)
    # A real Euler pass with overflow in the fourth low column, even before carry.
    ps = groups[-1]
    k = (1 << 48)+104
    q = k*STEP+1
    assert gcd(q, ALL) == 1 and pow(2, k << 23, q) == 1 and fmpz(q).is_prime()
    product = 16*prod(ps)
    digits = [pow(q*(product//p), -1, p) for p in ps]
    recip = [((1 << 99)+p//2)//p for p in ps]
    sums = [sum(g*((d >> shift) % BASE) for g, d in zip(digits, recip))
            for shift in (0, 18, 36, 54)]
    assert sums == [4136838279, 2863442800, 3927412275, 4323518750]
    print("Overflow control k, four sums", k, sums)


def prepare(ps, marked):
    """Return the group product including its scale, low offsets and five coefficients."""
    product = prod(ps)
    modulus = 16*product if marked else product
    constant = DROP-1
    if marked:
        constant += pow(product, -1, 16)*(SCALE//16)
    reciprocal = [(SCALE+p-1)//p for p in ps]
    minima, columns, spans = [], [], []
    for j in range(4):
        column = [(d+BASE//2) % BASE-BASE//2 for d in reciprocal]
        reciprocal = [(d-c)//BASE for c, d in zip(column, reciprocal)]
        minimum = sum(min(c, 0)*(p-1) for c, p in zip(column, ps))
        minima.append(minimum)
        constant += minimum << (18*j)
        columns.append([c & WORD for c in column])
        spans.append(sum(abs(c)*(p-1) for c, p in zip(column, ps)))
    assert max(reciprocal) <= WORD and min(reciprocal) >= 0
    columns.append(reciprocal)
    constant %= SCALE
    offsets = []
    carry = peak = 0
    for minimum, span in zip(minima, spans):
        digit = constant % BASE
        offsets.append((digit-minimum) & WORD)
        upper = digit+span+carry
        peak = max(upper, peak)
        assert upper <= WORD
        carry, constant = upper >> 18, constant >> 18
    offsets.append(constant)
    # (R/P)/q is below 2^-165 in these groups.
    assert product.bit_length() >= 181
    assert sum(p-1 for p in ps) <= 45770 and 100*45770 < 35*DROP
    return modulus, columns, offsets, peak


def recovered(q, ps, spec):
    modulus, columns, offsets, _ = spec
    digits = [pow(q*(modulus//p), -1, p) for p in ps]
    packed = carry = 0
    for j, (column, offset) in enumerate(zip(columns, offsets, strict=True)):
        value = (offset+carry) & WORD
        for c, g in zip(column, digits, strict=True):
            value = (value+c*g) & WORD
        packed |= (value if j == 4 else value % BASE) << (18*j)
        carry = value >> 18
    h = packed >> 17
    k = (q-1) >> 24
    x = (h+(((k*h) & ((1 << 63)-1)) << 24)) % RADIX
    scale = pow(prod(ps), -1, 16)*(SCALE//16) if modulus % 16 == 0 else 0
    whole = scale+sum(g*((SCALE+p-1)//p) for p, g in zip(ps, digits))
    assert x == (q*((whole+DROP-1)//DROP)) % RADIX
    assert 0 < 100*x < 135*q and x*modulus % q == RADIX % q
    return x


def ladder(x, q, reducer):
    assert x*x < q*RADIX
    for _ in range(23):
        square = x*x
        x = (square+((square*reducer) % RADIX)*q) >> 87
        assert 0 < x < 2*q
    return x % q


def expand(ps, root, forward, scale, q, inverse, costs):
    """Only store real subtrees. Forward any unary parent without a multiply."""
    nodes = {32+i: forward[p] for i, p in enumerate(ps)}
    for i in range(31, 1, -1):
        if 2*i in nodes:
            nodes[i] = nodes[2*i]
            if 2*i+1 in nodes:
                nodes[i] = nodes[i]*nodes[2*i+1] % q
                costs["ascent"] += 1

    def descend(i, lo, length, value, marked):
        if ps[lo] > 478 and not marked:
            value = value*scale % q
            costs["subtree marks"] += 1
            marked = True
        if i >= 32:
            p = ps[lo]
            assert marked == (p > 478)
            inverse[-p if marked else p] = value
            return
        a, b = 2*i, 2*i+1
        if b in nodes:
            costs["descent"] += 2
            descend(a, lo, length//2, value*nodes[b] % q, marked)
            descend(b, lo+length//2, length//2, value*nodes[a] % q, marked)
        else:
            descend(a, lo, length//2, value, marked)

    descend(1, 0, 32, root, ps[0] > 478)


def keys(axis, graph, cache, q, reverse):
    seeds, nodes, outputs = graph
    assert set(seeds) == set(cache)
    for a, b in nodes:
        cache[a*b] = cache[a]*cache[b] % q
    for v, terms in zip(axis[0], outputs, strict=True):
        key = prod(cache[t] for t in terms) % q
        if reverse:
            key = q-key
            expected = -pow(16*v, -POWER, q) % q
        else:
            expected = pow(v, POWER, q)
        assert key == expected
    return len(nodes)+sum(len(row)-1 for row in outputs)


def positions():
    rng = Random(20261221546)
    result = list(ENDPOINTS)
    for bits in range(73, 85):
        while True:
            k = rng.randrange(1 << (bits-25), 1 << (bits-24))
            if gcd(k*STEP+1, ALL) == 1:
                result.append(k)
                break
    assert len(set(result)) == 18
    return result


def study():
    left, right = trial.axes()
    first, second = plan(left, False), plan(right, True)
    shared = sorted(set(first[0])-{2})
    private = sorted({abs(p) for p in second[0]}-set(first[0]))
    groups = [shared[i:i+32] for i in range(0, len(shared), 32)]
    unsigned_control(groups)
    former = [prepare(ps, False) for ps in groups]
    new = [prepare(ps, ps[0] > 478) for ps in groups]
    print("Low column maxima", [s[-1] for s in new])
    print("Largest sum of p-1", max(sum(p-1 for p in ps) for ps in groups))
    raw, powered = [sha256(), sha256()], [sha256(), sha256()]
    starts = positions()
    ratios = []
    primes = 0
    for k in starts:
        q = STEP*k+1
        primes += int(fmpz(q).is_prime())
        red = pow(-q, -1, RADIX)
        unscale = pow(RADIX, -1, q)
        forward = {p: pow(p, POWER, q) for p in first[0]}
        inverse = {2: pow(2, -POWER, q)}
        scale = inverse[2]**4 % q
        costs = Counter(forward=255+254*20+17, roots=(8+50)*23+17, scale=2)
        for ps, old, revised in zip(groups, former, new, strict=True):
            for mode, info in enumerate((old, revised)):
                x = recovered(q, ps, info)
                z = ladder(x, q, red)
                assert z == pow(info[0], -POWER, q)*RADIX % q
                if k in ENDPOINTS:
                    raw[mode].update(x.to_bytes(12, "little"))
                    powered[mode].update(z.to_bytes(12, "little"))
            ratios.append(x/q)
            expand(ps, z*unscale % q, forward, scale, q, inverse, costs)
        for p in private:
            t = -(RADIX//16)*pow(q, -1, p) % p
            x, r = divmod(RADIX//16+q*t, p)
            assert r == 0 and (16*p*x-RADIX) % q == 0
            inverse[-p] = ladder(x, q, red)*unscale % q
        for p in second[0]:
            if p not in inverse:
                assert p < 0 and -p <= 478
                inverse[p] = scale*inverse[-p] % q
                costs["small marks"] += 1
            assert inverse[p] == pow(-16*p if p < 0 else p, -POWER, q)
        costs["assembly"] = keys(left, first, forward, q, False)+keys(right, second, inverse, q, True)
        assert costs["ascent"] == 238 and costs["descent"] == 492
        assert costs["subtree marks"] == 3 and costs["small marks"] == 17
        assert costs.total() == 13246
    assert tuple(item.hexdigest() for item in raw) == RAW
    assert tuple(item.hexdigest() for item in powered) == POWERED
    print("Positions, primes, keys", starts, primes, 4800*len(starts))
    print("Revised seeds, above q, largest ratio", len(ratios), sum(x >= 1 for x in ratios), max(ratios))
    print("Operation counts", costs, costs.total())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact checks")
    study()
