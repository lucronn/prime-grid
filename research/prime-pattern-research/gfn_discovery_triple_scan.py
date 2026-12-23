"""One weighted verification scan across three adjacent mixed spans."""

from collections import Counter
from hashlib import sha256
from math import gcd
from random import Random

import gmpy2 as mp

from gfn_discovery_pair_check import (
    FIRST, HEAD, INSIDE, LIMIT, LINK, MIXED, N, PREFIX, RUN, SHIFT, SPAN,
    Witness, component_orders, joint, plan, rhs_cost, scan as pair_scan,
)
from gfn_discovery_triple_recovery import Seen, triple


def cache(value, width, modulus):
    """Build value^(2^width-1) by doubling the run length and appending ones."""
    result = value
    length = 1
    products = 0
    for digit in bin(width)[3:]:
        result = pow(result, 1 << length, modulus)*result % modulus
        length *= 2
        products += 1
        if digit == "1":
            result = result*result*value % modulus
            length += 1
            products += 1
    assert length == width
    return result, length-1, products


def scan(left, middle, right, modulus):
    """Return the triple RHS and its square and general product counts."""
    if left.end != middle.seed or middle.end != right.seed:
        raise ValueError("mismatched adjacent checkpoints")
    if not all(0 <= row.correction <= LIMIT for row in (left, middle, right)):
        raise ValueError("out-of-range span correction")
    correction = left.correction+middle.correction+right.correction
    acc = left.acc*middle.acc % modulus*right.acc % modulus
    bridge = left.end*middle.end % modulus
    factors = {SHIFT: [left.seed]}
    squares, products = 0, 3
    # The paired scan caps its correction at twice LIMIT. Here we need three.
    for value, width, start, stop in ((acc, RUN, 1, MIXED), (bridge, LINK, 0, SHIFT)):
        cached, s, p = cache(value, width, modulus)
        squares += s
        products += p
        while stop-start >= width:
            stop -= width
            factors.setdefault(stop, []).append(cached)
        for bit in range(start, stop):
            factors.setdefault(bit, []).append(value)

    result = None
    top = max(SHIFT, correction.bit_length()-1)
    for bit in range(top, -1, -1):
        triple = (correction >> bit) & 1
        if bit < top:
            result = result*result*(3 if triple else 1) % modulus
            squares += 1
        elif triple:
            result = 3 % modulus
        for factor in factors.get(bit, ()):
            if result is None:
                result = factor
            else:
                result = result*factor % modulus
                products += 1
    return result, squares, products


def reference(left, middle, right, modulus):
    """Direct powers, with each sample and correction kept separate."""
    value = 1
    for i, row in enumerate((left, middle, right)):
        value *= pow(row.seed, (1 << SHIFT)-int(i != 0), modulus)
        value *= pow(row.acc, (1 << MIXED)-2, modulus)
        value *= pow(3, row.correction, modulus)
        value %= modulus
    return value


def max_cost():
    old = rhs_cost(MIXED, 1, SHIFT, LIMIT, True)
    assert old == (2295, 42)
    # A leading correction bit takes the initial copy position. All other
    # factors cost a product, and each lower bit costs a fused square.
    top = (3*LIMIT).bit_length()-1
    assert top == 2246 > SHIFT
    squares = top+RUN-1+LINK-1
    products = 3+1
    for length, width in ((MIXED-1, RUN), (SHIFT, LINK)):
        copies, tail = divmod(length, width)
        products += copies+tail+width.bit_length()+width.bit_count()-2
    peak = squares, products
    w = Witness(7, 7, 9, LIMIT)
    assert scan(w, w, w, 1009)[1:] == peak == (2360, 89)
    return old, peak


def physical():
    rng = Random(20261222981)
    old, peak = max_cost()
    probes = paired = 0
    for modulus in (8, 25, 35, 1009, 1009*1013, 1_000_000_007):
        for corrections in ((0, 0, 0), (1, 2, 3), (1 << SHIFT, 0, 0),
                            (LIMIT, LIMIT, 0), (LIMIT, LIMIT, 1), (LIMIT, LIMIT, LIMIT),
                            tuple(rng.randrange(LIMIT) for _ in range(3))):
            for a, b in ((0, 1), (5, 0), (5, 5), (rng.randrange(modulus), rng.randrange(modulus))):
                seeds = (rng.randrange(modulus), a, b, rng.randrange(modulus))
                rows = [Witness(seeds[i], seeds[i+1], rng.randrange(modulus), c)
                        for i, c in enumerate(corrections)]
                value, squares, products = scan(*rows, modulus)
                assert value == reference(*rows, modulus)
                assert squares <= peak[0] and products <= peak[1]
                probes += 1
                if sum(corrections) <= 2*LIMIT:
                    # Collapse the three witnesses into the two algebraic inputs
                    # of the existing scan wherever its correction bound allows.
                    link = a*b % modulus
                    first = min(sum(corrections), LIMIT)
                    left = Witness(seeds[0], link, rows[0].acc*rows[1].acc % modulus, first)
                    right = Witness(link, seeds[-1], rows[2].acc, sum(corrections)-first)
                    assert pair_scan(left, right, modulus) == (value, squares, products-2)
                    paired += 1
    for i in (1, 2):
        broken = rows.copy()
        broken[i] = Witness(rows[i].seed+1, rows[i].end, rows[i].acc, rows[i].correction)
        try:
            scan(*broken, modulus)
        except ValueError:
            continue
        raise AssertionError("accepted a changed shared checkpoint")
    print("Physical probes, pair replays, old per span, new per triple", probes, paired, old, peak)


def paths(modulus, chunks, states, faults=0):
    """Enumerate arbitrary observed outputs up to two changed transitions."""
    j = len(states)-1
    if j == len(chunks):
        yield states, faults
        return
    exact = pow(states[-1], (4, 8)[j % 2], modulus)*pow(3, chunks[j], modulus) % modulus
    yield from paths(modulus, chunks, states+(exact,), faults)
    if faults < 2:
        for bad in range(modulus):
            if bad != exact:
                yield from paths(modulus, chunks, states+(bad,), faults+1)


def equations(states, chunks, m):
    """One interior per span. Widths two and three give Q=6 and H=8."""
    seed, x, a, y, b, z, end = states
    local = []
    correction = 0
    for i in range(0, 6, 2):
        u, v = chunks[i:i+2]
        correction += 2*u+v
        local.append(states[i+2] == states[i]**4*states[i+1]**7*3**(u+v) % m)
    grouped = end == seed**8*(x*y*z)**6*(a*b)**7*3**correction % m
    return local, grouped


def tiny():
    chunks = (1, 5, 2, 3, 3, 0)
    counts = Counter()
    for m in (4, 5, 7, 8, 10, 14, 25):
        components = component_orders(m)
        for seed in range(m):
            for states, changed in paths(m, chunks, (seed,)):
                counts["paths"] += 1
                local, grouped = equations(states, chunks, m)
                if not changed:
                    clean = states
                    assert all(local) and grouped
                # Each violated comparison requires its own additional fault.
                checks = local.count(False)+int(not grouped)
                if 0 in states[2::2]:
                    counts["nonzero guard"] += checks == 0
                    continue
                if changed+checks > 2:
                    continue
                counts["normal accepts"] += 1
                for component in components:
                    if gcd(states[-1], component) == 1:
                        assert all(gcd(x, component) == 1 for x in states)
                        assert all((states[i]-clean[i]) % component == 0 for i in (2, 4, 6))
                    else:
                        assert states[-1] % component == 0
                        counts["saturated components"] += 1
    assert all(counts.values())
    # Two bad outputs in any one span can defeat either check in isolation.
    traps = 0
    for span in range(3):
        for exponent in (6, 7):
            states = [1]*(1+2*span)
            states.extend((2, 2**exponent % 11))
            while len(states) < 7:
                states.append(pow(states[-1], 4, 11))
                states.append(pow(states[-1], 8, 11))
            local, grouped = equations(states, (0,)*6, 11)
            assert states[-1] != 1 and grouped == (exponent == 6)
            assert local[span] != grouped and local.count(False) == int(grouped)
            traps += 1
    print("Three-span scalar paths", dict(counts), "negative controls", traps)


def records_for(high, modulus, corrupt):
    """Double the last interior A sample, then force its endpoint to pass the local."""
    state = 3
    remaining = 3*SPAN
    records = []
    defects = 0
    for index in range(3):
        seed = state
        simple = weighted = 1
        c0 = c1 = 0
        for j in range(INSIDE+1):
            width = MIXED if j else FIRST
            remaining -= width
            word = int(high[remaining:remaining+width])
            state = pow(state, 1 << width, modulus)*pow(3, word, modulus) % modulus
            if corrupt and index == 0 and j == INSIDE-1:
                state = 2*state % modulus
                defects += 1
            c0 += word
            c1 = 2*c1+word
            if j < INSIDE:
                simple = simple*state % modulus
                weighted = weighted*weighted*state % modulus
        local = joint(simple, seed, 0, FIRST, MIXED, c0, modulus, True)
        if corrupt and not index:
            assert state != local
            state = local
            defects += 1
        assert local == state
        if not corrupt or index:
            assert joint(weighted, seed, 1, SHIFT, MIXED, c1, modulus, True) == state
        records.append(Witness(seed, state, weighted, c1))
    assert remaining == 0 and defects == 2*corrupt
    return records


def connected(clean, observed, modulus):
    """Resolve a staged triple using the real joint and individual comparisons."""
    retries = []
    diagnostics = []

    def original(i, start):
        row = observed[i]
        assert start == row.seed
        return Seen(start, row.end, True, False)

    def accepted(row):
        return joint(row.acc, row.seed, 1, SHIFT, MIXED, row.correction,
                     modulus, True) == row.end

    def diagnose(staged):
        diagnostics.append(len(staged))
        return tuple(accepted(row) for row in observed)

    def merged(a, b, c):
        assert [a.end, b.end, c.end] == [row.end for row in observed]
        return scan(*observed, modulus)[0] == c.end

    def fresh(i, start):
        retries.append(i)
        row = clean[i]
        assert row.seed == start
        return Seen(start, row.end, True, accepted(row))

    end = triple(3, original, merged, fresh, modulus=modulus, diagnose=diagnose)
    assert end == clean[-1].end
    assert diagnostics == ([3] if retries else [])
    return retries


def real_prefix():
    """Directed rounding of the known d=484 prefix, with small ring replay."""
    base = plan().radix
    assert base % 484 == 0
    bits = 1+3*SPAN
    heads = []
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=bits+160, round=direction):
            power = mp.mpfr(base)**N / (2*(base//484)**2*11**11)
            mantissa, exponent = power.as_mantissa_exp()
            assert mantissa.bit_length()+exponent == 332_504_891
            heads.append(mantissa >> (mantissa.bit_length()-bits))
    high, other = heads
    assert high == other and high.bit_length() == bits
    assert sha256(bin(int(high >> (bits-HEAD)))[2:].encode()).hexdigest() == PREFIX
    longest = 0
    for modulus in (1009, 10007, 1_000_000_007, 1009*1013):
        records = records_for(high, modulus, False)
        state = records[-1].end
        assert scan(*records, modulus)[0] == reference(*records, modulus) == state
        assert mp.powmod(3, high, modulus) == state
        assert not connected(records, records, modulus)
        damaged = records_for(high, modulus, True)
        retries = connected(records, damaged, modulus)
        assert retries == [0]+[i for i in (1, 2) if damaged[i].seed != records[i].seed]
        longest = max(longest, len(retries))
        print("Three real spans, modulus, terminal and repairs", modulus, state, retries)
    assert longest == 3


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable scan and fault checks")
    physical()
    tiny()
    real_prefix()
