"""Replay the square screen's packed descriptors against whole integer powers."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import replace
from hashlib import sha256
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from flint import fmpz

from gfn_family_square_check import N, eager_geometry
from gfn_family_square_schedule import make


MASK40 = "f2288d5cdcef42ce67fd417bab2c6c4366c8c3e717a31a633204c0380d32cf3e"
POPULATIONS = {105: 3_684_621, 116: 3_612_720}
R = 1 << 87
WORD4 = 1 << 128
STEP = 4*N


def retention(path, rows, columns, common):
    """Count each column from byte histograms in the independently ordered grid."""
    data = path.read_bytes()
    assert len(data) == 375*len(rows) and sha256(data).hexdigest() == MASK40
    for i, (_, _, _, owned) in enumerate(rows):
        assert not int.from_bytes(data[375*i:375*(i+1)], "little") & ~owned
    counts = []
    for byte in range(375):
        histogram = Counter(data[byte::375])
        for bit in range(8):
            counts.append(sum(n for v, n in histogram.items() if v & (1 << bit)))
    assert len(counts) == len(columns) and sum(counts) == 4_179_360

    ranking = []
    for prime in range(2, 2018):
        if common % prime == 0 or any(prime % j == 0 for j in range(2, isqrt(prime)+1)):
            continue
        support = [j for j, y in enumerate(columns) if y % prime == 0]
        if support:
            ranking.append((sum(counts[j] for j in support), prime))
    ranking.sort()
    assert len(ranking) == 299
    selections = {}
    for cuts, population in POPULATIONS.items():
        removed = prod(p for _, p in ranking[:cuts])
        keep = tuple(j for j, y in enumerate(columns) if gcd(removed, y) == 1)
        assert sum(counts[j] for j in keep) == population
        selections[cuts] = keep
        print("Cuts, columns, live cells", cuts, len(keep), population)
    return selections


def moduli(field):
    """Include both endpoints, nearby certified primes and nonunit operands."""
    low = (1 << 39)+1
    high = (1 << 84)-STEP+1
    divisor = 5*7*11*field
    composite = high - STEP*(high*pow(STEP, -1, divisor) % divisor)
    assert composite.bit_length() == 84 and composite % divisor == 0
    cases = {low, (1 << 83)+1, high, composite}
    for start, step in ((low, STEP), ((1 << 70)+1, STEP), (high, -STEP)):
        cases.add(next(q for q in range(start, start+4096*step, step) if fmpz(q).is_prime()))
    assert all((r-1) % STEP == 0 and low <= r <= high for r in cases)
    print("Modulus, bits, prime", [(r, r.bit_length(), bool(fmpz(r).is_prime()))
                                   for r in sorted(cases)])
    return sorted(cases)


def replay(plan, r):
    """Use exact 87-bit Montgomery reduction and simultaneous level commits."""
    assert 0 < plan.slots <= 1024
    assert 2675+2048+4+3*plan.slots+len(plan.transforms) <= 8192
    inverse = pow(r, -1, WORD4)
    scale = R*R % r

    def reduce(product):
        assert 0 <= product < r*R
        correction = (-product*inverse) % R
        v = (product + correction*r) >> 87
        assert 0 <= v < 2*r
        return v

    slots = {}
    for base, outputs in plan.seeds:
        assert 0 < base < R and outputs
        value = reduce(base*scale) % r
        previous = 0
        for count, slot in sorted(outputs):
            assert previous <= count <= 21 and 0 <= slot < plan.slots and slot not in slots
            for _ in range(previous, count):
                value = reduce(value*value)
            # Store a canonical copy without altering the rest of the ladder.
            slots[slot] = value % r
            previous = count

    for level in plan.levels:
        reads = set()
        writes = {}
        for code in level:
            assert 0 <= code < 1 << 32
            a, b, dest = code & 1023, (code >> 10) & 1023, code >> 20
            assert dest < plan.slots and dest not in writes
            reads.update((a, b))
            writes[dest] = reduce(slots[a]*slots[b]) % r
        assert reads.isdisjoint(writes)
        slots.update(writes)

    # The device consumes y/r modulo 2^128. Recover y from all four words
    # before the terminal Montgomery multiplication, including at composite r.
    assert len(set(plan.raw + plan.transforms)) == len(plan.raw)+len(plan.transforms)
    before = [slots[s] for s in plan.transforms]
    high_words = []
    for slot in plan.transforms:
        transformed = slots[slot]*inverse % WORD4
        high, slots[slot] = divmod(transformed, 1 << 96)
        high_words.append(high)
    recovered = [((high << 96 | slots[slot])*r) % WORD4
                 for high, slot in zip(high_words, plan.transforms, strict=True)]
    assert recovered == before
    raw = [slots[s] for s in plan.raw]
    values = []
    for i, j in plan.terms:
        assert 0 <= i < len(raw) and 0 <= j < len(recovered)
        values.append(reduce(raw[i]*recovered[j]) % r)
    return values


def check(path):
    rows, columns = eager_geometry()
    fields = [p for p in range(1_103_626_241, 810_024_960, -(N//4))
              if fmpz(p).is_prime()][6:]
    assert len(fields) == 58
    # The lcm of the row values is M*P^2. This constructs the whole
    # complement directly, without using any omission tree or row factors.
    field_square = prod(fields)**2
    row_lcm = lcm(*(x for x, _, _, _ in rows))
    common, remainder = divmod(row_lcm, field_square)
    assert not remainder and common == 1_853_301_049_600
    scale = row_lcm*field_square
    left = [scale//x for x, _, _, _ in rows]
    selections = retention(path, rows, columns, common)
    plans = {}
    for cuts, keep in selections.items():
        for grouped in (False, True):
            for synthetic in (False, True):
                plan = make(path, cuts, grouped, synthetic)
                assert plan.keep == keep and len(plan.terms) == len(rows)+len(keep)
                plans[cuts, grouped, synthetic] = plan

    checked = 0
    damaged = 0
    for r in moduli(fields[0]):
        row_keys = [R*pow(x, N, r) % r for x in left]
        for synthetic in (False, True):
            multiplier = 5 if synthetic else 1
            column_keys = [R*pow(scale*y*multiplier, N, r) % r for y in columns]
            for cuts, keep in selections.items():
                expected = row_keys + [column_keys[j] for j in keep]
                for grouped in (False, True):
                    plan = plans[cuts, grouped, synthetic]
                    actual = replay(plan, r)
                    assert actual == expected, (cuts, grouped, synthetic, r)
                    checked += len(actual)
                    if r == (1 << 39)+1:
                        # A legal descriptor swap preserves every slot bound.
                        # The independent row order must still detect it.
                        other = next(i for i, v in enumerate(row_keys) if v != row_keys[0])
                        terms = list(plan.terms)
                        terms[0], terms[other] = terms[other], terms[0]
                        wrong = replay(replace(plan, terms=terms), r)
                        assert [i for i, v in enumerate(wrong) if v != expected[i]] == [0, other]
                        damaged += 1
    assert damaged == len(plans)
    print("Schedules, terminal Montgomery keys, rejected swaps", len(plans), checked, damaged)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mask", type=Path)
    check(parser.parse_args().mask)
