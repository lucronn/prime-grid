"""Count and replay a side message of hidden digits on cached field planes."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import prod
from random import Random

from flint import arb, ctx

from gfn_discovery_ordinary import plan as second
from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_check import GUARD, N, center, output_limit, square, value
from gfn_discovery_parity_kernel import plan as first
from gfn_family_cache_volume import log_floor


def exact_bits(c, q, copies):
    """Compare the number of distinguishable outputs to the next power of two."""
    alphabet = (copies*c+2*q-1)//(2*q)
    bits = -log_floor(F(1, alphabet))
    sure = arb(1)-arb(2)**-21
    lower = N*(arb(copies*c)/(2*q)).log()/arb(2).log() + sure.log()/arb(2).log()
    return bits, bool(lower > bits-1)


def maximal_words(c, q, copies, k):
    """Reweight onto the fullest input fibers without spending the collision bound."""
    width, step = copies*c, 2*q
    size = (width+step-1)//step
    slots = width-step*(size-1)
    mass = F(slots*size, width)
    assert 0 < slots <= step and slots+step*(size-1) == width
    # A digit equals the left endpoint plus the sum of two independent
    # uniform variables on 0..slots-1 and step times 0..size-1.
    variance = F(slots**2-1+step**2*(size**2-1), 12*c**2)
    mean = F(1, 16384)+F(1, 2*c)
    assert variance+mean**2 < F(34, 100)
    assert N*mean**2 < 1
    rho = F(2500*(width+q), q*q)
    if rho*4 >= mass:
        # Tiny residue fractions can fall back on the full-box certificate.
        assert k in (3, 4)
        return exact_bits(c, q, copies)[1], mass
    # The conditional guard failure is below 2^-18. The conditional
    # fraction excluded by collisions is below 2*(1/4)^N.
    bits = -log_floor(F(1, size))
    lower = (N*arb(size).log()+(arb(1)-arb(2)**-17).log())/arb(2).log()
    return bool(lower > bits-1), mass


def tail():
    gap = GUARD*5450-3
    variance = 2*N*F(34, 100)**2
    exponent = gap**2/(2*(variance+gap))
    assert exponent > 29 and arb(29).exp() > 2*N*2**18
    print("Maximum-fiber Bernstein exponent", float(exponent))


def histogram(p):
    qs = [q for q, *_ in p.fields]
    for copies in (1, 2):
        for k in (3, 4, 5):
            products = [prod(q) for q in combinations(qs, k)]
            results = [exact_bits(p.radix, q, copies) for q in products]
            checks = [maximal_words(p.radix, q, copies, k) for q in products]
            assert all(ok for ok, _ in checks)
            print("d, width, k, exact before/after, smallest digit fraction", p.d, copies, k,
                  sum(ok for _, ok in results), len(checks), float(min(x for _, x in checks)))
        result, ok = exact_bits(p.radix, p.s, copies)
        assert ok
        print("d, width, five S fields, exact bits", p.d, copies, result)


def message(digits, q, left, width):
    """Index within the input interval for each observed residue modulo 2Q."""
    step = 2*q
    cap = (width+step-1)//step
    packed = 0
    for x in reversed(digits):
        assert left <= x < left+width
        packed = packed*cap+(x-left)//step
    assert packed < cap**len(digits)
    return packed


def decode(p, image, parity, fields, packed, left, width):
    qs = [p.fields[j][0] for j in fields]
    product = prod(qs)
    step = 2*product
    cap = (width+step-1)//step
    parts = []
    for j in fields:
        q, _, _, scale = p.fields[j]
        part = step//q
        parts.append(part*pow(scale*part, -1, q))
    recovered = []
    for i, bit in enumerate(parity):
        residue = product*bit + sum(image[j][i]*k for j, k in zip(fields, parts, strict=True))
        packed, high = divmod(packed, cap)
        x = left + (residue-left) % step + step*high
        assert left <= x < left+width
        recovered.append(x)
    assert not packed
    return recovered


def replay(p, stats, rng):
    c = p.radix
    qs = [q for q, *_ in p.fields]
    limits = [output_limit(q) for q in qs]
    bridge = Bridge(p)
    for n in (8, 16, 32, 64):
        for copies in (1, 2):
            left = -(32764*c//65536) if copies == 1 else -c
            width = copies*c
            x = [rng.randrange(left, left+width) for _ in range(n)]
            x[0], x[-1] = left, left+width-1
            image = [[center(t*scale, q) for t in x] for q, _, _, scale in p.fields]
            parity = [t & 1 for t in x]
            if copies == 1:
                for t in x:
                    parts, high = bridge.lift(bridge.encode(t))
                    assert bridge.outgoing(parts, high, 32764, stats) == 0
                    stats["unchanged redraws"] += 1
            for k in (3, 4, 5):
                groups = list(combinations(range(11), k))
                for fields in (groups[0], groups[-1], rng.choice(groups)):
                    q = prod(qs[j] for j in fields)
                    packet = message(x, q, left, width)
                    assert decode(p, image, parity, fields, packet, left, width) == x
                    # The first digit is the left endpoint, so all three
                    # perturbations below decode inside the legal interval.
                    assert decode(p, image, parity, fields, packet+1, left, width) != x
                    bad = [parity[0]^1]+parity[1:]
                    assert decode(p, image, bad, fields, packet, left, width) != x
                    damaged = [row.copy() for row in image]
                    damaged[fields[0]][0] += 1
                    assert decode(p, damaged, parity, fields, packet, left, width) != x
                    stats["messages"] += 1
                    stats["damaged messages"] += 3
            # Canonical centered inverse representatives make the output
            # a deterministic function of the decoded digits and draw.
            raw = square(x)
            assert max(map(abs, raw)) < GUARD*p.s*p.t
            rows = []
            for z in raw:
                row = [center(z*target*pow(base, -1, q), q) for q, base, target, _ in p.fields]
                assert all(abs(t) <= cap for t, cap in zip(row, limits, strict=True))
                rows.append(p.transport(row, z & 1, stats))
            modulus = c**n+1
            for a in (1, 3):
                data = p.project(rows, raw, [32764]*n, a, stats)
                out, bits, after = p.emit(data, a, stats)
                assert value(out, c) == a*p.d*value(x, c)**2 % modulus
                assert bits == [z & 1 for z in out]
                assert all((z*scale-w) % q == 0 for (q, _, _, scale), row in
                           zip(p.fields, after, strict=True) for z, w in zip(out, row, strict=True))
                stats["checked field outputs"] += n*len(qs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable side message checks")
    stats = Counter()
    rng = Random(2026122424)
    with ctx.workprec(192):
        tail()
        for d in range(458, 639, 2):
            if d % 3:
                for copies in (1, 2):
                    assert exact_bits(d, 1, copies)[1]
        for plan in (first(), second()):
            histogram(plan)
            replay(plan, stats, rng)
    print(dict(stats))
