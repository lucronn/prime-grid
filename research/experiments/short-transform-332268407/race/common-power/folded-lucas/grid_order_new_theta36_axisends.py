"""Check simultaneous rounded observations, address choices and norm strips."""
from collections import Counter
from itertools import groupby, product
from math import isqrt, prod

from flint import arb, ctx, fmpz

from grid_order_new_theta36_line import BITS, FACTORS, K_BITS, LEAVES, N, TWO, W
from grid_order_new_theta36_screenyield import prove
from grid_strip_holdout import small_primes


def bounds():
    assert (N, K_BITS, BITS, LEAVES, W) == (332_192_810, 221_243_920, 512, 216_697, 9_699_690)
    assert 10*19_350_000+1 < 2**29
    assert 128+64+44+4 <= 240 and 29+256*240-65_536 < -4050
    primes = tuple(small_primes(1 << 18))
    extra_bits = prod(p for p in primes if p > 19).bit_length()
    assert extra_bits == 377_170
    q_ratio = 1+TWO**-492
    assert LEAVES*2 < 2**(511-492)
    base = arb(W)/prod(p-1 for p in FACTORS)
    anchors = 20*base*q_ratio/(K_BITS*TWO.log())
    ratio = prod(arb(p)/(p-1) for p in primes)*q_ratio*(1+TWO**-18)
    assert 2*18 > 25
    assert (4*W).bit_length()+BITS*LEAVES+25+extra_bits+110_353_731 < N
    assert (N+27+1)//2 == 166_096_419
    z_range = (N+27+1)//2+40+4+1
    print("Anchor union upper, progression ratio upper", anchors.str(14), ratio.str(14))
    residual = 2*ratio*731/((arb("0.5")-anchors-TWO**-4000)*TWO.log())
    min_edge = (K_BITS-extra_bits-65_536-residual)/2
    assert 110_353_730 < min_edge < 110_353_731
    print("Minimum equal-edge width with 731 nominations alone", min_edge.ceil().unique_fmpz())
    print("Edge, log2 cell lower, log2 strip union upper, 731 upper, minimum list")
    for edge in (64, 80_000_000, 100_000_000, 110_000_000):
        length = K_BITS-2*edge-extra_bits-65_536
        z_bits = LEAVES+3+max(0, z_range-(BITS-1)*LEAVES-edge)
        strip_risk = 500_000+29+z_bits-length
        assert strip_risk < -4050
        per = 2*ratio/(length*TWO.log())
        base_risk = anchors+TWO**-4000
        needed = int(((arb("0.5")-base_risk)/per).ceil().unique_fmpz())
        assert base_risk+(needed-1)*per < arb("0.5") <= base_risk+needed*per
        success = base_risk+731*per
        assert success < arb("0.05851")
        print(edge, length, strip_risk, success.str(14), needed)


def labels(k, q, max_index):
    """Positive integral norms checked by scanning y only. Include all composite norms."""
    records = {}
    directions = ((1, 0), (0, 1), (1, 1), (1, -1))
    for c in range(k, 2*k+max_index*(3*k-1)):
        n = 1+12*q+24*q*c
        prime = bool(fmpz(n).is_prime())
        assert n < q**3 and prove(n, [q], 0, 2) == (prime and pow(2, (n-1)//q, n) != 1)
        projections = set()
        solutions = 0
        for y in range(1, isqrt(n//12)+1, 2):
            x = isqrt(n-12*y*y)
            if x*x+12*y*y != n:
                continue
            assert x % 2 and x % 3
            solutions += 1
            for u, v in directions:
                s = u*x+v*y
                z = v*x-12*u*y
                assert 12*s*s+z*z == (12*u*u+v*v)*n
                if v:
                    assert z % 2 and (z*z+12*s*s-12*u*u-v*v) % q == 0
                else:
                    assert (12*y*y+s*s-1) % q == 0
                projections.add((u, v, s))
        assert not prime or solutions == 1
        records[c] = n, prime, projections
    return records


def strip_control():
    """Exhaust possible complementary coordinates on a small odd-times-dyadic modulus."""
    q, tail = 5*7*11, 8
    modulus = q*(1 << tail)
    bound = 4*2**3
    frequencies = Counter(z*z % modulus for z in range(1, modulus, 2))
    assert max(frequencies.values()) == bound
    signed = Counter(z*z % modulus for z in range(-2*modulus+1, 2*modulus, 2))
    assert signed == Counter({r: 4*n for r, n in frequencies.items()})
    print("Odd complementary residues, peak multiplicity", len(frequencies), bound)


def reduced():
    """Enumerate translated anchor boxes, adaptive heads and best one-address lists."""
    k, q = 53, 257
    widths, anchors = (4, 3), (1, 2)
    records = labels(k, q, max(widths)-1)
    slots = [(line, j-v) for line, (w, v) in enumerate(zip(widths, anchors, strict=True))
             for j in range(w)]
    totals = Counter()

    def observe(stride):
        addresses = [fixed[line]+gap*stride for line, gap in slots]
        heads = tuple(records[c][0] >> 21 for c in addresses)
        a, b = (c-v*stride for c, v in zip(fixed, anchors, strict=True))
        assert k <= a < 2*k and k <= b < 2*k
        # One adaptive threshold on a joint rational function of the two starts.
        cut = 4 if sum(heads) % 2 else 9
        decision = (a-b)**2 >= cut*(stride-k)
        return (heads, decision), addresses

    ranges = [range(k+v*2*k, 2*k+v*(3*k-1)) for v in anchors]
    for fixed in product(*ranges):
        low = max([2*k]+[(c-2*k)//v+1 for c, v in zip(fixed, anchors, strict=True)])
        high = min([3*k-1]+[(c-k)//v for c, v in zip(fixed, anchors, strict=True)])
        if low > high:
            continue
        totals["anchor vectors"] += 1
        for residue in range(2):
            start = low+(residue-low) % 2
            stream = (observe(b) for b in range(start, high+1, 2))
            for _, run in groupby(stream, key=lambda item: item[0]):
                totals["runs"] += 1
                voters, hits = Counter(), Counter()
                size = 0
                for _, addresses in run:
                    size += 1
                    visible = set()
                    for i, c in enumerate(addresses):
                        _, prime, stripes = records[c]
                        voters[i] += prime
                        if slots[i][1]:
                            visible.update(stripes)
                    hits.update(visible)
                totals["draws"] += size
                totals["best single nomination"] += max(voters.values())
                totals["best nonanchor strip"] += max(hits.values(), default=0)
                totals["nonsingleton draws"] += size if size > 1 else 0
    assert totals["draws"] == k**3
    overlap = prod(k-v for v in anchors)
    assert totals["anchor vectors"] == k*k+(k-1)*(k*k-overlap)
    print("Two-line control", dict(totals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    bounds()
    strip_control()
    reduced()
