"""Bound the gain from selecting prime pixels before the random affine lift."""
from hashlib import sha256
from itertools import combinations
import json
from math import gcd
from random import Random
from time import process_time

from flint import ctx, fmpz

from grid_scan_winners import CUTOFF, LAST, SOURCES, quick_scan, selection
from grid_sphere_shortlift import DEPTH, R, TRITS, U, Y, address_prime, setup


def parameters(r, cutoff, last, trits):
    wheel = fmpz.primorial_ui(cutoff)//6
    modulus = wheel*address_prime(last)
    period = 2*3**trits*modulus
    height = (fmpz(1) << (r-11))//period - 2*last - 1
    assert height > last
    return modulus, height


def coupled(a, unit, row, modulus, height):
    """Map a common random unit and row to the parameters at address a."""
    v = unit*pow(a, -1, modulus) % modulus
    carry, residue = divmod(a*v, modulus)
    assert residue == unit and 0 <= carry < a
    return v, (row-carry) % height, row < carry


def exhaustive():
    r, cutoff, last, depth, trits = 31, 5, 14, 3, 2
    m, h = map(int, parameters(r, cutoff, last, trits))
    units = [x for x in range(1, m) if gcd(x, m) == 1]
    addresses = [7, 11, 13]
    total = len(units)*h
    assert (m, h, total) == (985, 30, 23520)
    for beta in (1, 2):
        def grid(v, row):
            return setup(r, cutoff, last, depth, trits, beta, v, row)

        start, stride = grid(1, 0)
        distributions = {a: set() for a in addresses}
        for v in units:
            base, step = grid(v, 0)
            assert (base, step) == (start, stride*v)
            assert grid(v, h-1) == (start+stride*m*(h-1), step)
            for row in range(h):
                for a in addresses:
                    distributions[a].add(base+step*a+stride*m*row)
        assert all(len(support) == total for support in distributions.values())
        wrapped = 0
        for a in addresses:
            unseen = set(distributions[a])
            for u in units:
                for j in range(h):
                    v, row, wrap = coupled(a, u, j, m, h)
                    value = start + stride*(m*row+v*a)
                    assert value == start + stride*(m*(j+h*wrap)+u)
                    unseen.remove(value)
                    wrapped += wrap
            assert not unseen
        # Equal point masses give TV distance by counting the unmatched support.
        counts = [sum(fmpz(n).is_prime() for n in values) for values in distributions.values()]
        unmatched = [len(a-b) for a, b in combinations(distributions.values(), 2)]
        assert max(counts)-min(counts) <= max(unmatched) <= (last-1)*len(units)
        print("Toy beta, draws per address, prime counts, unmatched support, wraps",
              beta, total, counts, unmatched, wrapped)


def viewer_pairs():
    rng = Random(1964010362)
    groups, seen = {}, set()
    for (axis, source), best in zip(SOURCES.items(), quick_scan(list(SOURCES.items())), strict=True):
        best["from"] = source
        _, groups[axis] = selection(axis, best, rng, seen)
    digest = sha256(json.dumps(groups).encode()).hexdigest()
    assert digest == "d6e6f81a7858d9cd3cab231fb07f3a64e96b362829f2fdd00faf6ac5cd3ffad2"
    r = 180
    m, h = map(int, parameters(r, CUTOFF, LAST, TRITS))
    assert h == 902_231_141_701_087
    rng = Random(20261218323)
    checks = 0
    for blocks in groups.values():
        for block in blocks:
            beta = rng.randrange(1, 3**(TRITS-1))
            while beta % 3 == 0:
                beta = rng.randrange(1, 3**(TRITS-1))
            u = rng.randrange(1, m)
            while gcd(u, m) != 1:
                u = rng.randrange(1, m)
            j = rng.randrange(h)
            origin, scale = setup(r, CUTOFF, LAST, DEPTH, TRITS, beta, 1, 0)
            reference = origin + scale*(m*j+u)
            for pair in block:
                for a in pair:
                    v, row, wrap = coupled(a, u, j, m, h)
                    base, step = setup(r, CUTOFF, LAST, DEPTH, TRITS, beta, v, row)
                    assert base + step*a == reference + scale*m*h*wrap
                checks += 1
    assert checks == 10844
    print("Paired identities, upper bound on absolute gain", checks, (LAST-1)/h)


def full_size():
    assert (R, Y, U, TRITS) == (166_096_403, 110_000_000, 218_000_000, 16)
    m, h = parameters(R, Y, U, TRITS)
    assert address_prime(U) == 47_524_000_000_000_063
    assert (m//address_prime(U)).bit_length() == 158_689_623
    assert h.bit_length() == 7_406_688
    assert h > (fmpz(U-1) << 7_406_659)
    print("Prize grid M and H bits, strict bound on log2 gain",
          m.bit_length(), h.bit_length(), -7_406_659)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    exhaustive()
    viewer_pairs()
    full_size()
    print("CPU seconds", process_time()-started)
