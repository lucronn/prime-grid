"""Two adaptive projections of the ordinary prime-label gcd for up to two hits."""
from hashlib import sha256
from itertools import combinations, product
from math import comb, exp, gcd, lcm, log, log1p, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_eisenstein_angles import coordinates, parameters
from grid_eisenstein_monomial import YEAR, four
from grid_eisenstein_validate import SOURCE, WITNESS_DIGEST
from grid_eisenstein_wheel import M, build

MOD = 1 << 25
HALF = MOD//2
SLOTS = MOD//4
SMALL = HALF//4
TABLE_DIGEST = "e817b2ec6d11f47ad74b562514f67a2fa2d926d6c0efd1b91c84e1cb7ee05818"


def inverse_odd(odd):
    """Newton doubling from 3 correct bits, using uint32 wraparound."""
    assert odd.dtype == np.uint32 and (odd & 1).all()
    x = odd.copy()
    for _ in range(4):
        x *= 2-odd*x
    assert (odd*x == 1).all()
    return x


def projected_labels(a, d, t):
    x = 1+np.uint32(t)*a.astype(np.uint32)**2*inverse_odd(d.astype(np.uint32))
    assert (x % 4 == 3).all()
    return x % MOD


def pack(a, b):
    return ((a.astype(np.uint32) >> 1) << 16) | (b.astype(np.uint32) >> 1)


def prepare(split, x, y, t):
    """Index the largest packed surviving coordinate in each residue class."""
    records = np.memmap(SOURCE, mode="r", dtype="<u4").reshape(-1, 3)
    assert sha256(records).hexdigest() == WITNESS_DIGEST
    excluded = np.unique(pack(records[:, 0], records[:, 1]))
    assert len(excluded) == 780_641
    chosen = np.zeros(SLOTS, dtype=np.uint32)
    survivors = 0
    for start in range(1, len(split), 64):
        stop = min(start+64, len(split))
        i, j = np.nonzero(
            np.arange(stop)[None, :] < np.arange(start, stop)[:, None])
        i += start
        d = split[i]*split[j]
        for sign, unit in product((-1, 1), repeat=2):
            a, b = coordinates(x, y, i, j, sign, unit)
            assert (a*a+3*b*b == 4*d).all() and ((a & b & 1) == 1).all()
            words = pack(a, b)
            assert (words != 0).all()
            keys = np.minimum(np.searchsorted(excluded, words), len(excluded)-1)
            keep = (excluded[keys] != words)
            survivors += np.count_nonzero(keep)
            labels = projected_labels(a, d, t)
            np.maximum.at(chosen, labels[keep] >> 2, words[keep])
    assert survivors == 20_455_003
    print("Tags before reservation", np.count_nonzero(chosen))
    chosen[0] = chosen[SMALL] = 0
    count = np.count_nonzero(chosen)
    digest = sha256(chosen.astype("<u4", copy=False)).hexdigest()
    assert count == 7_703_481 and digest == TABLE_DIGEST
    print("Survivors, distinct tags, table SHA-256", survivors, count, digest)
    return chosen


def prefer(x, y, half):
    """Pick one end of each pair, with distinct residues modulo half."""
    u, v = x % half, y % half
    return ((u <= v) & (x < half)) | ((u > v) & (y >= half))


def representatives(live, first, shift=2):
    """Map each possible nonzero second answer to one end of one feasible pair."""
    slots = len(live)
    assert not live[0] and not live[slots//2]
    # Tags are 1 + stride/2 modulo stride, so pair products are 1.
    assert shift in (2, 3)
    stride = 1 << shift
    modulus = stride*slots
    half = modulus//2
    pair_value = stride*first+1
    single = pair_value+stride//2
    partner = pair_value*pow(single, -1, modulus) % modulus
    # A true singleton must give zero on the second query. If necessary
    # reverse the choices throughout its reduced pair of residue classes.
    flip = prefer(single, partner, half)
    table = np.zeros(slots//2, dtype=np.uint32)
    count = 0
    for start in range(0, slots, 1 << 18):
        selected = np.flatnonzero(live[start:start+(1 << 18)])
        x = stride*(selected.astype(np.uint32)+start)+1+stride//2
        y = (pair_value*inverse_odd(x)) % modulus
        take = prefer(x, y, half)
        if flip:
            take ^= (x % half == single % half) | (y % half == single % half)
        keep = take & (x != y) & live[y >> shift]
        chosen = x[keep]
        assert (chosen != single).all()
        table[(chosen % half) >> shift] = chosen
        count += len(chosen)
    assert count == np.count_nonzero(table) and table[0] == 0
    return table


def unpack(first, second, table, shift=2):
    """Return the exact full tags under the two-hit promise."""
    stride = 1 << shift
    pair_value = stride*first+1
    if second == 0:
        return [] if first == 0 else [pair_value+stride//2]
    x = int(table[second])
    assert x != 0
    modulus = 2*stride*len(table)
    y = pair_value*pow(x, -1, modulus) % modulus
    assert x != y
    return sorted((x, y))


def projected_answers(live, first, table, hits):
    """Exercise the second readout on supplied full-grid hit labels."""
    modulus = 4*len(live)
    half = modulus//2
    assert prod(hits) % modulus >> 2 == first
    selected = [x for x in hits if table[(x % half) >> 2] == x]
    assert len(selected) == (len(hits) == 2)
    second = prod(selected) % half >> 2
    assert unpack(first, second, table) == sorted(hits)


def complete_small():
    """Test every hit pattern and every first answer on a dense small grid."""
    total = 0
    for slots in (4, 8, 16, 32, 64, 128):
        live = np.ones(slots, dtype=bool)
        live[0] = live[slots//2] = False
        groups = [[] for _ in live]
        tags = [4*int(i)+3 for i in np.flatnonzero(live)]
        for k in range(3):
            for hits in combinations(tags, k):
                groups[(prod(hits) % (4*slots)) >> 2].append(hits)
        for first, cases in enumerate(groups):
            table = representatives(live, first)
            for hits in cases:
                projected_answers(live, first, table, hits)
                total += 1
    assert total == 10_554
    print("Exhaustive small hit assignments", total)


def measured():
    """Two gcds with the same modular power on actual reduced labels."""
    counts = [0]*3
    for primes, m in [([7, 13], 56), ([7, 13, 19, 31], 162)]:
        positions = [pt for p, q in combinations(primes, 2) for pt in four(p, q)]
        a_lcm = lcm(prod(primes), *(a for a, _, _ in positions))
        u = 3**m
        assert u > 4*a_lcm**4+1
        z = u*a_lcm*a_lcm
        t = z*(z+1)
        exponent = a_lcm*a_lcm*t//3
        labels = [1+t*a*a//d for a, _, d in positions]
        flags = [bool(fmpz(n).is_prime()) for n in labels]
        assert sum(flags) == (3 if len(primes) == 2 else 2)
        slots = 64
        while True:
            tags = [n % (4*slots) for n in labels]
            if len(set(tags)) == len(tags) and all(x % (2*slots) != 3 for x in tags):
                break
            slots *= 2
            assert slots <= SLOTS
        assert all(x % 4 == 3 for x in tags)
        cases = [tuple(range(len(labels)))] if len(labels) > 4 else []
        for k in range(min(3, len(labels))+1):
            cases.extend(combinations(range(len(labels)), k))
        # This one power reduces to the same value on every subset product.
        common = pow(2, exponent, prod(labels))
        for case in cases:
            hits = [i for i in case if flags[i]]
            if len(hits) > 2:
                continue
            indices = [tags[i] >> 2 for i in case]
            live = np.zeros(slots, dtype=bool)
            live[indices] = True
            batch = prod(labels[i] for i in case)
            x = common % batch
            test = x*x+x+1
            g = gcd(batch, test)
            assert g == prod(labels[i] for i in hits)
            first = (g % (4*slots)) >> 2
            table = representatives(live, first)
            selected = [i for i in case if table[(tags[i] % (2*slots)) >> 2] == tags[i]]
            restricted = prod(labels[i] for i in selected)
            second = (gcd(restricted, test) % (2*slots)) >> 2
            assert unpack(first, second, table) == sorted(tags[i] for i in hits)
            counts[len(hits)] += 1
    assert counts == [1796, 514, 30]
    print("Real reduced batches by number of hits", counts)


def budget(size, survival):
    p = 1/(100000010.62707*log(10)*survival)
    p *= 21_235_644/20_455_003

    def chance(n):
        odds = p/(1-p)
        return exp(n*log1p(-p))*(n*odds+comb(n, 2)*odds**2)

    low, high = 0, size
    assert chance(high) >= .5
    while high-low > 1:
        mid = (high+low)//2
        if chance(mid) >= .5:
            high = mid
        else:
            low = mid
    assert chance(low) < .5 <= chance(high)
    assert high == 5_421_779
    print("One or two hits model, full, 50 percent crossing", chance(size), high)
    print("Initial power minimum write years",
          (high*332_192_806-1_028_988_264_776)*332_192_804/(8*320e9*YEAR))


def full_grid():
    a_lcm, split, x, y, _ = parameters()
    f, _, survival = build()
    z = int(f % MOD)*pow(a_lcm, 2, MOD)*pow(3, M, MOD) % MOD
    t = z*(z+1) % MOD
    assert z == 32_190_285 and t == 429_174
    print("Z, T modulo 2^25", z, t)
    chosen = prepare(split, x, y, t)
    live = chosen != 0
    n = int(live.sum())
    assert 2**44 < 1+n+comb(n, 2) < 2**45
    # Independently decode packed coordinates and recompute the label tags.
    for start in range(0, SLOTS, 1 << 18):
        ids = np.flatnonzero(live[start:start+(1 << 18)]) + start
        words = chosen[ids].astype(np.uint64)
        a, b = 2*(words >> 16)+1, 2*(words & 65535)+1
        d = (a*a+3*b*b)//4
        assert ((4*ids.astype(np.uint64)+2)*d % MOD == t*(a*a % MOD) % MOD).all()
    budget(n, survival)
    # For each selected first answer, check every feasible pair, including
    # all collisions with a possible single hit and with the empty set.
    for first in (0, 30030, 1_414_213, SLOTS-1):
        table = representatives(live, first)
        pairs = 0
        if first == 0:
            projected_answers(live, first, table, [])
        if live[first]:
            projected_answers(live, first, table, [4*first+3])
        for start in range(0, SLOTS, 1 << 18):
            tags = 4*np.arange(start, start+(1 << 18), dtype=np.uint32)+3
            other = (4*first+1)*inverse_odd(tags) % MOD
            valid = (tags < other) & live[tags >> 2] & live[other >> 2]
            a, b = tags[valid], other[valid]
            inside = table[(a % HALF) >> 2] == a
            assert (inside ^ (table[(b % HALF) >> 2] == b)).all()
            assert (a*b % MOD == 4*first+1).all()
            pairs += len(a)
            if len(a):
                projected_answers(live, first, table, [int(a[0]), int(b[0])])
        assert pairs == np.count_nonzero(table)
        print("First answer, feasible pairs", first, pairs)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    complete_small()
    measured()
    full_grid()
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
