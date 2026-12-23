"""Check the saved exclusions, the spacing bound, and a known-composite prefix control."""
from hashlib import sha256
from itertools import permutations
from math import isqrt, prod
from pathlib import Path
from struct import iter_unpack
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import LAST as PIXEL_END, viewer_sieve
from grid_parallel_sqceiling import half_threshold, projected
from grid_parallel_sqcomplement import MASK_DIGEST, SURVIVORS, survivor_flags
from grid_parallel_sqfactorial import MODULUS, term
from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqjoint import halves
from grid_parallel_sqprimitive import HEIGHT, LAST

HERE = Path(__file__).parent
BLOCK = 500_000
# After both exponents have reached 8, a shift by 15 adds 60 to an
# exponent and preserves its power modulo 2^8 3^4 5 7 11.
SCALE = MODULUS // 77
RESIDUES, CODES = np.unique([
    (1 + pow(2, 4*v+2, MODULUS)*pow(3, 4*r+2, MODULUS)) % MODULUS
    for v in range(15, 30) for r in range(15, 30)
], return_inverse=True)


def check_geometry():
    alpha = arb(3).log()/arb(2).log()
    beta = (alpha - 1)/2
    assert arb(9_404_233)/32_153_285 < beta < arb(6_306_641)/21_562_548
    assert 6_306_641*32_153_285 - 9_404_233*21_562_548 == 1
    assert 32_153_285 + 21_562_548 > LAST
    assert LAST < HEIGHT/alpha < LAST+1
    assert len(RESIDUES) == 15 and np.all(RESIDUES % SCALE == 20_737)
    low = (4*HEIGHT*arb(2).log() + arb(36).log())/arb(10).log()
    high = (4*(HEIGHT+2)*arb(2).log() + arb(37).log())/arb(10).log()
    assert 100_000_002 < low < high < 100_000_005


def exponent(r, height=HEIGHT):
    # No fraction with denominator <= LAST lies between the two bounds.
    return height - r - 2*((r*9_404_233)//32_153_285)


def replay_mask():
    bits = (HERE/'grid_parallel_sqgaps.bits').read_bytes()
    flags = np.unpackbits(np.frombuffer(bits, dtype=np.uint8), bitorder='little')[:LAST]
    assert int(flags.sum()) == 7_146_174
    size = (PIXEL_END-1)//12 + 1
    pixels = viewer_sieve(PIXEL_END, f"""
        process.stdout.write(primeProgression({1+12*(size-1)}, {size}, 12).reverse());
    """)
    assert len(pixels) == size
    for stage in ('holdout', 'prune', 'select', 'replicate', 'complement'):
        records = (HERE/f'grid_parallel_sq{stage}.u32le').read_bytes()
        for r, p in iter_unpack('<II', records):
            assert 1 <= r <= LAST and flags[r-1]
            assert 32_000_000 < p <= PIXEL_END and p % 12 == 1 and pixels[p//12] == 1
            u = pow(3, r, p)*pow(2, exponent(r), p) % p
            assert (1 + 36*u**4) % p == 0
            flags[r-1] = 0
        print(stage, len(records)//8, 'verified removals, open', int(flags.sum()))
    digest = sha256(np.packbits(flags, bitorder='little')).hexdigest()
    assert digest == MASK_DIGEST and np.array_equal(flags, survivor_flags())
    print('Mask', digest)
    return flags


def add_ranks(ranks, codes, seen):
    idx = np.arange(seen+1, seen+len(codes)+1, dtype=np.int64)
    np.add.at(ranks, codes, idx)
    return seen + len(codes)


def words(counts, ranks):
    total = int(counts.sum())
    assert total == SURVIVORS and int(ranks.sum()) == total*(total+1)//2
    period = prod(pow(int(n), int(k), MODULUS) for n, k in zip(RESIDUES, counts)) % MODULUS
    inverse = pow(period, -1, MODULUS)

    def normalize(weights):
        return inverse*sum(int(w)*int(n) for w, n in zip(weights, RESIDUES)) % MODULUS

    return period, inverse, normalize(counts), normalize(ranks)


def ranking(table):
    sizes = table[table > 0]
    minimum = int(sizes.min())
    # At 50% success, draws times the true number of primes must be at
    # least ceil(minimum / 2), even with ideal selection between classes.
    cost = arb(2).log()*SURVIVORS/((minimum+1)//2)
    print('Classes, smallest, largest, universal median ratio bound',
          len(sizes), minimum, int(sizes.max()), int(cost.ceil().unique_fmpz()))
    for draws in (13, 14):
        needed = half_threshold(minimum, draws)
        uniform = half_threshold(SURVIVORS, needed)
        print('Draws, singleton ceiling (%), primes needed for half, uniform median',
              draws, 100*draws/minimum, needed, uniform)


def original(flags):
    ranks = np.zeros(len(RESIDUES), dtype=np.int64)
    classes = np.zeros(576*len(RESIDUES), dtype=np.int64)
    seen = 0
    for start in range(0, LAST, BLOCK):
        r = np.flatnonzero(flags[start:start+BLOCK]) + start + 1
        v = exponent(r)
        assert np.all((r >= 9) & (v >= 18))
        x, z = 2*r+1, -(r+v+1)//2
        assert np.all(np.gcd(x, z) == 1)
        code = CODES[15*(v % 15) + r % 15]
        joint = projected(x, z)*len(RESIDUES) + code
        classes += np.bincount(joint, minlength=len(classes))
        seen = add_ranks(ranks, code, seen)
    assert int(classes.sum()) == seen == SURVIVORS
    table = classes.reshape(576, len(RESIDUES))
    ranking(table.sum(axis=1))
    ranking(table)
    counts = table.sum(axis=0)
    result = words(counts, ranks)
    assert result == (3_939_841, 6_428_161, 1_363_536, 1_542_312)
    print('Original words', result)
    return counts, result


def composite_rows(start, end):
    r = np.arange(start, end, dtype=np.int64)
    v = exponent(r)
    assert r.min() >= 2 and v.min() >= 2
    # 2^4 = 3^4 = 3 and 36 = -3 (mod 13).
    hit = (r+v+1) % 3 == 0
    return r[hit], CODES[15*(v[hit] % 15) + r[hit] % 15]


def composite_control(flags, target_counts, target_words):
    # Reserve one copy of each of six distinct residues to match the ordinal
    # checksum while keeping both lists in increasing order of r.
    counts = np.zeros_like(target_counts)
    missing = target_counts.copy()
    missing[:6] -= 1
    assert np.all(missing >= 0)
    ranks = np.zeros_like(missing)
    seen = 0
    for start in range(2, LAST-1, BLOCK):
        stop = min(start+BLOCK, LAST-1)
        r, code = composite_rows(start, stop)
        assert not flags[r-1].any()
        keep = np.zeros(len(code), dtype=bool)
        for cell in np.flatnonzero(missing):
            take = np.flatnonzero(code == cell)[:missing[cell]]
            keep[take] = True
            missing[cell] -= len(take)
        chosen = code[keep]
        counts += np.bincount(chosen, minlength=len(counts))
        seen = add_ranks(ranks, chosen, seen)
        if not missing.any():
            break
    assert seen == SURVIVORS-6
    residue = {}
    for order in permutations(range(6)):
        key = sum(i*int(RESIDUES[c]) for i, c in enumerate(order)) % MODULUS
        residue[key] = order
    assert len(residue) == 77
    subtotal = sum(int(w)*int(n) for w, n in zip(ranks, RESIDUES))
    needed = target_words[0]*target_words[3] - subtotal - (seen+1)*int(RESIDUES[:6].sum())
    order = residue[needed % MODULUS]
    r, code = composite_rows(stop, min(stop+BLOCK, LAST-1))
    last = -1
    tail = []
    for cell in order:
        last += 1 + int(np.flatnonzero(code[last+1:] == cell)[0])
        tail.append(int(r[last]))
        assert not flags[r[last]-1]
    counts += np.bincount(order, minlength=len(counts))
    seen = add_ranks(ranks, np.array(order), seen)
    assert seen == SURVIVORS and np.array_equal(counts, target_counts)
    result = words(counts, ranks)
    assert result == target_words
    print('Control prefix scan ended before', stop, 'last six positions', tail)
    print('All-composite words', result)


def witness(u, n):
    return (2*pow(5, (n-1)//12, n) - endpoint(u)) % n == 0


def grouped(n):
    # Existence of any proper divisor suffices for full cancellation in
    # this family. Test only possible smaller divisors in the allowed class.
    return all(n % d for d in range(13, isqrt(n)+1, 12))


def time_each(test, repeats):
    start = process_time()
    for _ in range(repeats):
        value = test()
    return value, (process_time()-start)/repeats


def controls():
    pair = []
    for r in (4, 11):
        u = 3**r << exponent(r, 29)
        n = 1 + 36*u**4
        assert witness(u, n) == bool(fmpz(n).is_prime())
        pair.append((n % MODULUS, witness(u, n)))
    assert pair == [(746_497, True), (746_497, False)]
    print('H=29 singletons (residue, prime)', pair)
    for u in (12, 18):
        n = 1 + 36*u**4
        total, slow = time_each(lambda: sum(term(n, x) for x in range(n)), 1)
        assert total % MODULUS == grouped(n) == witness(u, n)
        print('Explicit sum n, value, CPU seconds', n, total, slow)

    labels = []
    for height in (3, 5, 7, 9):
        for side in halves(height).values():
            for label in side:
                labels.append((3**label.r << label.v, int(label.n)))
    expected = [bool(fmpz(n).is_prime()) for u, n in labels]
    collapsed, trial = time_each(lambda: [grouped(n) for u, n in labels], 5)
    direct, power = time_each(lambda: [witness(u, n) for u, n in labels], 1000)
    assert collapsed == direct == expected
    print('Reduced labels, primes, grouped and direct seconds per set, ratio',
          len(labels), sum(expected), trial, power, trial/power)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ctx.prec = 144
    ctx.threads = 1
    start = process_time()
    check_geometry()
    flags = replay_mask()
    composite_control(flags, *original(flags))
    controls()
    print('Python process CPU seconds', process_time()-start)
