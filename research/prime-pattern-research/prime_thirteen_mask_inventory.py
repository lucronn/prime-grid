"""Transfer the fixed 213-bit mask ranking to the published 36 to 40 bit screen."""

from argparse import ArgumentParser
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path
from time import process_time

from gmpy2 import gcd, powmod
import numpy as np

from gfn_family_four_flags import H, N, PICKS, optimum
from gfn_family_four_lines import REFERENCE, load, training
from prime_thirteen_four_grid import N as EXPONENT, STEP, digits, hit_offsets
from prime_thirteen_mask_transfer import PANELS, prepare, train
from prime_thirteen_survival_check import OFFSETS, products
from structure import primes_through


def inventory_masks(z):
    assert STEP == 30030 and EXPONENT == 1 << 21
    all_bits = (1 << len(OFFSETS))-1
    masks = np.full(len(z), all_bits, dtype=np.uint16)
    for q in primes_through(719):
        if STEP % q == 0:
            # The center and all offsets agree in these fields.
            assert all((pow(4*x**4, EXPONENT, q)+1) % q for x in range(q))
            continue
        allowed = np.full(q, all_bits, dtype=np.uint16)
        for bit, offset in enumerate(OFFSETS):
            allowed[(offset//STEP) % q] ^= 1 << bit
        table = allowed[hit_offsets(np.arange(q, dtype=np.uint64), q)]
        expected = []
        for x in range(q):
            p = pow(4*x**4, EXPONENT, q)+1
            assert p % q
            expected.append(sum(1 << bit for bit, k in enumerate(OFFSETS) if (p+k) % q))
        assert table.tolist() == expected
        masks &= table[z % q]

    modulus = products((719,))[719]
    for index in range(0, len(z), 4093):
        p = powmod(4*int(z[index])**4, EXPONENT, modulus)+1
        expected = sum(1 << bit for bit, k in enumerate(OFFSETS) if gcd(p+k, modulus) == 1)
        assert expected == masks[index]
    return masks


def freeze(z, masks, model):
    low = (z & 127).astype(np.int32)
    strata = (z >> 30).astype(np.int32)*128+(low & -low)
    labels, group, sizes = np.unique(strata, return_inverse=True, return_counts=True)
    heights, region = np.unique(labels//128, return_inverse=True)
    assert len(labels) == 343 and len(heights) == 49
    quota = sizes//2
    assert quota.sum() == PICKS
    rng = np.random.default_rng(20261224403)
    order = np.argsort(group, kind="stable")
    random = np.zeros(len(z), dtype=bool)
    ranked = np.zeros(len(z), dtype=bool)
    for part, size in zip(np.split(order, sizes.cumsum()[:-1]), quota, strict=True):
        rng.shuffle(part)
        random[part[:size]] = True
        best = np.argsort(-model[masks[part]], kind="stable")
        ranked[part[best[:size]]] = True
    for selected in (random, ranked):
        assert np.array_equal(np.bincount(group[selected]), quota)
        print("Selection digest", sha256(z[selected]).hexdigest())
    return group, region, quota/sizes, random, ranked


def verify_coverage(z, masks, passed, survivors):
    """Check one survivor and one sieve rejection per possible mask by whole gcds."""
    forced = (1 << OFFSETS.index(2*STEP)) | (1 << OFFSETS.index(4*STEP))
    possible = [m for m in range(4096) if m & forced != forced]
    assert len(possible) == 3072
    assert not np.any((masks & forced) == forced)
    modulus = products((719,))[719]
    digest = sha256()
    for outcome in (False, True):
        first = np.full(4096, len(z), dtype=np.int64)
        indices = np.flatnonzero(passed == outcome)
        np.minimum.at(first, masks[indices], indices)
        selected = first[possible]
        assert np.all(selected < len(z))
        digest.update(z[selected].astype("<u8").tobytes())
        for mask, value in zip(possible, z[selected], strict=True):
            x = int(value)
            pos = bisect_left(survivors, value)
            assert (pos < len(survivors) and survivors[pos] == x) == outcome
            center = pow(4*x**4, EXPONENT, int(modulus))+1
            for bit, offset in enumerate(OFFSETS):
                assert (gcd(center+offset, modulus) == 1) == bool(mask & (1 << bit))
    print("Witness pairs, digest", len(possible), digest.hexdigest())


def main(path):
    models, _, _ = train(prepare(PANELS[0]))
    _, _, z = training()
    assert len(z) == N and np.all(z[1:] > z[:-1])
    print("Digits", digits(int(z[0])), digits(int(z[-1])))
    start = process_time()
    masks = inventory_masks(z)
    print("Mask CPU including validation, digest", process_time()-start, sha256(masks).hexdigest())
    start = process_time()
    group, region, fraction, random, ranked = freeze(z, masks, models["mask"])
    print("Priority and ranking CPU", process_time()-start)
    survivors = load(path, "<u8", REFERENCE[40][2])
    assert len(survivors) == H and np.all(survivors[1:] > survivors[:-1])
    passed = np.zeros(N, dtype=bool)
    passed[z.searchsorted(survivors)] = True
    assert np.array_equal(z[passed], survivors)
    expected = fraction*np.bincount(group[passed], minlength=len(region))
    hits = np.bincount(group[passed & ranked], minlength=len(region))
    gain = hits.sum()/expected.sum()-1
    sample = np.random.default_rng(20261224404).integers(49, size=(9999, 49))
    ratios = (np.bincount(region, weights=hits)[sample].sum(axis=1)
              / np.bincount(region, weights=expected)[sample].sum(axis=1))
    low, high = np.quantile(ratios-1, [.025, .975])
    print("Mean, random, learned, missed, gain %, interval, advance", expected.sum(),
          (random & passed).sum(), hits.sum(), H-hits.sum(), 100*gain, 100*low, 100*high,
          bool(gain >= .01 and low > 0))

    verify_coverage(z, masks, passed, survivors)
    size = np.bincount(masks, minlength=4096)
    kept = np.bincount(masks[passed], minlength=4096)
    occupied = size > 0
    removable = occupied & (kept == 0)
    mixed = (kept > 0) & (kept < size)
    print("Occupied, mixed, pure pass, pure failure, exclusions", occupied.sum(),
          mixed.sum(), ((size == kept) & occupied).sum(), removable.sum(), size[removable].sum())
    print("Relative to random, extra removals at 99% recall and best half gain %",
          *optimum(size[occupied], kept[occupied]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic and census checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path, help="Published sorted 40-bit live.bin")
    main(parser.parse_args().live)
