"""Find empty columns in the Prime Grid viewer, then test the predicted gaps."""
from math import isqrt

from flint import ctx, fmpz
import numpy as np

from grid_sphere_tree import viewer
from grid_strip_holdout import small_primes
from grid_translate_family import B, COUNTS, E, J, LIMIT, R, direct_flag
from mersenne_grid_selection import LAST, WIDTH

EXPONENTS = (23, 25, 27, 29)
WIDTHS = tuple(p for p in small_primes(251) if p > 3)


def curves():
    """Use the HTML's prime classifier and coordinates on both displayed halves."""
    samples = {}
    observed = set()
    for e in EXPONENTS:
        z = np.arange(1, isqrt(1 << e) + 1, 2)
        z = z[(z % 3 != 0) & ((1 << e) - z*z <= LAST)]
        values = (1 << e) - z*z
        assert values.min() > max(WIDTHS)
        pixels = viewer(e, z).astype(bool)
        truth = np.array([bool(fmpz(int(n)).is_prime()) for n in values])
        assert np.array_equal(pixels, truth)
        # The same number may occur at several e. Hold out all target values.
        samples[e] = (z, pixels)
        if e < EXPONENTS[-1]:
            observed.update(map(int, values))
        else:
            print("Shared values between training and test", len(observed.intersection(values)))
        print("Power, visible positions, primes", e, len(z), int(pixels.sum()))

    held = EXPONENTS[-1]
    test_z = samples[held][0]
    excluded = (1 << held) - test_z*test_z
    for e in EXPONENTS[:-1]:
        z, pixels = samples[e]
        keep = ~np.isin((1 << e) - z*z, excluded)
        samples[e] = z[keep], pixels[keep]
    return samples


def columns(e, z, width):
    return z * pow(2, -(e//2), width) % width


def learn(samples, width):
    """Predict the missing columns from lit pixels alone."""
    counts = np.zeros(width, dtype=np.int64)
    for e in EXPONENTS[:-1]:
        z, pixels = samples[e]
        counts += np.bincount(columns(e, z[pixels], width), minlength=width)
    return np.flatnonzero(counts == 0)


def validate(samples):
    e = EXPONENTS[-1]
    z, pixels = samples[e]
    values = (1 << e) - z*z
    blocked = np.zeros(z.shape, bool)
    gaps = {p: learn(samples, p) for p in WIDTHS}
    split = sum(bool(len(pair)) for pair in gaps.values())
    print("Training positions, primes, widths, paired widths, empty columns",
          sum(len(samples[k][0]) for k in EXPONENTS[:-1]),
          sum(int(samples[k][1].sum()) for k in EXPONENTS[:-1]),
          len(WIDTHS), split, sum(map(len, gaps.values())))
    for p, pair in gaps.items():
        exact = [x for x in range(p) if (x*x - 2) % p == 0]
        assert pair.tolist() == exact
        assert len(pair) == 2*int(p % 8 in (1, 7))
        mark = np.isin(columns(e, z, p), pair)
        assert np.array_equal(mark, values % p == 0)
        blocked |= mark
        if p in (7, 17, 23, 47, 127, 251):
            print("Width, gaps, covered, cumulative", p, pair.tolist(),
                  int(mark.sum()), int(blocked.sum()))
    assert not (pixels & blocked).any()
    print("Predicted composites, candidates retained, primes retained, composites retained",
          int(blocked.sum()), int((~blocked).sum()), int(pixels.sum()),
          int((~blocked & ~pixels).sum()))
    p = 47
    for k, (x, prime) in samples.items():
        before = np.bincount(x[prime] % p, minlength=p)
        after = np.bincount(columns(k, x[prime], p), minlength=p)
        print("Power, raw gaps, aligned gaps", k, np.flatnonzero(before == 0),
              np.flatnonzero(after == 0))
    for a in gaps[p]:
        i = np.flatnonzero(columns(e, z, p) == a)[0]
        n = int(values[i])
        y, x = divmod(LAST - n, WIDTH)
        print("Column, z, n, top x, top y, cofactor", a, z[i], n, x, y, n//p)
    return blocked


def prize_example():
    """Two full-size strips, checked by reducing the original formula."""
    from grid_strip_lift import mirror_hits, valuation

    p = 16_777_199
    small = list(small_primes(LIMIT))
    assert all(p % prime for prime in small if prime*prime <= p)
    mirrors = {j for rows in mirror_hits().values() for j, _ in rows}
    root = 9_973_924
    assert root*root % p == 2
    center = -pow(2, -R, p) % p
    offset = root*pow(2, B, p) % p
    expected = {7_379_807: [40_934_205],
                12_378_717: [-121_838_875, -21_175_681, 113_041_911]}
    assert set(expected) == {(center+offset) % p, (center-offset) % p}
    for strip, labels in expected.items():
        first = strip - ((J+strip)//p)*p
        actual = [j for j in range(first, J+1, p) if j % 12 in COUNTS
                  and j not in mirrors and direct_flag(j, small) == 0]
        assert actual == labels
        for j in labels:
            assert valuation(p, j) == 1
            assert (pow(2, E, p) - (1 + j*pow(2, R, p))**2) % p == 0
        print("Prize divisor, label strip, new exclusions", p, strip, labels)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    validate(curves())
    prize_example()
