"""Check placements on the upper grid and overlap rates on fresh translations."""
from math import isqrt, prod

import numpy as np
from flint import fmpz

from grid_strip_holdout import LAST, ROWS, WIDTH, small_primes


TOP_LEFTS = (293_179_543, 308_044_073)
BOX = [(4_620*i, 2_886*j) for j in range(4) for i in range(4)]
CHECKPOINTS = (23, 47, 97, 251, 997, 23_170)
PRIMES = tuple(small_primes(CHECKPOINTS[-1]))


def position(value):
    y, x = divmod(LAST - value, WIDTH)
    return x, y


def allowed(labels, p):
    # At coordinate a = x + WIDTH*y every label decreases by exactly a.
    keep = np.ones(p, dtype=bool)
    keep[labels % p] = False
    return keep


def sieve(points):
    nx = WIDTH - max(x for x, y in points)
    ny = ROWS - max(y for x, y in points)
    last_origin = nx - 1 + WIDTH*(ny - 1)
    labels = np.array([LAST - x - WIDTH*y for x, y in points], dtype=np.int64)
    print(len(points), "points, valid origins", nx, "x", ny, "=", nx*ny)
    assert isqrt(LAST) <= CHECKPOINTS[-1]
    assert labels.min() - last_origin > 997
    assert len(set(labels)) == len(points)

    # Expand the admissible residues through 19, then clip repeats to the grid.
    residues = np.array([0], dtype=np.int64)
    period = 1
    for p in PRIMES:
        if p > 19:
            break
        expanded = (residues[:, None] + period*np.arange(p)).ravel()
        residues = expanded[allowed(labels, p)[expanded % p]]
        period *= p
    origins = np.concatenate([residues + offset for offset in range(0, last_origin + 1, period)])
    origins = origins[(origins <= last_origin) & (origins % WIDTH < nx)]

    for p in PRIMES:
        if p <= 19:
            continue
        if p <= 997:
            keep = allowed(labels, p)[origins % p]
        else:
            # A label equal to p is prime and must survive its own filter.
            values = labels - origins[:, None]
            keep = np.all((values % p != 0) | (values == p), axis=1)
        if len(origins) > 1 and keep.sum() == 1:
            print("unique at", p, "previous count", len(origins))
            for rejected in origins[~keep]:
                values = labels - rejected
                struck = values[(values % p == 0) & (values != p)]
                print("  excluded origin", position(int(LAST - rejected)), "factor of", struck.tolist())
        origins = origins[keep]
        if p in CHECKPOINTS or p == PRIMES[-1]:
            print("through", CHECKPOINTS[-1] if p == PRIMES[-1] else p, "surviving", len(origins))
    for origin in origins:
        assert all(fmpz(int(n)).is_prime() for n in labels - origin)
    return sorted(int(LAST - a) for a in origins)


def fresh_check(translation=600_000_000):
    """Sieve odd labels only, in ascending 4,620-wide strata for each row."""
    step = 4_620
    shift = TOP_LEFTS[1] - TOP_LEFTS[0]
    chunks = 400
    span = chunks*step
    print("Translation", translation)
    primes = tuple(small_primes(isqrt(translation + TOP_LEFTS[1] + 3200*step)))

    def odd_masks(low):
        assert low % 2 and low > LAST
        flags = bytearray([1])*(span//2)
        for p in primes[1:]:
            offset = (-low*pow(2, -1, p)) % p
            flags[offset::p] = bytes(len(range(offset, len(flags), p)))
            if p == 251:
                eligible = flags.copy()
        return [np.frombuffer(m, bool).reshape(chunks, step//2) for m in (eligible, flags)]

    results = {key: [] for key in ("raw", "odd", "target", "both")}
    context = np.zeros((800, step//2), dtype=np.uint8)
    final_row = []
    for row in range(4):
        first = translation + TOP_LEFTS[0] - 3*step - row*2_886*WIDTH
        for start in range(first, first + 3200*step, span):
            ok_s, s = odd_masks(start)
            ok_t, t = odd_masks(start + shift)
            matches = (s & t).sum(axis=1)
            index = (start-first)//(4*step)
            previous = context[index:index+chunks//4]
            if row < 3:
                previous += (s & t).reshape(chunks//4, 4, -1).sum(axis=1, dtype=np.uint8)
            else:
                pool = s & ok_t
                selected = pool & np.repeat(previous >= 2, 4, axis=0)
                final_row.append(np.stack([a.sum(axis=1) for a in
                                           (pool, selected, pool & t, selected & t)]))
            for key, mask in (("raw", None), ("odd", None), ("target", ok_t), ("both", ok_s & ok_t)):
                if mask is None:
                    size = step if key == "raw" else step//2
                    counts = (np.full(chunks, size), s.sum(axis=1), t.sum(axis=1))
                else:
                    counts = (mask.sum(axis=1), (s & mask).sum(axis=1), (t & mask).sum(axis=1))
                results[key].append(np.stack((*counts, matches)))

    results["last row"] = final_row
    # Independent full-width sieve totals from grid_twin_rectangles.fresh.
    expected_hits, expected_last, expected_both = {
        600_000_000: (258806, (133930, 10139, 65940, 4978), (1086436, 529954, 530122)),
        1_200_000_000: (242919, (128914, 8681, 61114, 4122), (1086803, 514555, 513986)),
        1_800_000_000: (235689, (127119, 8149, 59340, 3832), (1087336, 506724, 506182)),
        2_400_000_000: (230344, (125523, 7816, 57801, 3582), (1087702, 500592, 500814)),
    }[translation]
    summary = {}
    for key, pieces in results.items():
        n, s, t, hits = np.hstack(pieces)
        assert n.size == (3200 if key == "last row" else 12800) and n.min() > 1
        if key == "last row":
            assert (n.sum(), s.sum(), t.sum(), hits.sum()) == expected_last
        else:
            assert hits.sum() == expected_hits
            if key == "both":
                assert (n.sum(), s.sum(), t.sum()) == expected_both
        # Independent within-stratum permutations yield hypergeometric overlaps.
        mean = s*t/n
        sd = np.sqrt((mean*(1 - s/n)*(n - t)/(n - 1)).sum())
        print(key, "pool/source/target/hits", n.sum(), s.sum(), t.sum(), hits.sum(),
              "mean", mean.sum(), "ratio", hits.sum()/mean.sum(),
              "sd", sd, "z", (hits.sum() - mean.sum())/sd)
        summary[key] = (n.sum(), hits.sum(), mean.sum(), sd**2)
    return summary


def replication():
    """Keep the pairing reference local to each 4,620-label stratum."""
    shift = TOP_LEFTS[1] - TOP_LEFTS[0]
    span = 3200*4_620
    assert span < shift and shift+span < 2_886*WIDTH
    offsets = (600_000_000, 1_200_000_000, 1_800_000_000, 2_400_000_000)
    for start, following in zip(offsets, offsets[1:]):
        assert TOP_LEFTS[1]+start+span < TOP_LEFTS[0]+following-3*2_886*WIDTH-3*4_620
    runs = [fresh_check(start) for start in offsets]
    for key in runs[0]:
        pool, hits, mean, variance = np.sum([run[key] for run in runs], axis=0)
        print("Pooled", key, "eligible, hits, mean, ratio, z",
              int(pool), int(hits), mean, hits/mean, (hits-mean)/np.sqrt(variance))
    # Over a whole period, surviving both screens excludes one or two classes per prime.
    ratio = prod(p*(p-len({0, shift % p}))/(p-1)**2 for p in PRIMES if p <= 251)
    print("Small-prime screen overlap ratio over a complete period", ratio)


def main():
    matches = sieve(BOX)
    print("single top-left values", matches, "coordinates", list(map(position, matches)))
    assert matches == list(TOP_LEFTS)
    (x1, y1), (x2, y2) = map(position, TOP_LEFTS)
    offsets = [(0, y1 - y2), (x2 - x1, 0)]
    joint = [(x + dx, y + dy) for dx, dy in offsets for x, y in BOX]
    paired = sieve(joint)
    print("joint bounding origin", list(map(position, paired)))
    assert paired == [LAST - x1 - WIDTH*y2]
    replication()


if __name__ == "__main__":
    main()
