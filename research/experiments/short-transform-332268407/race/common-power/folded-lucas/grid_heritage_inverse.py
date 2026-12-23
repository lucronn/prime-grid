"""Check the 2,310 overlap after screening both endpoints or only the destination."""
from math import sqrt

import numpy as np
from flint import ctx

from grid_census_diagonal import BLOCK, GAP, SPAN, STEP, WIDTH, holdout
from grid_full_score import BASE, EXTRA, LENGTH, SOURCE, labels, pair_stats, panel, strike
from grid_heritage_shift import viewer_sample
from grid_strip_holdout import Score

FIRST = 327_681
PANELS = 8


def confirm():
    inverses = [(p, pow(STEP, -1, p)) for p in EXTRA]
    rng = np.random.default_rng(GAP)
    total = Score()
    deeper_count = deeper_hits = 0
    for index in range(PANELS):
        start = FIRST + LENGTH * index
        lines, targets, sources, groups = panel(start)
        assert np.all(np.abs(targets - sources) == GAP)
        assert min(targets.min(), sources.min()) > (start - 1) * STEP
        assert max(targets.max(), sources.max()) < (start + LENGTH) * STEP
        source_prime, target_prime = labels(sources), labels(targets)
        direct = pair_stats(groups, source_prime, target_prime)
        for key in vars(total):
            setattr(total, key, getattr(total, key) + getattr(direct, key))
        # Take all destinations across from a screened composite. Compare
        # the same number of picks from the deeper destination screen.
        picks = direct.eligible - direct.picks
        deeper = np.concatenate([strike(b, inverses)[indices] for _, b, indices in lines])
        assert deeper[target_prime].all() and picks <= int(deeper.sum())
        chosen = rng.permutation(np.flatnonzero(deeper))[:picks]
        hits = int(target_prime[chosen].sum())
        print("First row, inverse picks, inverse hits, sieve hits",
              start, picks, direct.positives - direct.hits, hits)
        deeper_count += int(deeper.sum())
        deeper_hits += hits
    raw, check = holdout(SOURCE, FIRST, FIRST + PANELS * LENGTH - 1)
    assert raw.eligible == PANELS * LENGTH * SPAN * 2
    for key in vars(total):
        assert abs(getattr(total, key) - getattr(check, key)) < 1e-7
    inverse_picks = total.eligible - total.picks
    inverse_hits = total.positives - total.hits
    inverse_expected = total.positives - total.expected
    assert (total.eligible, total.picks, total.positives, total.hits) == (
        1_326_959, 673_282, 673_262, 341_306)
    assert round(inverse_expected, 4) == 331_663.7510
    assert (deeper_count, deeper_hits) == (1_120_597, 392_506)
    print("Inverse picks, hits, expected, reference SD, relative excess",
          inverse_picks, inverse_hits, inverse_expected, sqrt(total.variance),
          inverse_hits / inverse_expected - 1)
    print("Destination survivors, hits on same budget", deeper_count, deeper_hits)
    print("Yield for inverse, all, destination screen",
          inverse_hits / inverse_picks, total.positives / total.eligible, deeper_hits / inverse_picks)


def destination_only():
    """Test the fixed overlap after screening just the candidate on four new panels."""
    first = FIRST + PANELS * LENGTH
    stop = first + 4 * LENGTH
    assert (first, stop) == (458_753, 524_289)
    inverses = [(p, pow(STEP, -1, p)) for p in BASE + EXTRA]
    assert BASE[0] == 3 and EXTRA[-1] == 2657 and STEP == 32768

    def counts(groups):
        return np.bincount(groups, minlength=LENGTH // BLOCK)

    total = Score()
    residues = set()
    for line in range(SOURCE, SOURCE + SPAN):
        offset = line - (WIDTH - 1)
        for sign in (-1, 1):
            source = 1 + sign * offset
            target = source + sign * GAP
            residues.update((source % STEP, target % STEP))
            if target % 2 == 0:
                continue
            for row in range(first, stop, LENGTH):
                start = row * STEP + target
                indices = np.flatnonzero(strike(start, inverses))
                destinations = start + STEP * indices
                prime_source = labels(destinations - sign * GAP)
                prime_target = labels(destinations)
                blocks = indices // BLOCK

                total.add(counts(blocks), counts(blocks[prime_source]),
                          counts(blocks[prime_target]), counts(blocks[prime_source & prime_target]))
    assert len(residues) == 4 * SPAN
    assert (total.eligible, total.picks, total.positives, total.hits) == (
        1_405_869, 280_895, 836_431, 167_103)
    assert round(total.expected, 6) == 167_162.475628
    assert round(sqrt(total.variance), 6) == 229.760663
    print("First and last index, raw pairs", first, stop - 1, (stop - first) * 2 * SPAN)
    total.report("Destination screened through 2,657")
    print("Yield with prime source, all, composite source",
          total.hits / total.picks, total.positives / total.eligible,
          (total.positives - total.hits) / (total.eligible - total.picks))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    initial, _, _ = viewer_sample(FIRST - LENGTH)
    assert initial.hits == 42_923 and round(initial.expected, 4) == 43_260.7432
    confirm()
    destination_only()
