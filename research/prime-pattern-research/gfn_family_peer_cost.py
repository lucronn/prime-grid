"""Certify the exact critical work in a three-cost model and price net handoff savings."""

from contextlib import redirect_stdout
from fractions import Fraction

from gfn_family_four_handoff import BUDGET, campaign
from gfn_family_peer import BLOCKS, EPOCHS, dispatch, reduce_waits, requirements


def dot(counts, prices):
    i, f, c = counts
    inverse, forward, carry = prices
    return i*inverse + f*forward + c*carry


def path(jobs, prices, waits):
    """Break ties by the lexicographically greatest operation counts."""
    finish = []
    for node, peers in enumerate(waits):
        best = finish[node-BLOCKS] if node >= BLOCKS else (0, 0, 0, 0)
        for source in peers:
            best = max(best, finish[source])
        elapsed, i, f, c = best
        di, df, dc = jobs[node]
        finish.append((elapsed+dot(jobs[node], prices), i+di, f+df, c+dc))
    elapsed, *counts = max(finish[-BLOCKS:])
    assert dot(counts, prices) == elapsed
    return elapsed, tuple(counts)


def bound():
    _, epochs = dispatch()
    jobs = [(int(w & 3 == 2), int(w & 3 == 1), int(w >> 24 != 255))
            for row in epochs for w in row]
    raw = requirements(epochs)
    exact = reduce_waits(raw)
    adjacent = reduce_waits(raw, adjacent=True)
    # Extreme rays of the inverse-dominant region and four forward-dominant cones.
    inverse, both, carry = (1, 0, 0), (1, 1, 0), (0, 0, 1)
    one, nine, ten, forward = (0, 1, 1), (0, 9, 1), (0, 10, 1), (0, 1, 0)
    cones = [
        ((inverse, both, carry), (140, 2, 128), (140, 2, 128)),
        ((both, carry, one), (14, 128, 128), (14, 128, 128)),
        ((both, one, nine), (2, 140, 116), (14, 128, 128)),
        ((both, nine, ten), (2, 140, 116), (12, 130, 110)),
        ((both, ten, forward), (2, 140, 116), (2, 140, 10)),
    ]
    results = {}
    for rays, synchronized, local in cones:
        for prices in rays:
            if prices not in results:
                times = [dot(job, prices) for job in jobs]
                full = sum(max(times[e*BLOCKS:(e+1)*BLOCKS]) for e in range(EPOCHS))
                mandatory = path(jobs, prices, exact)[0]
                packed = path(jobs, prices, adjacent)[0]
                assert mandatory == packed <= full
                results[prices] = full, mandatory
            assert results[prices] == (dot(synchronized, prices), dot(local, prices))

        # An interior point exposes a single chain realizing the three ray bounds.
        interior = tuple(map(sum, zip(*rays, strict=True)))
        elapsed, counts = path(jobs, interior, exact)
        assert elapsed == dot(local, interior) and counts == local
        kinds = [max(jobs[start:start+BLOCKS], key=lambda job: dot(job, interior))
                 for start in range(0, len(jobs), BLOCKS)]
        assert tuple(map(sum, zip(*kinds, strict=True))) == synchronized
        print("Interior, grid counts, local chain", interior, synchronized, counts)
    saving, prices = max((Fraction(g-p, g), ray) for ray, (g, p) in results.items())
    assert prices == ten and saving == Fraction(106, 1516)
    print("Rays, grid and local work", results)
    print("Peak fractional work saving, prices", saving, prices)
    for prices in ((1, 1, 1), (2, 2, 1), (1, 1, 2), (622, 572, 409), (1217, 1100, 851)):
        times = [dot(job, prices) for job in jobs]
        full = sum(max(times[i:i+BLOCKS]) for i in range(0, len(jobs), BLOCKS))
        assert full == path(jobs, prices, exact)[0] == path(jobs, prices, adjacent)[0]
        print("Matched grid and peer work", prices, full)


def sensitivity():
    # Use the existing capacity proof for the 1,583 internal launches per interval.
    with redirect_stdout(None):
        low, high = campaign()
    assert BUDGET == Fraction("93490.705158")
    assert low < high
    needed = BUDGET/(100*low)
    print("T4 years per net microsecond", float(low), float(high))
    print("Net us for 1%, necessary and sufficient at fixed fees",
          float(BUDGET/(100*high)), float(needed))
    for probe in (Fraction("1.415535"), Fraction("2.055690")):
        gross = (EPOCHS-2)*probe  # One cooperative barrier resets all progress words.
        room = gross-needed
        print("Gross us, room for 1%, ns per boundary", float(gross), float(room),
              float(1000*room/(EPOCHS-1)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    bound()
    sensitivity()
