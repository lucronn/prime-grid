"""Enumerate straight ten-prime tracks, then replay both halves in Prime Grid."""
from math import gcd, lcm
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_record_pixels import GRID, LAST, WIDTH, viewer_rows
from grid_strip_holdout import small_primes

COUNT = 10
DIVISORS = range(1, COUNT+1)
SCALE = lcm(*DIVISORS)
LIMIT = 251
PRIMES = tuple(small_primes(LIMIT))
MOVES = np.arange(-10, 11, 2)


def possible_shifts(offsets, low, high):
    """Sieve A on an entire period through 23, then on the remaining primes."""
    # Handle a possible equality to a sieving prime separately.
    exceptional = range(low, min(low+LIMIT-1, high+1))
    shifts = np.zeros(1, dtype=np.int64)
    period = 1
    for p in PRIMES:
        if p > 23:
            break
        lifted = np.arange(p)[:, None]*period + shifts
        shifts = lifted[~np.isin(lifted % p, -offsets % p)]
        period *= p
    assert period == 223_092_870
    copies = range(low//period*period, high+1, period)
    shifts = np.concatenate([shifts+start for start in copies])
    shifts = shifts[(low+LIMIT-1 <= shifts) & (shifts <= high)]
    for p in PRIMES:
        if p > 23:
            shifts = shifts[~np.isin(shifts % p, -offsets % p)]
    return exceptional, shifts.tolist()


def tracks():
    """Include either sign of the span, and anchors outside the grid."""
    assert WIDTH == 32767 and LAST == 536838145 and SCALE == 2520
    assert 10*lcm(SCALE, 11)*(WIDTH-1)//11 > LAST-2
    hits = []
    spans = placements = screened = exceptions = 0
    for step in (WIDTH, WIDTH-1, WIDTH+1):
        largest = (LAST-2)*10//(9*step*SCALE)
        assert largest == 7
        for sign in (1, -1):
            for j in range(1, largest+1):
                span = sign*step*SCALE*j
                offsets = np.array([span//d for d in DIVISORS])
                low, high = int(2-min(offsets)), int(LAST-max(offsets))
                assert sorted(offsets % 11) == list(DIVISORS)
                spans += 1
                placements += high-low+1
                exceptional, survivors = possible_shifts(offsets, low, high)
                exceptions += len(exceptional)
                screened += len(survivors)
                for anchor in [*exceptional, *survivors]:
                    values = (anchor+offsets).tolist()
                    if all(fmpz(n).is_prime() for n in values):
                        assert min(values) > LIMIT and anchor % 11 == 0
                        hits.append((anchor, span, step-WIDTH, values))
    assert (spans, placements, len(hits)) == (42, 10_062_188_640, 22)
    print("Signed spans, shifts, small exceptions tested, survivors, tuples",
          spans, placements, exceptions, screened, len(hits))
    return hits


def read_pixels(hits):
    """Use the installed viewer for the geometry and all of the shifted flags."""
    html = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = html[html.index("function at(n,"):html.index("function changeInNumber(")]
    tours = html[html.index("const tenTracks="):html.index("const scalePatterns=")]
    raw = viewer_rows(f"""
    const W={WIDTH}, C=(W-1)/2, rowCount=W, both=true, downward=false;
    const format=String;
    {mapping}
    {tours}
    const hits={[list(hit) for hit in hits]!r};
    const seen=new Set();
    for (const [anchor,span,dx,values] of hits) {{
      const points=values.map(n=>at(n,false));
      const straight=points.every(p=>p.x-points[0].x===dx*(p.y-points[0].y));
      const tour=tenTracks.find(t=>t.anchor===anchor);
      if(straight!==Boolean(tour)) throw Error("Geometry and tours disagree");
      for (const [i,n] of values.entries()) {{
        const x=Math.floor(points[i].x), y=Math.floor(points[i].y);
        if (numberAt(x,y)!==n || numberAt(W-1-x,W-1-y)!==n) throw Error("Bad reflection");
        if (!primeProgression(n,1,1)[0]) throw Error("Composite on track");
        if (!straight) continue;
        if (tour.primes[i]!==n || x<10 || x+10>=W || y>=C) throw Error("Bad tour");
        for (let s=-10;s<=10;s+=2) {{
          if(numberAt(x-s,y)!==n+s || numberAt(W-1-x+s,W-1-y)!==n+s)
            throw Error("Shifted pixel mismatch");
        }}
        process.stdout.write(primeProgression(n+10,11,2).reverse());
        seen.add(anchor);
      }}
    }}
    if (seen.size!==tenTracks.length) throw Error("Unexpected track");
    """)
    straight = []
    for anchor, span, dx, row in hits:
        ys, xs = np.divmod(LAST-np.array(row), WIDTH)
        if np.all(np.diff(xs) == dx*np.diff(ys)):
            straight.append((anchor, span, dx, row))
    assert len(straight) == 18 and gcd(*(a for a, *_ in straight)) == 11
    assert [sum(dx == m for _, _, dx, _ in straight) for m in (0, -1, 1)] == [4, 6, 8]
    flags = np.frombuffer(raw, dtype=np.uint8).reshape(len(straight), COUNT, -1)
    flags = flags.transpose(0, 2, 1).astype(bool)
    labels = np.array([row for *_, row in straight])[:, None, :] + MOVES[:, None]
    assert flags.shape == labels.shape
    for n, flag in zip(labels.flat, flags.flat, strict=True):
        assert bool(fmpz(int(n)).is_prime()) == flag
    blocked = labels % 11 == 0
    assert np.all(blocked.sum(axis=2) == (MOVES != 0))
    assert not (flags & blocked).any() and flags[:, MOVES == 0].all()
    assert np.all(blocked.sum(axis=1) == 1)
    print("Straight tracks, distinct shifted labels, expected losses by 11",
          len(straight), len(np.unique(labels)), blocked.sum())
    for (anchor, span, dx, values), grid in zip(straight, flags, strict=True):
        print("Anchor, span, slope, endpoints, neighboring prime counts",
              anchor, span, dx, values[0], values[-1], grid.sum(axis=1).tolist())
    return straight, flags, blocked


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    read_pixels(tracks())
    print("Parent process CPU seconds", process_time()-start)
