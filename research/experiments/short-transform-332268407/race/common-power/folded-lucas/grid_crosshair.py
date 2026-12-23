"""Rank eight-ray prime patterns, check disjoint new rows and test a large sieve stage."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz
import numpy as np

from grid_companion_powers import viewer_sieve
from grid_joint_diagonals import exclusion_bits
from grid_scalar_double import SIZE, masks
from grid_strip_holdout import Score, small_primes
from mersenne_grid_selection import GRID, WIDTH, LAST
from proth_eta import EXPONENT

AXES = (1, WIDTH, WIDTH-1, WIDTH+1)
MAX_STEP = 1024
CUTOFF = 251
PRIMES = tuple(small_primes(CUTOFF))[2:]
TINY = tuple(small_primes(CUTOFF))[1:]
MIN_PICKS = 2000
THRESHOLD = 3
TRAIN = 1 << 18
LOW = LAST - 10000*WIDTH + 2
STEP = 990
EXAMPLES = (419875217, 430530473)
DIVISORS = (3, 5, 7, 11, 31, 43, 127, 151)
WHEEL = 2*prod(DIVISORS)
CLEAN_HASH = "949def9460d320dda26c5d9f6a386e41293465ec3ab2a3ea634b7afd0499ffca"


def offsets(d):
    return tuple(d*a*sign for a in AXES for sign in (-1, 1))


def strip(lo, size, d):
    """The viewer's actual odd pixels, increasing from lo, with room for all arms."""
    margin = d*(WIDTH+1)//2
    start = lo-2*margin
    high = lo+2*(size-1+margin)
    assert start > isqrt(high) and start & 1 and high < 2**32
    count = size+2*margin
    raw = viewer_sieve(high, f"""
    process.stdout.write(primeProgression(last, {count}, 2).reverse());
    """)
    assert len(raw) == count
    return np.frombuffer(raw, np.uint8), margin


def arm_count(bits, margin, size, d):
    count = np.zeros(size, np.uint8)
    for delta in offsets(d):
        start = margin+delta//2
        count += bits[start:start+size]
    return count


def scan(low=LOW, interval=2):
    bits, margin = strip(low, TRAIN, MAX_STEP)
    values = low+2*np.arange(TRAIN)
    x = (LAST-values) % WIDTH
    interior = (x >= MAX_STEP) & (x < WIDTH-MAX_STEP)
    center = bits[margin:margin+TRAIN]
    assert len(center) == TRAIN
    if interval == 2:
        assert values[-1]+2*margin <= LAST or low-2*margin > LAST+3*STEP*WIDTH
    screen = np.ones(TRAIN, bool)
    for p in TINY:
        screen[(-low*pow(2, -1, p)) % p::p] = False
    assert np.all(screen[center != 0])
    adjusted = []
    rows = []
    for d in range(interval, MAX_STEP+1, interval):
        count = arm_count(bits, margin, TRAIN, d)
        select = (count >= THRESHOLD) & interior
        picks = int(select.sum())
        hits = int((select & center).sum())
        if picks >= MIN_PICKS:
            rows.append((hits/picks, d, hits, picks))
            adjusted.append((hits/int((select & screen).sum()), d))
    rows.sort(reverse=True)
    if interval == 30:
        return rows
    print("Search, eligible, prime centers, qualifying radii", int(interior.sum()),
          int((center & interior).sum()), len(rows))
    assert len(rows) == 512
    assert {row[1] for row in rows[:34]} == set(range(30, MAX_STEP+1, 30))
    assert rows[33][0] > rows[34][0]
    if low == LOW:
        assert rows[0][1:] == (STEP, 6560, 28707)
    print("First, last multiple of 30, best other", rows[0], rows[33], rows[34])
    print("Screened, top 34 multiples of 30, mean rates inside and outside group",
          sum(d % 30 == 0 for _, d in sorted(adjusted, reverse=True)[:34]),
          *(float(np.mean([r for r, d in adjusted if (d % 30 == 0) == match]))
            for match in (True, False)))
    return rows


def timing():
    """Compare fresh viewer runs, including Node startup and pixel generation."""
    elapsed = {2: [], 30: []}
    for i, base in enumerate((-10000, 6000, 10000)):
        rankings = {}
        for step in ((2, 30) if i % 2 == 0 else (30, 2)):
            start = perf_counter()
            rankings[step] = scan(LAST+base*WIDTH+2, step)
            elapsed[step].append(perf_counter()-start)
        assert rankings[30] == rankings[2][:34]
    print("Full, multiples-of-30 seconds per strip", elapsed)
    print("Total timing ratio", sum(elapsed[2])/sum(elapsed[30]))


def check_map():
    """Cross-check the signs on both halves using the viewer's coordinate equation."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    raw = viewer_sieve(LAST, f"""
    const both=true, W={WIDTH}, C=(W-1)/2, d={STEP};
    {mapping}
    for(const y of [10000,-1-d,-2*d]) {{
      for(let x=d; x<W-d; x+=37) {{
        const center=numberAt(x,y);
        for(const dx of [-d,0,d]) for(const dy of [-d,0,d]) {{
          const value=center-dx-W*dy;
          if(numberAt(x+dx,y+dy)!==value || numberAt(2*C-x-dx,2*C-y-dy)!==value)
            throw Error("Cell mismatch");
        }}
      }}
    }}
    for(const n of {list(EXAMPLES)}) {{
        const x=(last-n)%W, y=Math.floor((last-n)/W);
        for(const dy of [-d, 0, d]) {{
            const high=numberAt(x-d,y+dy);
            const cells=primeProgression(high,3,d);
            for(let j=0; j<3; j++) {{
                const cx=x+(j-1)*d, cy=y+dy;
                const value=numberAt(cx,cy);
                if(value!==high-j*d || numberAt(2*C-cx,2*C-cy)!==value)
                    throw Error("Arm mismatch");
                console.log(cx,cy,value,cells[j]);
            }}
        }}
    }}
    """)
    positions = np.fromstring(raw.decode(), dtype=np.int64, sep=" ").reshape(2, 9, 4)
    for group, n in zip(positions, EXAMPLES):
        assert n % 24 == 17 and all(n % p for p in TINY)
        assert group[4, 2] == n
        assert sorted(group[:, 2]-n) == sorted((0, *offsets(STEP)))
        for x, y, value, bit in group:
            assert value == LAST-WIDTH*y-x
            assert bool(fmpz(int(value)).is_prime()) == bit == (value != EXAMPLES[1])
    assert EXAMPLES[1] == 3571*120563
    assert WHEEL == 59_050_393_710
    assert prod({int(p) for v in offsets(STEP) for p, _ in fmpz(abs(v)).factor()}) == WHEEL
    return positions


def independently_sieve(start, count):
    """Increasing odd integers. Start strikes at the first odd multiple in range."""
    end = start+2*(count-1)
    assert start > isqrt(end)
    free = np.ones(count, np.uint8)
    screen = None
    for p in small_primes(isqrt(end)):
        if p == 2:
            continue
        multiple = (start+p-1)//p
        if multiple % 2 == 0:
            multiple += 1
        free[(multiple*p-start)//2::p] = 0
        if p == CUTOFF:
            screen = free.copy()
    return free, screen


def measure(score, block, use, select, actual):
    def totals(mask):
        return np.bincount(block[mask], minlength=int(block.max())+1)

    score.add(totals(use), totals(use & select), totals(use & actual),
              totals(use & select & actual))


def holdout():
    """Keep the middle tile of each disjoint 3x3 group across 2,970 new rows."""
    d = STEP
    lo = LAST+d*WIDTH+2
    size = d*WIDTH//2
    prime, margin = strip(lo, size, d)
    check, screen = independently_sieve(lo-2*margin, len(prime))
    assert np.array_equal(prime, check)
    del check
    assert (WIDTH//(3*d), WIDTH % (3*d)) == (11, 97)
    counts = arm_count(prime, margin, size, d)
    clears = arm_count(screen, margin, size, d)
    scores = [Score() for _ in range(3)]
    hist = np.zeros((9, 4), np.int64)
    wheel_count = 0
    perfect = []
    for y in range(d+1, 2*d+1):
        x = np.arange(d+(y % 2), 2*d, 2, dtype=np.int32)
        x = (x + 3*d*np.arange(11)[:, None]).ravel()
        n = LAST+y*WIDTH-x
        assert (x+d < WIDTH).all() and (n % 2 == 1).all()
        assert min(n)-max(offsets(d)) > LAST
        idx = (n-lo)//2
        assert min(idx) >= 0 and max(idx) < size
        block = x//(3*d)
        center = prime[margin+idx].astype(bool)
        clean = screen[margin+idx].astype(bool)
        wheel = np.ones_like(clean)
        for p in DIVISORS:
            wheel &= n % p != 0
        wheel_count += int(wheel.sum())
        assert np.all(~center | wheel)
        neighbors = counts[idx]
        picks = neighbors >= THRESHOLD
        assert np.all(wheel[neighbors == 8])
        proxy = clears[idx] >= THRESHOLD
        assert np.all(~picks | proxy)
        all_cells = np.ones_like(clean)
        measure(scores[0], block, all_cells, picks, center)
        measure(scores[1], block, clean, picks, center)
        measure(scores[2], block, clean, proxy, center)
        for j, valid in enumerate((all_cells, center, clean, proxy & clean)):
            hist[:, j] += np.bincount(neighbors[valid], minlength=9)
        for j in np.flatnonzero(neighbors == 8):
            m = int(n[j])
            assert all(fmpz(m+v).is_prime() for v in offsets(d))
            assert bool(fmpz(m).is_prime()) == center[j]
            assert all(m % p for p in TINY) == clean[j]
            perfect.append((m, [(int(p), e) for p, e in fmpz(m).factor()]))
        # Recalculate one crosshair in each tile row via independent primality tests.
        j = (997*y) % len(n)
        m = int(n[j])
        assert (gcd(m, WHEEL) == 1) == wheel[j]
        assert bool(fmpz(m).is_prime()) == center[j]
        assert sum(bool(fmpz(m+v).is_prime()) for v in offsets(d)) == neighbors[j]
    for name, score in zip(("Raw", "Screened", "Screened proxy"), scores):
        score.report(name)
    print("Neighbor count from zero up, centers, prime, clear, clear with proxy", hist.tolist())
    print("Perfect crosses", perfect)
    print("Survivors of the eight-arm wheel", wheel_count)
    assert wheel_count == 2087493
    assert scores[0].hits == scores[1].hits
    assert scores[0].eligible == d*d*11//2
    assert (scores[0].picks, scores[0].hits) == (563864, 119513)
    assert (scores[1].eligible, scores[1].picks) == (1081498, 242435)
    assert (scores[2].hits, scores[2].picks) == (378648, 766529)
    assert tuple(hist[8]) == (14, 6, 9, 9)
    return scores, hist, perfect


def candidate_masks(path):
    if path is None:
        with TemporaryDirectory() as folder:
            clean, _ = masks(folder)
    else:
        clean = np.frombuffer(path.read_bytes(), np.uint8)
    assert sha256(clean).hexdigest() == CLEAN_HASH
    return clean, exclusion_bits()


def prize(path):
    """Test the small-divisor version against previously computed large factors."""
    start = perf_counter()
    clean, eliminated = candidate_masks(path)
    roots = {}
    wheel_roots = {}
    # All nine values are 2 mod 3. Only primes above three have a moving root.
    assert pow(2, EXPONENT-1, 3) == 1 and STEP % 6 == 0
    for p in PRIMES:
        scale = pow(2, EXPONENT-1, p)
        inverse = pow(3*scale, -1, p)
        roots[p] = tuple((-(1+scale+delta)*inverse) % p for delta in offsets(STEP))
        if p in DIVISORS:
            wheel_roots[p] = (-(1+scale)*inverse) % p
            assert wheel_roots[p] in roots[p]
    assert set(wheel_roots) == set(DIVISORS)-{3}
    score = Score()
    hist = np.zeros((9, 2), np.int64)
    digest = sha256()
    size = 1 << 20
    for start_label in range(0, SIZE, size):
        part = slice(start_label//8, (start_label+size)//8)
        eligible = np.unpackbits(clean[part], bitorder="little")
        idx = np.flatnonzero(eligible)
        for p, root in wheel_roots.items():
            assert not eligible[(root-start_label) % p::p].any()
        neighbors = np.zeros(size, np.uint8)
        flags = np.empty(size, np.uint8)
        for i in range(8):
            flags.fill(1)
            for p, shifts in roots.items():
                flags[(shifts[i]-start_label) % p::p] = 0
            neighbors += flags
        counts = neighbors[idx]
        picks = counts >= THRESHOLD
        digest.update(np.packbits(picks, bitorder="little"))
        for j in range(0, len(idx), 4096):
            u = start_label+int(idx[j])
            residues = [(1+(3*u+1)*pow(2, EXPONENT-1, p)) % p for p in TINY]
            expected = sum(all((r+delta) % p for r, p in zip(residues, TINY))
                           for delta in offsets(STEP))
            assert counts[j] == expected
        free = np.unpackbits(eliminated[part], bitorder="little")[idx] == 0
        measure(score, idx//32768, np.ones_like(free), picks, free)
        hist[:, 0] += np.bincount(counts, minlength=9)
        hist[:, 1] += np.bincount(counts[free], minlength=9)
    assert score.eligible == 11650396 and score.positives == 9595470
    score.report("34-bit survival")
    print("Neighbor count from zero up, 28 and 34 bits", hist.tolist())
    print("Selections hash", digest.hexdigest(), "seconds including checks", perf_counter()-start)
    assert digest.hexdigest() == "2968e8debc137665c04c821694c69e58a8336b8d917bea08f70a2872c528242d"
    assert (score.picks, score.hits) == (8259096, 6801642)
    return score, hist


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--clean", type=Path, help="Reuse the verified 28-bit eligible mask")
    parser.add_argument("--quick-row", type=int, metavar="Y",
                        help="Scan multiples of 30 only, starting above upper grid row Y")
    args = parser.parse_args()
    ctx.threads = 1
    if not __debug__:
        raise RuntimeError("Use assertions")
    if args.quick_row is not None:
        low = LAST-args.quick_row*WIDTH
        low += 1+low % 2
        margin = MAX_STEP*(WIDTH+1)
        if low-margin <= isqrt(LAST) or low+2*(TRAIN-1)+margin > LAST:
            parser.error("Choose a row with room for the full crosshairs and sample, e.g. 10000")
        print("Step   Prime centers   Picks    Prime rate")
        for rate, d, hits, picks in scan(low, 30):
            print(f"{d:4}   {hits:13,}   {picks:6,}   {rate:8.3%}")
        return
    timing()
    check_map()
    holdout()
    prize(args.clean)


if __name__ == "__main__":
    main()
