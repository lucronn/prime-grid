"""Can eight primes forecast a ninth on the Prime Grid lattice?"""
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_circle_certified import ANCHOR, Q, RESIDUE, verify
from grid_companion_powers import viewer_sieve
from grid_quadratic_transfer import COUNT, EXPONENT, MODULI, root
from grid_record_pixels import GRID, LAST, WIDTH
from grid_straight_transfer import MASK_HASH, STOP, remaining_mask
from grid_strip_holdout import BLOCK, PRIMES, Score

FACTORS = (7, 151)
MODULUS = 7*151
GAP = Q*MODULUS
SIDE = WIDTH//2
PER_LINE = 4232
CUTOFFS = (5, 251, 4096)


def first_in_class(residue, start):
    n = 1+MODULUS*((residue-1)*pow(MODULUS, -1, Q) % Q)
    return start+(n-start) % GAP


def views(starts):
    """Read progression pixels in increasing numerical order from the viewer."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    high = max(starts)+GAP*(PER_LINE-1)
    assert high < MODULUS**3
    raw = viewer_sieve(high, f"""
        const W={WIDTH}, C=(W-1)/2, both=true;
        {mapping}
        for(const first of {starts}) {{
            const high=first+{GAP}*({PER_LINE}-1);
            const flags=primeProgression(high,{PER_LINE},{GAP}).reverse();
            for(let i=0; i<flags.length; i++) {{
                const n=first+i*{GAP}, y=Math.floor(({LAST}-n)/W), x={LAST}-n-W*y;
                if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n)
                    throw Error("Grid reflection");
            }}
            process.stdout.write(flags);
        }}
    """)
    assert len(raw) == PER_LINE*len(starts)
    return np.frombuffer(raw, np.uint8).reshape(len(starts), PER_LINE)


def offset(step):
    dx = (-GAP*step+SIDE) % WIDTH-SIDE
    return dx, -(GAP*step+dx)//WIDTH


def corners(first, flags):
    """Enumerate admissible positive axes e < d. The predicted index is i+d+e."""
    length = len(flags)
    shifts = [offset(k) for k in range(length)]
    high = int.from_bytes(np.packbits(flags, bitorder="little"), "little")
    low = int.from_bytes(np.packbits(flags[::-1], bitorder="little"), "little")
    for i in np.flatnonzero(flags).tolist():
        x = (LAST-first-i*GAP) % WIDTH
        room = min(x, WIDTH-1-x)
        forward, backward = high >> i, low >> (length-1-i)
        pairs = forward & backward
        axes = pairs ^ 1
        while axes:
            bit = axes & -axes
            e = bit.bit_length()-1
            axes ^= bit
            ex, ey = shifts[e]
            if abs(ex) > room:
                continue
            # Both axes, the two corners at +/- (d-e), and the corner at -(d+e).
            options = axes & (pairs << e) & (backward >> e)
            while options:
                bit = options & -options
                d = bit.bit_length()-1
                options ^= bit
                if i+d+e >= length:
                    break
                dx, dy = shifts[d]
                if abs(dx)+abs(ex) <= room and dx*ey != dy*ex:
                    yield i, d, e


def confirm(first, flags, i, d, e):
    """Rebuild the eight observed coordinates from the integer pixel mapping."""
    def pixel(index):
        y, x = divmod(LAST-first-index*GAP, WIDTH)
        return x, y

    x, y = pixel(i)
    dx, dy = offset(d)
    ex, ey = offset(e)
    for a in (-1, 0, 1):
        for b in (-1, 0, 1):
            index = i+a*d+b*e
            assert pixel(index) == (x+a*dx+b*ex, y+a*dy+b*ey)
            if index < i+d+e:
                assert flags[index]


def visible(first, flags, completed, targets):
    assert first == 93_017 and len(flags) == (LAST-first)//GAP+1
    assert int(flags.sum()) == 988 and not flags[4::31].any()
    assert (LAST-first-4*GAP) % WIDTH == 5813
    assert len(completed) == 411
    print("Visible arrangements, distinct predictions, hits, completed", sum(targets.values()),
          len(targets), int(flags[list(targets)].sum()), len(completed))
    center = (ANCHOR-first)//GAP
    assert (center, 1984, 29) in completed
    assert offset(1984) == (0, -7680) and offset(29) == (-8456, -112)
    ns = [ANCHOR+GAP*(1984*i+29*j) for i in (1, 0, -1) for j in (1, 0, -1)]
    for n in ns:
        assert n % Q == RESIDUE and n % MODULUS == 1 and verify(n, FACTORS, 2)
        print("n, x, y", n, (LAST-n) % WIDTH, (LAST-n)//WIDTH)
    # Independently enumerate by iterating axis PAIRS, without bit packing.
    brute = Counter()
    for i in np.flatnonzero(flags).tolist():
        x = (LAST-first-GAP*i) % WIDTH
        room = min(x, WIDTH-1-x)
        axes = []
        for d in range(1, min(i+1, len(flags)-i)):
            if not (flags[i-d] and flags[i+d]):
                continue
            dx, dy = offset(d)
            if abs(dx) > room:
                continue
            for e, ex, ey in axes:
                if i-d-e < 0 or i+d+e >= len(flags):
                    continue
                if abs(dx)+abs(ex) > room or ex*dy == ey*dx:
                    continue
                if flags[i-d-e] and flags[i-d+e] and flags[i+d-e]:
                    brute[i+d+e] += 1
            axes.append((d, dx, dy))
    assert brute == targets


def evaluate(first, flags, scores, local_counts):
    numbers = first+GAP*np.arange(len(flags))
    reference = np.fromiter((fmpz(int(n)).is_prime() for n in numbers), dtype=np.uint8)
    assert np.array_equal(reference, flags)
    predictions = Counter()
    complete = []
    for i, d, e in corners(first, flags):
        confirm(first, flags, i, d, e)
        target = i+d+e
        predictions[target] += 1
        if flags[target]:
            complete.append((i, d, e))
    if first <= LAST:
        visible(first, flags, complete, predictions)
        return
    for target, weight in predictions.items():
        n = first+GAP*target
        for p in local_counts:
            local_counts[p] += weight*(n % p == 0)

    # Only count a predicted label once, even if many patterns reach it.
    selected = np.zeros(len(flags), dtype=bool)
    selected[list(predictions)] = True
    eligible = np.ones_like(selected)
    blocks = np.arange(0, len(flags), BLOCK)

    def split(mask):
        return np.add.reduceat(mask, blocks, dtype=np.int64)

    previous = 0
    for cut in CUTOFFS:
        for p in PRIMES:
            if p > cut:
                break
            if p > previous and GAP % p:
                start = -first*pow(GAP, -1, p) % p
                eligible[start::p] = False
        previous = cut
        assert not np.any(flags & ~eligible)
        scores[cut].add(split(eligible), split(eligible & selected), split(flags),
                        split(flags & selected))
    return sum(predictions.values()), len(complete)


def modular_check(total, counts):
    """Enumerate all local centers and directions, using one representative per slope."""
    for p, hits in counts.items():
        eligible = p-1  # the zero pair of directions
        lost = 0
        slopes = [(0, 1)]+[(1, j) for j in range(p)]
        for x, y in slopes:
            avoid = {(a*x+b*y) % p for a in (-1, 0, 1) for b in (-1, 0, 1)
                     if (a, b) != (1, 1)}
            eligible += (p-1)*(p-len(avoid))
            lost += (p-1)*int((x+y) % p not in avoid)
        assert eligible == (p-1)*(p*p-7*p+16)
        assert lost == (p-1)*(p-4)
        print("p, observed losses, local mean, unconditioned mean", p, hits,
              round(total*lost/eligible, 2), round(total/p, 2))
    for limit in CUTOFFS[1:]:
        ratio = prod(1-(3*p-16)/((p-1)*(p*p-7*p+16))
                     for p in PRIMES if p <= limit and GAP % p)
        print("Relative survival over full periods through", limit, ratio)


def scaled_lattice(eligible, saved, scale, used):
    """Retain a target only at the first scale predicting it."""
    step = scale*5*7*11*13
    offsets = sorted(step*(1984*i+29*j) for i in range(3) for j in range(3))
    last = offsets[-1]
    picks = Score()
    for start in range(last, COUNT, 2**18):
        end = min(start+2**18, COUNT)
        allowed = eligible[start:end] & ~used[start:end]
        bits = np.unpackbits(saved[start//8:(end+7)//8], bitorder="little")
        survivors = bits[start%8:start%8+end-start].astype(bool)
        assert not (survivors & ~eligible[start:end]).any()
        choose = allowed.copy()
        for shift in offsets[:-1]:
            choose &= eligible[start-last+shift:end-last+shift]
        picks.add(allowed.sum(), choose.sum(), (allowed & survivors).sum(), (choose & survivors).sum())
        used[start:end] |= choose
    return picks


def transfer():
    """Predict survival of the highest-index corner using only the eight earlier ones."""
    assert EXPONENT == 332_192_807 and COUNT == 2**26 and STOP == 17_873_999_521
    with redirect_stdout(StringIO()):
        raw = remaining_mask()
    assert sha256(raw).hexdigest() == MASK_HASH
    assert int.from_bytes(raw, "little").bit_count() == 4_790_479
    last = 2*(1984+29)*5*7*11*13
    assert 3*last < COUNT < 4*last
    saved = np.frombuffer(raw, np.uint8)
    eligible = np.ones(COUNT, dtype=bool)
    for p in MODULI:
        eligible[root(p)::p] = False
        if p not in (251, 4093):
            continue
        used = np.zeros(COUNT, dtype=bool)
        for scale in (1, 2, 3):
            picks = scaled_lattice(eligible, saved, scale, used)
            picks.report(f"Eight earlier labels and target through {p}, scale {scale}")
    print("Full-period loss ceiling beyond the saved screen", 8/(STOP-7))


def run():
    assert WIDTH == MODULUS*31 and GAP == 126_840
    assert ANCHOR == 93_017+GAP*2185
    residues = [r for r in range(Q) if gcd(r, Q) == 1]
    starts = [first_in_class(RESIDUE, 1), first_in_class(RESIDUE, LAST+1)]
    starts += [first_in_class(r, LAST+1) for r in residues if r != RESIDUE]
    assert len({a % GAP for a in starts[1:]}) == 32
    assert min(starts[1:]) > LAST and max(starts[1:]) <= LAST+GAP
    scores = {cut: Score() for cut in CUTOFFS}
    local_counts = dict.fromkeys((11, 13, 17, 19, 23, 29, 31), 0)
    rows = views(starts)
    total, complete = 0, 0
    start = process_time()
    for index, (first, flags) in enumerate(zip(starts, rows, strict=True)):
        if index == 0:
            evaluate(first, flags, None, None)
            continue
        attempts, hits = evaluate(first, flags, scores, local_counts)
        total += attempts
        complete += hits
        if index == 1 or index == len(starts)-1:
            print("Extension rows, arrangements, completions", index, total, complete)
            for cut, score in scores.items():
                print("Cut, population, primes, predicted, hits, matched mean, ratio", cut,
                      score.eligible, score.positives, score.picks, score.hits,
                      round(score.expected, 4), round(score.hits/score.expected, 6))
    modular_check(total, local_counts)
    print("CPU s for the Python comparisons", process_time()-start)
    transfer()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    run()
