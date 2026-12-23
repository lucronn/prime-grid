"""Overlay eight copies of the HTML grid and verify the projected exclusions."""
from hashlib import sha256
from math import expm1, log, log1p
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_octic import COUNT, FIRST, GRID, LAST, R, STEP, WIDTH, value
from grid_octic_strips import PRIME_HASH, SURVIVOR_HASH, solve

HEIGHT = 16_320
PERIOD = WIDTH*HEIGHT
LAYERS = 8
END = PERIOD*LAYERS
SLOTS = PERIOD//24
PIXEL_HASH = "d57c629999aa25d0b2cb14536e69c8407a41e3eecf200f1465ce4e3cc3b213f1"
MASK_HASH = "298205342bb079feaecb2dc7a8bdff852ed9ab746286b78c9108d33a989f737c"
ARCHIVE = Path(__file__).with_suffix(".bits")


def slots(p):
    """Two eligible positions per 48 consecutive integers."""
    return 2*(p//48)+(p % 48 == 7)


def labels(s):
    return 48*(s//2)+1+6*(s % 2)


def pixel(n):
    y, x = divmod(LAST-n, WIDTH)
    return x, y


def overlay(path):
    """Merge two sorted progressions per layer. Store the primes on disk."""
    assert PERIOD % 48 == PERIOD % STEP == 0 and PERIOD < LAST and END < 2**32
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    stack = np.zeros(SLOTS, np.uint8)
    with path.open("wb") as primes:
        for layer in range(LAYERS):
            # Extend the viewer's table of small primes through sqrt(high).
            high = (layer+1)*PERIOD
            raw = viewer_sieve(high, f"""
                const W={WIDTH}, C=(W-1)/2, both=true, size={SLOTS//2};
                {mapping}
                const ones=primeProgression(last-47,size,48);
                const sevens=primeProgression(last-41,size,48);
                const buf=Buffer.allocUnsafe(8*size);
                let used=0;
                function emit(p){{
                    if(p<=7) return;
                    const n=p-{layer*PERIOD};
                    const x=({LAST}-n)%W, y=Math.floor(({LAST}-n)/W);
                    if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n) throw Error("pixel");
                    buf.writeUInt32LE(p,used);
                    used+=4;
                }}
                for(let i=size-1;i>=0;i--){{
                    if(ones[i]) emit(last-47-48*i);
                    if(sevens[i]) emit(last-41-48*i);
                }}
                process.stdout.write(buf.subarray(0,used));
            """)
            row = np.frombuffer(raw, "<u4")
            base = row-layer*PERIOD
            assert np.all(row[1:] > row[:-1]) and 0 < base[0] < base[-1] < PERIOD
            position = slots(base)
            assert np.array_equal(labels(position), base)
            stack[position] |= 1 << layer
            primes.write(raw)
            print("Layer, eligible primes", layer, len(row))
    return stack


def check_exclusions(hits):
    """Recompute the norm for every new witness directly in unsigned arithmetic."""
    for start in range(0, len(hits), 32_768):
        j, p = hits[start:start+32_768].astype(np.uint64).T
        assert np.all((LAST < p) & (p < END)) and np.all(j < COUNT)
        d = np.ones(len(p), np.uint64)
        for bit in bin(R)[2:]:
            d = d*d % p
            if bit == "1":
                d = 2*d % p
        t = (FIRST+STEP*j)*d % p
        square = t*t % p
        a = (2*t+p-square) % p
        b = (1+2*p-2*square) % p
        aa = a*a % p
        x = (aa + b*b % p) % p
        assert np.all((x*x % p + 3*(aa*aa % p)) % p == 0)


def screen(primes, directory):
    """Check the entire previous range before applying the new hits."""
    assert len(primes) == 25_313_518 and sha256(primes).hexdigest() == PIXEL_HASH
    first = np.searchsorted(primes, LAST+1)
    assert sha256(primes[:first]).hexdigest() == PRIME_HASH
    mask, hits = solve(primes, directory)
    bound = np.searchsorted(hits[:, 1], LAST+1)
    mask[hits[:bound, 0]] = 0
    assert sha256(mask).hexdigest() == SURVIVOR_HASH
    fresh = hits[bound:]
    check_exclusions(fresh)
    assert np.all(mask[fresh[:, 0]])
    mask[fresh[:, 0]] = 0
    assert mask.sum() == 6_072_399-len(fresh)
    assert sha256(mask).hexdigest() == MASK_HASH
    print("Old survivor count, new exclusions, final count", 6_072_399, len(fresh), mask.sum())
    print("Mask SHA-256", sha256(mask).hexdigest())
    print("Eligible primes, SHA-256", len(primes), sha256(primes).hexdigest())
    loss = 0.0
    for layer in range(1, LAYERS):
        stop = np.searchsorted(primes, (layer+1)*PERIOD)
        loss += np.log1p(-8.0/primes[first:stop]).sum()
        count = np.searchsorted(fresh[:, 1], (layer+1)*PERIOD)
        print("Layer, new exclusions to date, survivors", layer, count, 6_072_399-count)
        first = stop
    retention = np.exp(loss)
    old_rate = -expm1(-log(2)/4_457_949)
    print("Modeled retention, actual, new median", retention, mask.sum()/6_072_399,
          round(-log(2)/log1p(-old_rate/retention)))
    return mask, fresh


def holdout(primes, stack, fresh):
    """Use only layers 0 to 3 to score primes in 4 to 7, controlling for 1/p."""
    score = np.bitwise_count(stack & 15)
    counts = np.zeros(5, dtype=np.int64)
    weights = np.zeros(5)
    for layer in range(4, LAYERS):
        start, stop = np.searchsorted(primes, [layer*PERIOD, (layer+1)*PERIOD])
        for i in range(start, stop, 65_536):
            p = primes[i:min(i+65_536, stop)]
            group = score[slots(p-layer*PERIOD)]
            counts += np.bincount(group, minlength=5)
            alive = 6_072_399-np.searchsorted(fresh[:, 1], p)
            weights += np.bincount(group, weights=8*alive/p, minlength=5)
    p = fresh[fresh[:, 1] > 4*PERIOD, 1]
    actual = np.bincount(score[slots(p % PERIOD)], minlength=5)
    assert counts.sum() == 12_226_246 and actual.sum() == 177_296
    for i in range(5):
        print("Earlier primes, later primes, modeled hits, actual, ratio",
              i, counts[i], round(weights[i], 2), actual[i], round(actual[i]/weights[i], 5))
    print("Any prior match", counts[1:].sum(), weights[1:].sum(), actual[1:].sum())


def matches(stack, fresh):
    """Compare the overlay filter with using every eligible prime."""
    multiplicity = np.bitwise_count(stack)
    print("Stack histogram", np.bincount(multiplicity).tolist())
    cells = slots(fresh[:, 1] % PERIOD)
    depths = fresh[:, 1]//PERIOD
    assert np.all((stack[cells] >> depths) & 1)
    print("New exclusions by stack size", np.bincount(multiplicity[cells]).tolist())
    print("New exclusions by layer", np.bincount(depths).tolist())
    for lo, high in ((1, 4), (4, 8)):
        total, selected = 0, 0
        for layer in range(lo, high):
            flags = stack >> layer & 1
            if layer == 1:
                flags[:slots(LAST-PERIOD)+1] = 0
            total += int(flags.sum())
            selected += int((flags & stack).sum())
        take = (depths >= lo) & (depths < high)
        print("Layers, all primes, over visible primes, all hits, over visible primes",
              (lo, high-1), total, selected, int(take.sum()), int((stack[cells[take]] & 1).sum()))
    full = labels(np.flatnonzero(multiplicity == LAYERS))
    assert len(full) == 38
    hits = fresh[multiplicity[cells] == LAYERS]
    assert len(hits) == len(set(hits[:, 1] % PERIOD)) == 8
    for n in full.tolist():
        assert all(fmpz(n+i*PERIOD).is_prime() for i in range(LAYERS))
        row = hits[hits[:, 1] % PERIOD == n]
        if len(row):
            j, p = row[0].tolist()
            v = FIRST+STEP*j
            assert value(v*pow(2, R, p)) % p == 0
            print("Eight primes, pixel, first divisor, excluded label", n, pixel(n), p, v)


def run():
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        directory = Path(folder)
        path = directory/"primes"
        stack = overlay(path)
        primes = np.memmap(path, dtype="<u4", mode="r")
        mask, fresh = screen(primes, directory)
        matches(stack, fresh)
        holdout(primes, stack, fresh)
    return mask


def load_mask():
    """Return one verified byte per original index, without repeating the sweep."""
    packed = np.fromfile(ARCHIVE, dtype=np.uint8)
    if len(packed) != (COUNT+7)//8:
        raise ValueError("Incorrect length for the packed grid")
    mask = np.unpackbits(packed, count=COUNT, bitorder="little")
    if sha256(mask).hexdigest() != MASK_HASH:
        raise ValueError("Incorrect survivor mask")
    return mask


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    packed = np.packbits(run(), bitorder="little")
    with TemporaryDirectory(dir=ARCHIVE.parent) as folder:
        path = Path(folder)/ARCHIVE.name
        packed.tofile(path)
        path.replace(ARCHIVE)
    print("Saved and checked", ARCHIVE.name, len(packed), int(load_mask().sum()))
