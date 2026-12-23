"""Replay the two-row diagonal using the HTML, then verify every new exclusion."""
from hashlib import sha256
from math import gcd, log, log1p
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_octic import COUNT, DIGEST, FIRST, GRID, LAST, LIMIT, R, STEP, WIDTH, offsets, viewer_rows

STRIDE = 2*WIDTH-14
PRIME_HASH = "c0d0a8197a9c368b3dc46a6b699e1b62ff2cac7a23f16ce89d232610c7602441"
SURVIVOR_HASH = "782e30918aa12f9bd6053fa93774de100826f7f9f8d34c547599ea8022c22014"
CLASSES = (1, 7)


def pixels():
    starts = [a for a in range(STRIDE) if a % 48 in CLASSES and gcd(a, STRIDE) == 1]
    assert len(starts) == 1728 and STRIDE == 65520 and LAST % STEP == FIRST % STEP == 11
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    # The skipped wheel primes 2, 3, 5, 7 and 13 contribute no p > 7 in either class.
    raw = viewer_rows(f"""
        const W={WIDTH}, C=(W-1)/2, both=true, step={STRIDE};
        {mapping}
        for(const a of {starts}){{
            const n=Math.floor((last-a)/step)+1;
            const row=primeProgression(a+(n-1)*step,n,step);
            const out=Buffer.allocUnsafe(4*n);
            let pos=0;
            for(let j=0;j<n;j++){{
                if(!row[n-1-j]) continue;
                const p=a+j*step, y=Math.floor((last-p)/W), x=(last-p)%W;
                if(numberAt(x,y)!==p || numberAt(2*C-x,2*C-y)!==p) throw Error("coordinates");
                out.writeUInt32LE(p,pos);
                pos+=4;
            }}
            process.stdout.write(out.subarray(0,pos));
        }}
    """)
    primes = np.sort(np.frombuffer(raw, "<u4"))
    assert sha256(primes).hexdigest() == PRIME_HASH
    assert (len(primes), int(primes.sum())) == (3523477, 919513774247215)
    size = sum((LAST-a)//STRIDE-(LIMIT-a)//STRIDE for a in starts)
    print("Wheel lines, positions past old cutoff, primes used", len(starts), size, len(primes))
    return primes


def solve(primes, folder):
    executable = folder/"screen"
    source = Path(__file__).with_suffix(".cpp")
    run(["rtk", "proxy", "clang++", "-Wall", "-Wextra", "-O3", "-std=c++17",
         str(source), "-o", str(executable)], check=True)
    data = folder/"hits"
    with data.open("wb") as sink:
        run(["rtk", "proxy", str(executable)], input=memoryview(primes).cast("B"), stdout=sink, check=True)
    initial = np.fromfile(data, np.uint8, count=COUNT)
    assert sha256(initial).hexdigest() == DIGEST
    hits = np.fromfile(data, np.uint32, offset=COUNT).reshape(-1, 2)
    return initial, hits


def verify(hits):
    """Direct evaluation from v, with no radicals, inverses or polynomial roots."""
    for i in range(0, len(hits), 65536):
        j, p = hits[i:i+65536].astype(np.int64).T
        assert np.all((LIMIT < p) & (p <= LAST)) and np.all(j < COUNT)
        d = np.ones(len(p), np.int64)
        for bit in bin(R)[2:]:
            d = d*d % p
            if bit == "1":
                d = 2*d % p
        t = (FIRST + STEP*j)*d % p
        a = t*(2-t) % p
        b = (1-2*t*t) % p
        aa = a*a % p
        norm = (aa+b*b) % p
        assert np.all((norm*norm+3*aa*aa) % p == 0)


def profile(primes, initial, hits):
    assert np.all(initial[hits[:, 0]])
    final = initial.copy()
    final[hits[:, 0]] = 0
    assert int(final.sum()) == 8803028-len(hits)
    assert sha256(final).hexdigest() == SURVIVOR_HASH
    print("New exclusions, survivors, SHA-256", len(hits), int(final.sum()), sha256(final).hexdigest())
    # Bound the sum of all surviving cubes by rounding up within each block.
    block = 65536
    cube_bound = sum(int(final[i:i+block].sum())*(FIRST+STEP*(min(i+block, COUNT)-1))**3
                     for i in range(0, COUNT, block))
    assert cube_bound < 2**108
    print("Upper bound for the sum of cubed labels", cube_bound)
    p = hits[:, 1].copy()
    assert np.all(p[:-1] <= p[1:])
    assert np.array_equal(primes[np.searchsorted(primes, p)], p)
    previous = LIMIT
    log_retention = 0.0
    for size in (2**22-1, 2**24-1, COUNT, 2**26-1, 2**28-1, LAST):
        section = primes[np.searchsorted(primes, previous+1):np.searchsorted(primes, size+1)]
        log_retention += np.log1p(-8.0/section).sum()
        k = np.searchsorted(p, size+1)
        rate = 24.695*np.exp(-log_retention)/(100000003*log(10))
        print("Cutoff, cumulative new hits, remaining, estimated median", size, k, 8803028-k,
              round(-log(2)/log1p(-rate)))
        previous = size
    print("Additional eligible primes, retention predicted vs actual",
          len(primes)-np.searchsorted(primes, LIMIT+1), np.exp(log_retention), final.mean()*COUNT/8803028)
    return final


def paired_lines(primes, hits):
    eligible = primes[primes > LIMIT]
    pairs = eligible[:-1][(eligible[:-1] % 48 == 1) & (np.diff(eligible) == 6)]
    column = (LAST-pairs) % WIDTH
    starts = pairs[column >= 6]
    divisors = hits[:, 1].copy()
    def first_hits(p):
        return np.searchsorted(divisors, p+1)-np.searchsorted(divisors, p)

    print("All pairs / new exclusions", len(pairs), int((first_hits(pairs)+first_hits(pairs+6)).sum()))
    length = 1
    runs = []
    while len(starts):
        runs.append(starts)
        pending = starts+length*STRIDE
        keep = (np.isin(pending, pairs, assume_unique=True, kind="sort")
                & ((LAST-starts) % WIDTH + 14*length < WIDTH))
        starts = starts[keep]
        print("Pairs in a row, starts, first", length, len(runs[-1]), int(runs[-1][0]))
        length += 1
    print("Longest runs", runs[-1].tolist())
    assert runs[-1].tolist() == [258949297, 388046881] and len(runs) == 5
    for length, group in enumerate(runs[2:], 3):
        positions = group[:, None] + STRIDE*np.arange(length)
        scores = (first_hits(positions)+first_hits(positions+6)).sum(axis=1)
        winner = int(group[scores.argmax()])
        print("Best first hits in one run of", length, winner, int(scores.max()))
    for first, length in ((1104241, 3), (258949297, 5), (388046881, 5)):
        grid = first+STRIDE*np.arange(length)[:, None]+np.array([0, 6])
        assert np.array_equal(primes[np.searchsorted(primes, grid)], grid)
        print("First-hit counts for", first, first_hits(grid).tolist())
        for p in grid.flat:
            indices = hits[np.searchsorted(divisors, p):np.searchsorted(divisors, p+1), 0]
            assert set(indices % p).issubset(offsets(int(p)))


def prediction(initial, final):
    """Each 5-pair window stays inside its half of the input grid and its physical rows."""
    data = viewer_rows(f"""
        const first={FIRST}, step={STEP}, n={COUNT}-1;
        const high=first+(n-1)*step;
        const labels=primeProgression(high,n,step);
        const left=primeProgression(high+6,n,step);
        const right=primeProgression(high-6,n,step);
        for(let j=0;j<n;j++) labels[j]+=2*left[j]+4*right[j];
        process.stdout.write(labels.reverse());
    """)
    labels = np.frombuffer(data, np.uint8)
    step = STRIDE//STEP
    assert len(labels) == COUNT-1 and step*STEP == STRIDE
    for lo, hi in ((0, COUNT//2), (COUNT//2, COUNT-1)):
        end = hi-4*step
        j = np.flatnonzero(initial[lo:end]).astype(np.int32)+lo
        x = (LAST-FIRST-STEP*j) % WIDTH
        j = j[(x >= 6) & (x+62 < WIDTH)]
        flags = final[j]
        windows = [labels[j+k*step] for k in range(5)]
        primes = (windows[0] & 1).astype(bool)
        print("Half, keys, surviving", lo, len(j), int(flags.sum()))
        print("Prime label", int(primes.sum()), int(flags[primes].sum()))
        for side, mask in (("left", 3), ("right", 5)):
            pairs = np.ones(len(j), bool)
            for length, cells in enumerate(windows, 1):
                pairs &= ((cells & mask) == mask)
                print(side, length, int(pairs.sum()), int(flags[pairs].sum()))


def screen():
    ctx.threads = 1
    start = process_time()
    primes = pixels()
    with TemporaryDirectory() as directory:
        initial, hits = solve(primes, Path(directory))
    verify(hits)
    final = profile(primes, initial, hits)
    paired_lines(primes, hits)
    for a in (258949297, 388046881):
        j = (a+6-FIRST)//STEP + np.arange(5)*(STRIDE//STEP)
        print("Run on input labels, original and final screen", a, initial[j], final[j])
    print("Python CPU seconds for screening", round(process_time()-start, 3))
    return initial, final


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    prediction(*screen())
