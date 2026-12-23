"""Test the 8,193-pixel translation on the HTML grid and on a fresh factor interval."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path
from struct import iter_unpack, pack
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_joint_diagonals import LENGTH, check_pixels, tracks
from grid_octic import GRID, LAST, WIDTH
from grid_octic_circle import circle, Work
from grid_scalar_double import compile_native
from principal_onenorm import ELIGIBLE, STOP, norm_mask
from proth_eta import COUNT, EXPONENT
from proth_eta_artin import clear

STEPS = 8193
BEST = 2310
DELTA = STEPS*(WIDTH+1)
SHIFT = 64*DELTA
END = SHIFT+LAST
PAIR_FILE = Path(__file__).with_suffix(".pairs")
PAIR_SUM = "436af72b816bd9d2c0ea6ea61ba38878b200738f27d50703b7ebb3c21c053989"
MASK_SUM = "8e222702259ce1c5dfd178dfd34a5e632b573e977295b1c49c3e040cadaf331e"


def diagonal():
    numbers, pixels = tracks(0, LENGTH)
    check_pixels(numbers)
    labels, flags = numbers[1], pixels[1]
    assert sha256(flags).hexdigest() == "cc134a454164b73a25ea2327e2c6db28d1bd6765c61ef859ed0865617d8f3bda"
    points = np.zeros(LENGTH, np.int32)
    primitive = np.zeros_like(points)
    high = set()
    powers = Counter()
    work = Work()
    for x, y in circle(1, isqrt(int(labels[-1])), 7, work):
        t, rem = divmod(x*x+y*y-65537, 98304)
        if rem or not 0 <= t < LENGTH:
            continue
        points[t] += 1
        if gcd(x, y) == 1:
            primitive[t] += 1
        if flags[t]:
            powers[(y & -y).bit_length()-1] += 1
        if y % 128 == 0:
            high.add((t, x, y))
    assert (int(points.sum()), int(primitive.sum())) == (5735, 5275)
    assert np.array_equal(primitive % 2, flags)
    assert int((points % 2).sum()) == 939 and int(flags.sum()) == 829
    print("Diagonal, primitive multiplicities, prime y valuations", LENGTH,
          sorted(Counter(primitive.tolist()).items()), sorted(powers.items()))
    expected = {((4091+d*d)//6, 8191, 128*d) for d in range(1, 170, 2) if d % 3}
    expected.update(((2*r*r-2)//3, 1, 256*r) for r in range(1, 91) if r % 3)
    expected.update(((8191+2*r*r)//3, 16385, 256*r) for r in range(1, 64) if r % 3)
    assert high == expected and len(high) == 159
    assert sum(int(flags[t]) for t, x, y in high) == 23
    gap = STEPS//3
    assert np.all(labels[gap:]-labels[:-gap] == DELTA)
    code = flags[:-gap]+2*flags[gap:]
    paired = [(2*r*r-2)//3 for r in range(1, 64) if r % 3]
    assert np.bincount(code).tolist() == [1952, 392, 335, 51]
    assert np.bincount(code[paired], minlength=4).tolist() == [30, 5, 7, 0]
    print("Earlier and later, common y subset", np.bincount(code), np.bincount(code[paired], minlength=4))
    # Each of the 2,731 shifts gets the same 2,730 starting pixels.
    reference = flags[:-gap]
    scores = np.correlate(flags.astype(np.int32), reference, mode="valid")[1:]
    assert int(scores.argmax()+1)*3 == BEST and np.count_nonzero(scores == scores.max()) == 1
    assert (scores.max(), np.median(scores), scores[-1]) == (115, 64, 51)
    best_code = reference+2*flags[BEST//3:BEST//3+len(reference)]
    assert np.count_nonzero(best_code == 3) == scores.max()
    print("Best shift in pixels, matches, median", BEST, scores.max(), np.median(scores))
    return best_code, code


def extensions():
    """Reuse the two visible shifts on six disjoint continuations of the diagonal."""
    shifts = np.arange(1, STEPS//3+1)
    total = np.zeros(len(shifts), np.int32)
    for block in range(1, 7):
        values, pixels = tracks(block*LENGTH, LENGTH)
        assert LAST < values[1, 0] < values[1, -1] < 2**32
        row = pixels[1].astype(np.int32)
        counts = np.correlate(row, row[:-len(shifts)], mode="valid")[1:]
        total += counts
        print("Block, best visible shift, long shift, median", block,
              counts[BEST//3-1], counts[-1], int(np.median(counts)))
    assert np.array_equal(np.flatnonzero(total == total.max()), [BEST//3-1])
    assert (total.max(), int(np.median(total)), total[-1]) == (558, 311, 289)
    classes = np.gcd(shifts, 5*7*11)
    for divisor in (1, 5, 35, 385):
        hits = total[classes == divisor]
        print("GCD with 385, shifts, mean pairs", divisor, len(hits), round(hits.mean(), 3))
    return total


def columns():
    """One byte of pattern data for each prime in the extended interval."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    sieve = source[source.index("function sieveRow("):source.index("const centerComposite")]
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    # Stride one uses the viewer's plain row sieve at all sizes.
    for lower, upper, direction in ((STOP-SHIFT+1, DELTA, 1), (DELTA+1, LAST, -1)):
        for low in range(lower, upper+1, 1 << 25):
            high = min(upper, low+(1 << 25)-1)
            raw = viewer_sieve(END+DELTA, sieve+mapping+f"""
                const W={WIDTH}, C=(W-1)/2, both=true, delta={DELTA}, step={STEPS};
                const best={BEST}, short=best*(W+1);
                const out=Buffer.allocUnsafe(5*(1<<19));
                for (let first={low}; first<={high}; first+=1<<19) {{
                    const top=Math.min({high},first+(1<<19)-1);
                    const size=top-first+1;
                    const extended=primeProgression(top+{SHIFT},size,1);
                    const visible=primeProgression(top,size,1);
                    const other=primeProgression(top+({direction})*delta,size,1);
                    const near=primeProgression(top+short,size,1);
                    const farNear=primeProgression(top+{SHIFT}+short,size,1);
                    const farOther=primeProgression(top+{SHIFT}+delta,size,1);
                    let used=0;
                    for(let i=size-1; i>=0; i--) {{
                        if(!extended[i]) continue;
                        const n=top-i, pos={LAST}-n, x=pos%W, y=Math.floor(pos/W);
                        if(numberAt(x,y)!==n || numberAt(2*C-x,2*C-y)!==n) throw Error("pixel");
                        const dx=x-({direction})*step, dy=y-({direction})*step;
                        const fits=dx>=0 && dx<W && dy>=0 && dy<=C;
                        const paired=fits && visible[i] && other[i];
                        if(paired && numberAt(dx,dy)!==n+({direction})*delta) throw Error("shift");
                        const close=x>=best && y>=best && visible[i] && near[i];
                        const six=close && paired && {direction}===1 && farNear[i] && farOther[i];
                        out.writeUInt32LE(n,used);
                        out[used+4]=visible[i]+(paired?1:0)+(close?4:0)+(six?8:0);
                        used+=5;
                    }}
                    let written=0;
                    while(written<used) written+=require("fs").writeSync(1,out,written,used-written);
                }}
            """)
            data = np.frombuffer(raw, [("n", "<u4"), ("pattern", "u1")])
            q = data["n"].astype(np.uint64)+SHIFT
            assert low+SHIFT <= q[0] <= q[-1] <= high+SHIFT
            yield q, data["pattern"]


def overlay():
    before = norm_mask()
    total = 0
    counts = np.zeros(16, np.int64)
    actual = np.zeros(16, np.int64)
    expected = np.zeros(16)
    pairs = []
    six_hits = []
    previous = STOP
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "proth_eta_band34")
        for q, scores in columns():
            assert previous < q[0] and np.all(q[1:] > q[:-1])
            previous = int(q[-1])
            total += int(q.sum())
            counts += np.bincount(scores, minlength=16)
            expected += np.bincount(scores, weights=ELIGIBLE/q, minlength=16)
            result = run(["rtk", "proxy", exe, "--grid"], input=before+q.tobytes(),
                         capture_output=True, check=True)
            words = np.frombuffer(result.stdout, "=u8")
            idx = np.searchsorted(q, words >> 26)
            assert np.all(q[idx] == words >> 26)
            actual += np.bincount(scores[idx], minlength=16)
            for word, score in zip(words.tolist(), scores[idx]):
                p, t = divmod(word, COUNT)
                n = p-SHIFT
                if score != 0:
                    assert fmpz(n).is_prime()
                if score & 3 == 2:
                    assert fmpz(n+DELTA if n <= DELTA else n-DELTA).is_prime()
                if score & 4:
                    assert fmpz(n+BEST*(WIDTH+1)).is_prime()
                if score & 8:
                    assert fmpz(p+BEST*(WIDTH+1)).is_prime() and fmpz(p+DELTA).is_prime()
                    six_hits.append((t, p))
                pairs.append((t, p))
            print("Through q, primes, matches", previous, counts.sum(), actual.sum())
    assert (int(counts.sum()), total) == (22_492_337, 392_570_678_625_656_967)
    keys = np.arange(len(counts))
    for name, group in (("All", keys >= 0), ("Over a prime", keys > 0),
                        ("8193 either way", keys % 4 == 2), ("2310 up-left", keys & 4 != 0),
                        ("Six primes", keys & 8 != 0)):
        print(name, "divisors tested, model, hits", counts[group].sum(),
              round(expected[group].sum(), 3), actual[group].sum())
    assert six_hits == [(28_220_470, 17_231_168_453)]
    print("Six-prime match", six_hits)
    data = b"".join(pack("<IQ", *row) for row in pairs)
    verified_mask(data, before)
    with TemporaryDirectory(dir=PAIR_FILE.parent) as folder:
        temp = Path(folder)/PAIR_FILE.name
        temp.write_bytes(data)
        temp.replace(PAIR_FILE)


def verified_mask(data, before):
    if sha256(data).hexdigest() != PAIR_SUM:
        raise ValueError("Divisor pairs disagree with the independent sieve")
    pairs = list(iter_unpack("<IQ", data))
    previous = STOP
    for t, p in pairs:
        assert previous < p <= END and fmpz(p).is_prime()
        assert t < COUNT and (before[t//8] >> (t % 8)) & 1
        assert ((2+3*t)*pow(2, EXPONENT, p)+1) % p == 0
        previous = p
    multiplicity = Counter(t for t, p in pairs)
    assert Counter(multiplicity.values()) == {1: 6283, 2: 6}
    after = clear(before, pairs)
    if sha256(after).hexdigest() != MASK_SUM:
        raise ValueError("Survivor mask disagrees with the independent sieve")
    print("Divisors, distinct exclusions, eligible", len(pairs), len(multiplicity),
          ELIGIBLE-len(multiplicity))
    return after


def remaining_mask():
    return verified_mask(PAIR_FILE.read_bytes(), norm_mask())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    diagonal()
    extensions()
    overlay()
