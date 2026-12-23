"""Compute prime-times-square parity across large ternary spheres by depth reduction."""
from hashlib import sha256
from math import isqrt, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_sqfamily import INDEX, POWER, power, predicted_small
from grid_record_ternary_witness import noncube, primary
from grid_strip_holdout import LAST, WIDTH, small_primes


SPLIT = [p for p in small_primes(401) if p%3 == 1]


def read_tree(exe, e):
    total = 2*3**e
    radius = isqrt(total)
    t0 = perf_counter()
    result = run(["rtk", "proxy", exe, str(e//2), str(radius)],
                 capture_output=True, check=True)
    raw = np.frombuffer(result.stdout, dtype=np.uint8)
    marks = np.unpackbits(raw, bitorder="little")[:(radius+1)//2]
    assert not marks[1::3].any() and len(result.stdout) == (radius+15)//16
    if e >= 25:
        print("Source, odd groups, SHA256, two tree seconds", e, int(marks.sum()),
              sha256(result.stdout).hexdigest(), round(perf_counter()-t0, 4))
    return marks


def normalized_class(t, exponent, width):
    scale = pow(3, -(exponent//2), 4*width)
    val = t*scale % (4*width)
    signed = np.where(val % 4 == 1, val, 4*width-val)
    return (signed-1)//4


def fold(bits, e, width):
    raw_t = 1+2*np.flatnonzero(bits)
    positions = normalized_class(raw_t, e, width)
    out = np.zeros(width, dtype=np.uint8)
    np.bitwise_xor.at(out, positions, 1)
    return out


def reflection_rows(width):
    """Four permutations on normalized coordinates C, B at binary precision width."""
    idx = np.arange(width*width, dtype=np.int64)
    c, b = divmod(idx, width)
    d = (-c*c-b-2*b*b)%width
    for _ in range(width.bit_length()//2):
        d = (-8*d*d+4*c*d-c*c-b-2*b*b)%width
    assert not np.any((d+8*d*d-4*c*d+c*c+b+2*b*b)%width)
    third = pow(3,-1,width)
    rows = []
    for i in (1,-1):
        offset = (1+i)//2
        u = (-d-2*i*b-offset)*third%width
        v = (b-4*i*d-offset)*third%width
        rows.append((c+2*(u-d))%width*width+v)
        mixed = (-c+8*d-i-4*i*b)*third%width
        rows.append(mixed*width+(-b+2*i*c-4*i*d-1)*third%width)
    for row in rows:
        assert np.all(np.bincount(row, minlength=len(idx)) == 1)
    return rows


def fixed_groups(tables):
    width = 512
    residue = POWER%(2*width)
    depth = min(residue, 2*width-residue)//2
    rows = reflection_rows(width)
    current = np.zeros(width*width, dtype=np.uint8)
    current[0] = 1
    previous = current.copy()
    for level in range(depth+1):
        projected = np.bitwise_xor.reduce(current.reshape(width,width), axis=1)
        if 2*level+1 in tables:
            assert np.array_equal(projected, fold(tables[2*level+1],2*level+1,width))
        if level == depth:
            break
        for row in rows:
            previous[row] ^= current
        previous, current = current, previous
    mod = 4*width
    fixed_t = power((1,1), POWER, 2, mod)[0]
    cell = int(normalized_class(fixed_t, POWER, width))
    for seed in (1,5,7):
        p = 54-seed**2
        x, _ = predicted_small(POWER,seed,p,INDEX,mod)
        projected[int(normalized_class(x, POWER, width))] ^= 1
    while width >= 2:
        print("Fixed candidate width, odd corrected groups, cell, cell parity",
              width,int(projected.sum()),cell,int(projected[cell]))
        width //= 2
        projected = projected[:width] ^ projected[width:]
        cell %= width


def control(exe):
    tables = {1:np.ones(1, dtype=np.uint8)}
    for e in range(3, 26, 2):
        marks = read_tree(exe, e)
        tables[e] = marks
        if e <= 17:
            total = 2*3**e
            for i, bit in enumerate(marks):
                t = 2*i+1
                n = total-t*t
                pairs = 1
                if t%3:
                    for _, a in fmpz(n).factor():
                        pairs *= a+1
                assert bit == (pairs//2)%2
    comparisons = 0
    for e, marks in tables.items():
        for base, source in tables.items():
            if base >= e:
                continue
            distance = max((e-base) & -(e-base), (e+base) & -(e+base))
            width = distance//2
            diff = fold(marks, e, 2*width) ^ fold(source, base, 2*width)
            assert np.array_equal(diff[:width], diff[width:])
            # Convert the group coefficients into binomial moments over F2.
            step = 1
            while step < len(diff):
                block = diff.reshape(-1, 2*step)
                block[:, :step] ^= block[:, step:]
                step *= 2
            assert np.flatnonzero(diff)[0] == 3*distance//4
            comparisons += 1
    print("All pairs checked at predicted width and first disagreement", comparisons)
    return tables


def predict(exe, tables, e, base):
    source = tables[base] if base in tables else read_tree(exe, base)
    step = max((e-base) & -(e-base), (e+base) & -(e+base))
    width = step//2
    assert fmpz(e).is_prime() and isqrt(2*3**base) < 2*width
    assert (e-base) % (2*width) == 0 or (e+base) % (2*width) == 0
    # One primitive representation from p=5, t+s sqrt(-5).
    modulus = 20*width
    a, b = power((-2, 1), e//2, 5, modulus)
    assert (a+b)%5
    fixed = int(normalized_class((a-5*b)%modulus, e, width))
    small = pow(3, base//2, 4*width)*(1+4*fixed) % (4*width)
    abs_t = min(small, 4*width-small)
    present = int(source[abs_t//2]) if abs_t//2 < len(source) else 0
    count = int(source.sum())+1-2*present
    print("Target, width, p5 class, projected |t|, mark there, corrected odd groups",
          e, width, fixed, abs_t, present, count)
    if e == 536_870_879:
        assert (e+base) == 2**29 and width == 2**28
        assert count == 3_455_848
        H = (4*arb(2)**51/3).sqrt()
        assert H*(1+H.log()) < 2*e
        assert arb(e)*arb(3).log() > 200_000_000*arb(10).log()
    else:
        assert count == 56_310
    return width


def strip(base, a, width, source):
    total = 2*3**base
    radius = isqrt(total)
    j = np.arange(-(radius//2)*2, radius+1, 2, dtype=np.int64)
    bits = fold(source, base, width)
    # The normalization identifies the two signs. Signed j can be negative.
    tmod = (1+pow(3, a, 4*width)*j) % (4*width)
    group = normalized_class(tmod, base+2*a, width)
    return j, bits[group].astype(bool)


def screen(base, a, j, limit, analyze=False):
    mask = np.ones(len(j), dtype=bool)
    shared = []
    total = 2*3**base
    assert np.all(j[1:] == j[:-1]+2)
    for p in small_primes(limit):
        if p <= 3 or fmpz(total).jacobi(p) < 0:
            continue
        r = int(fmpz(total%p).sqrtmod(p))
        inv = pow(3, -a, p)
        if inv == 1:
            shared.append(p)
        for sign in [-1,1]:
            first = ((sign*r-inv-int(j[0]))*((p+1)//2))%p
            mask[first::p] = False
    if analyze:
        return mask, shared
    return mask


def lucas(n):
    p = next(q for q in SPLIT if noncube(n,q))
    v = fmpz(primary(p)[2])*pow(fmpz(p), -1, n) % n
    x, y = v, (v*v-2)%n
    for bit in bin((n+1)//3)[3:]:
        product = (x*y-v)%n
        if bit == "0":
            x, y = (x*x-2)%n, product
        else:
            x, y = product, (y*y-2)%n
    return x == n-1


def test_selector(base, source, shifts):
    total = 2*3**base
    found = seen = hits = candidates = 0
    expected = variance = 0.
    for a in shifts:
        width = a & -a
        j, marked = strip(base, a, width, source)
        passes = screen(base, a, j, 719)
        Y = fmpz(3)**a
        assert Y > 4*total
        wins = np.zeros(len(j), dtype=bool)
        for i in np.flatnonzero(passes):
            n = total*Y*Y-(Y*int(j[i])+1)**2
            if n.is_probable_prime():
                assert lucas(n)
                wins[i] = True
        c, k = int(passes.sum()), int(marked[passes].sum())
        s, h = int(wins.sum()), int(marked[wins].sum())
        found += s
        seen += c
        hits += h
        candidates += k
        expected += k*s/c
        variance += k*(c-k)*s*(c-s)/(c*c*(c-1))
    print("Source, selector totals, reference mean, reference SD, standardized residual",
          base,seen,candidates,found,hits,expected,sqrt(variance),(hits-expected)/sqrt(variance))
    return seen, candidates, found, hits, expected, variance


def shared_control(total, j, marked, passes, primes):
    joint = np.ones(len(j), dtype=bool)
    source_n = total-(j+1)**2
    for q in primes:
        joint &= source_n%q != 0
    assert not np.any(passes & ~joint)
    print("Coincident prime rows", primes)
    for tag in (marked, ~marked):
        print("Labels, through common rows, through all rows",
              int(tag.sum()), int(joint[tag].sum()), int(passes[tag].sum()))


def prize_strip(source, width):
    base, a = 25, 109_051_904
    assert base+2*a == 218_103_833 and pow(3, a, 4*width) == 1
    total = 2*3**base
    j, marked = strip(base, a, width, source)
    assert np.array_equal(marked, source[np.abs(1+j)//2].astype(bool))
    lower = total-int(j[-1])**2-1
    assert 2*arb(a)*arb(3).log()+arb(lower).log() > 104_061_969*arb(10).log()
    assert 2*arb(a)*arb(3).log()+arb(total).log() < 104_061_975*arb(10).log()
    passes, common = screen(base, a, j, 65536, analyze=True)
    assert (len(j),int(marked.sum()),int(passes.sum()),int(marked[passes].sum())) == (
        1_301_759,112_618,204_239,26_813)
    shared_control(total, j, marked, passes, common)
    extended, extended_common = screen(base, a, j, 4_000_000, analyze=True)
    assert not np.any(extended & ~passes)
    shared_control(total, j, marked, extended, extended_common)
    digest = sha256(np.packbits(extended,bitorder="little")).hexdigest()
    assert digest == "e45aed56e3d5df389f41c260e155b2d1e0393a2a52bba1653246530d4426361e"
    print("Survivor bitset digest", digest)
    pending = j
    cover = []
    for q in SPLIT:
        y = pow(3,a,q)
        n = (total%q*y*y-(1+y*(pending%q))**2)%q
        allowed = np.array([noncube(x,q) for x in range(q)])
        primary(q)
        pending = pending[~allowed[n]]
        cover.append((q,len(pending)))
        if len(pending) == 0:
            break
    assert not len(pending)
    print("Remaining by witness",cover)
    # Actual Prime Grid pixels near the top of the source sphere.
    t = list(range(isqrt(total), isqrt(total-LAST), -2))
    values = [total-x*x for x in t]
    raw = viewer_sieve(LAST, f"""
        const ns={values};
        process.stdout.write(Uint8Array.from(ns, n=>primeProgression(n,1,2)[0]));
    """)
    assert list(raw) == [int(fmpz(n).is_prime()) for n in values]
    selected = []
    for x,n,pixel in zip(t, values, raw, strict=True):
        if not pixel:
            continue
        for sign in [-1,1]:
            idx = (sign*x-1-int(j[0]))//2
            assert marked[idx]
            if passes[idx]:
                selected.append((n,int(j[idx]),divmod(LAST-n,WIDTH)[::-1]))
    print("Viewer prime pixels, selected j passing",sum(raw),selected)
    wheel = fmpz.primorial_ui(4_000_000)
    residue = pow(fmpz(3), a, wheel)
    small_wheel = fmpz.primorial_ui(65536)
    for pixel, index, xy in selected:
        assert total-(index+1)**2 == pixel
        n = (total*residue**2-(residue*index+1)**2)%wheel
        assert n.gcd(small_wheel) == 1
        common_divisor = n.gcd(wheel)
        assert extended[(index-int(j[0]))//2] == (common_divisor == 1)
        print("Pixel, j, gcd through 4M", pixel, index, common_divisor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"sphere"
        run(["rtk","proxy","clang++","-O3","-std=c++17","-Wall","-Wextra",
             Path(__file__).with_suffix(".cpp"),"-o",exe], check=True)
        tables = control(exe)
        fixed_groups(tables)
        predict(exe, tables, 536_870_879, 33)
        width = predict(exe, tables, 218_103_833, 25)
        prize_strip(tables[25], width)
        controls = [
            test_selector(17, tables[17], (48,64,80,96,112,128,144,160,192,256)),
            test_selector(7, tables[7], range(64, 1025, 64)),
            test_selector(9, tables[9], range(128, 1025, 128)),
            test_selector(11, tables[11], (512, 1024)),
        ]
        seen, chosen, found, hits, mean, variance = map(sum, zip(*controls))
        assert (seen, chosen, found, hits) == (43093, 19188, 1982, 835)
        print("Combined", seen, chosen, found, hits, mean, sqrt(variance),
              (hits-mean)/sqrt(variance))
