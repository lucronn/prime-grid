"""Residue-class forecasts and exact selection ceilings on the balanced strip."""
from hashlib import sha256
from math import gcd, log1p, prod, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import arb, ctx, fmpz
import numpy as np

from grid_parallel_sqgenerate import endpoint
from grid_parallel_sqprimitive import DIGEST, HEIGHT, LAST, LIMIT, LOWER, ROWS, WIDTH
from grid_parallel_sqtheta import product
from grid_strip_holdout import small_primes

DIRECTIONS = (3, 5, 7)
SHAPE = tuple(p+1 for p in DIRECTIONS)
EXTENDED = 2_000_000


def direction(a, b, ell):
    """Projective slope b/a mod ell with vertical encoded by ell."""
    inverse = np.array([0]+[pow(j, -1, ell) for j in range(1, ell)])
    return np.where(a % ell == 0, ell, b*inverse[a % ell] % ell)


def forecast():
    """Use tiny characters of each unseen prime, before opening any strike mask."""
    log_survival = np.zeros(SHAPE)
    prior = 0.0
    primes = [p for p in small_primes(EXTENDED) if p > LIMIT and p % 12 == 1]
    compatible = np.zeros((len(primes), *SHAPE), dtype=bool)
    for i, p in enumerate(primes):
        h = (p-1)//4
        prior += log1p(-1/h)
        key = []
        divisor = 1
        for ell in DIRECTIONS:
            if h % ell:
                key.append(slice(None))
                continue
            divisor *= ell
            third = pow(3, (p-1)//ell, p)
            second = pow(2, (p-1)//ell, p)
            if second == 1:
                key.append(slice(None) if third == 1 else ell)
            else:
                key.append(next(j for j in range(ell) if third*pow(second, j, p) % p == 1))
        log_survival[tuple(key)] += log1p(-divisor/h)
        compatible[(i, *key)] = True
    assert len(primes) == 17616
    print("Holdout split primes, unconditioned strike forecast", len(primes), -np.expm1(prior))
    return -np.expm1(log_survival).ravel(), primes, compatible.reshape(len(primes), -1)


def native(directory, limit):
    """Only increase the two size constants in a temporary copy for the second run."""
    source = Path(__file__).with_name("grid_parallel_sqprimitive.cpp")
    code = source.read_text()
    if limit != LIMIT:
        assert code.count("cutoff = 1000000;") == code.count("bound = 1140000;") == 1
        code = code.replace("cutoff = 1000000;", f"cutoff = {limit};")
        code = code.replace("bound = 1140000;", f"bound = {limit};")
    unit = directory/"strip.cpp"
    exe = directory/"strip"
    target = directory/f"mask-{limit}"
    unit.write_text(code)
    run(["rtk", "proxy", "clang++", "-O3", "-std=c++17", unit, "-o", exe], check=True)
    run(["rtk", "proxy", exe, target], check=True)
    data = np.memmap(target, dtype=np.uint8, mode="r")
    digest = sha256(data).hexdigest()
    assert len(data) == WIDTH*ROWS
    print("Cutoff, mask SHA-256", limit, digest)
    if limit == LIMIT:
        assert digest == DIGEST
    else:
        assert digest == "2b536aef3e584eed3f25b2e89f634815485276c599d10d78e15bcfd1eef4605e"
    return data


def ceiling(cells, modulus):
    valid = cells[cells > 0]
    print("Class, occupied, minimum, relative lift ceiling",
          modulus, len(valid), int(valid.min()), round(cells.sum()/valid.min(), 4))


def full():
    risk, primes, compatible = forecast()
    totals = np.zeros(prod(SHAPE), dtype=np.int64)
    strikes = np.zeros_like(totals)
    controls = []
    tables = {m: np.zeros(m*m, dtype=np.int64) for m in (420, 143)}
    with TemporaryDirectory() as folder:
        before = native(Path(folder), LIMIT)
        after = native(Path(folder), EXTENDED)
        block = 1 << 20
        for pos in range(0, len(before), block):
            old, new = before[pos:pos+block], after[pos:pos+block]
            assert np.all((old & new) == old) and not np.any((old ^ new) & 1)
            idx = np.flatnonzero(old == 0)
            r = ((pos+idx) % WIDTH)*ROWS + (pos+idx)//WIDTH + 1
            real = r <= LAST
            r = r[real]
            lost = new[idx[real]] > 0
            # Exact high half of r*LOWER with positive signed int64 operands.
            k = (r*(LOWER >> 32)+((r*(LOWER & (2**32-1))) >> 32)) >> 32
            v = HEIGHT-r-2*k
            a, b = 2*r+1, 2*v+1
            assert np.all(np.gcd(a, b) == 1) and np.all((r+v) % 2 == 1)
            lines = tuple(direction(a, b, ell) for ell in DIRECTIONS)
            code = np.ravel_multi_index(lines, SHAPE)
            totals += np.bincount(code, minlength=len(totals))
            strikes += np.bincount(code[lost], minlength=len(strikes))
            if len(controls) < 8:
                i = np.flatnonzero(lost)[0]
                controls.append((int(r[i]), int(v[i]), int(code[i])))
            for m, table in tables.items():
                table += np.bincount((r % m)*m+v % m, minlength=m*m)
    for r, v, code in controls:
        divisors = [j for j, p in enumerate(primes)
                    if (1+36*pow(3, 4*r, p)*pow(2, 4*v, p)) % p == 0]
        assert divisors and all(compatible[j, code] for j in divisors)
    assert totals.sum() == 8_930_928 and strikes.sum() == 424_249
    possible = totals @ compatible.sum(axis=0)
    all_pairs = totals.sum()*len(primes)
    print("Compatible pairs, all pairs, fraction skipped",
          possible, all_pairs, 1-possible/all_pairs)
    print("Relative gain from exponent-gcd screen after trial through 1M and 2M",
          1+292456/totals.sum(), 1+264939/(totals.sum()-strikes.sum()))
    print("Old survivors, new strikes, expected, new survivors", totals.sum(),
          strikes.sum(), round(float(totals @ risk), 3), totals.sum()-strikes.sum())
    ceiling(totals, "directions 3,5,7")
    ceiling(totals-strikes, "directions after 2M")
    for m, table in tables.items():
        for q in ((3, 5, 7, 15, 30, 105, 210, 420) if m == 420 else (11, 13, 143)):
            folded = table.reshape(m//q, q, m//q, q).sum(axis=(0, 2))
            ceiling(folded, q)
    order = np.argsort(risk, kind="stable")
    left = np.cumsum(totals[order])-totals[order]/2
    observed = strikes.sum()/totals.sum()
    for j in range(4):
        take = order[(4*left >= j*totals.sum()) & (4*left < (j+1)*totals.sum())]
        count = totals[take].sum()
        hits = strikes[take].sum()
        print("Quartile, labels, forecast strikes, actual, actual survival ratio",
              j+1, count, round(float(totals[take] @ risk[take]), 3), hits,
              round((1-hits/count)/(1-observed), 7))


def screened(height, wheel):
    """Fresh balanced row by direct integer construction and primorial gcd."""
    alpha = arb(3).log()/arb(2).log()
    exponents = []
    labels = []
    for r in range(1, int((height/alpha).floor().unique_fmpz())+1):
        v = height-int((alpha*r).floor().unique_fmpz())
        if (r+v) % 2 == 0:
            v += 1
        if gcd(2*r+1, 2*v+1) == 1:
            u = fmpz(3)**r << v
            exponents.append((r, v))
            labels.append(1+36*u**4)
    common = product(labels).gcd(wheel)
    return [(r, v, n) for (r, v), n in zip(exponents, labels) if n.gcd(common) == 1]


def exact(r, v, n):
    if not n.is_probable_prime():
        return 0
    u = fmpz(3)**r << v
    assert (2*pow(fmpz(5), (n-1)//12, n)-endpoint(u)) % n == 0
    return 1


def features(rows):
    r = np.array([r for r, v, n in rows])
    v = np.array([v for r, v, n in rows])
    return [r % 2]+[direction(2*r+1, 2*v+1, p) for p in DIRECTIONS]


def reduced():
    wheel = fmpz.primorial_ui(LIMIT)
    classes = (2, *SHAPE)
    actual = [np.zeros(size) for size in classes]
    expected = [np.zeros(size) for size in classes]
    trained = positives = 0
    for height in range(101, 300, 2):
        rows = screened(height, wheel)
        labels = np.array([exact(*row) for row in rows])
        trained += len(rows)
        positives += labels.sum()
        for x, hits, null in zip(features(rows), actual, expected):
            hits += np.bincount(x, weights=labels, minlength=len(hits))
            null += np.bincount(x, minlength=len(hits))*labels.mean()
    score = [np.log((hits+4)/(null+4)) for hits, null in zip(actual, expected)]
    print("Training labels, primes", trained, positives)
    tested = primes = selected = good = 0
    null_mean = variance = 0
    for height in range(301, 532, 2):
        rows = screened(height, wheel)
        ranking = sum(w[x] for w, x in zip(score, features(rows)))
        n = len(rows)
        take = n//4
        choice = np.argsort(-ranking, kind="stable")[:take]
        labels = np.array([exact(*row) for row in rows])
        hits = labels.sum()
        tested += n
        primes += hits
        selected += take
        good += labels[choice].sum()
        null_mean += hits*take/n
        variance += hits*take*(n-take)*(n-hits)/(n*n*(n-1))
    print("Fresh labels, primes, picks, hits, expected, SD, ratio, z",
          tested, primes, selected, good, round(null_mean, 5),
          round(sqrt(variance), 5), round(good/null_mean, 6),
          round((good-null_mean)/sqrt(variance), 4))
    assert (trained, positives, tested, primes, selected, good) == (2160, 103, 5243, 103, 1267, 19)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    full()
    reduced()
    print("Python CPU seconds", round(process_time()-start, 3))
