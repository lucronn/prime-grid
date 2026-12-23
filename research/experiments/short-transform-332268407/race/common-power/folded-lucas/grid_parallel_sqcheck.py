"""Check the installed Prime Grid's pixel and parity predictions on unused strips."""
from math import ceil, exp, expm1, isqrt, log, log1p, prod
from time import perf_counter

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_parallel_smoothcount import prime_counts
from grid_parallel_sqchain import EXPONENT, TOTAL, checkpoints, cubic_pair, seed, trace
from grid_parallel_sqfold import screen, strip
from grid_strip_holdout import LAST, Score

SPLIT_CLASSES = (1, 5, 19, 23)
LIMIT = 80_000_000


def source_predictions(f):
    total = 2 * 3**f
    radius = isqrt(total)
    assert radius % 2 == 1 and total < LAST
    raw = viewer_sieve(LAST, f"""
        const bits = new Uint8Array({(radius + 1) // 2});
        for (let i = 0; i < bits.length; i++) {{
            const n = {total} - (2*i+1)**2;
            bits[i] = primeProgression(n, 1, 2)[0];
        }}
        process.stdout.write(bits);
    """)
    pixels = np.frombuffer(raw, dtype=np.uint8).astype(bool)
    marks = np.zeros_like(pixels)
    for i, pixel in enumerate(pixels):
        t = 2*i + 1
        n = fmpz(total - t*t)
        assert pixel == bool(n.is_prime())
        if t % 3:
            divisor_count = prod(k + 1 for _, k in n.factor())
            marks[i] = (divisor_count // 2) % 2
    return pixels, marks


def previous_labels():
    # Strips with different (f,a) can still contain identical integers.
    controls = {
        7: range(64, 1025, 64),
        9: range(128, 1025, 128),
        11: (512, 1024),
        17: (48, 64, 80, 96, 112, 128, 144, 160, 192, 256),
    }
    seen = set()
    for f, shifts in controls.items():
        limit = isqrt(2*3**f) // 2 * 2
        for a in shifts:
            y = 3**a
            total = 2*3**(2*a+f)
            seen.update(total - (1+y*j)**2 for j in range(-limit, limit+1, 2))
    return seen


def verify_labels(f, a, positions, wheel, seen):
    total = 2 * 3**f
    y = fmpz(3)**a
    assert y > 4*total
    passes = screen(f, a, positions, 719)
    prime = np.zeros_like(passes)
    reference = 0
    repeats = 0
    for i, pos in enumerate(positions):
        j = int(pos)
        n = total*y*y - (1 + y*j)**2
        assert passes[i] == (n.gcd(wheel) == 1)
        value = int(n)
        if value in seen:
            repeats += 1
            passes[i] = False
            continue
        seen.add(value)
        if not passes[i]:
            continue
        reference += 1/log(n)
        c, denominator = seed(n)
        t = c*pow(denominator, -1, n) % n
        x, h = checkpoints(t, a, n)
        candidate = cubic_pair(trace(h, total-j*j, n), trace(x, 2*abs(j), n), n) == 0
        assert candidate == bool(n.is_probable_prime())
        if candidate:
            assert trace(t, (n+1)//3, n) == n-1
        prime[i] = candidate
    return passes, prime, reference, repeats


def holdout(sources, seen, offset, multiplier):
    wheel = fmpz.primorial_ui(719)
    scores = {k: Score() for k in ("source prime", "source mark", "folded parity")}
    exponents = set()
    total_count = repeats = 0
    reference = 0
    for f, (pixels, marks) in sources.items():
        # All second-pass f=13 labels already occurred at f=17.
        if offset == 2 and f == 13:
            continue
        for a in range(24+offset, 129, 4):
            e = f+2*a
            if (f == 17 and a % 16 == 0) or not fmpz(e).is_prime():
                continue
            assert e not in exponents
            exponents.add(e)
            width = a & -a
            positions, folded = strip(f, a, width, marks)
            total_count += len(positions)
            indices = np.abs(1 + positions)//2
            passes, prime, estimate, repeated = verify_labels(f, a, positions, wheel, seen)
            repeats += repeated
            reference += estimate * multiplier
            for score, rule in zip(scores.values(), (pixels[indices], marks[indices], folded), strict=True):
                score.add(passes.sum(), (passes & rule).sum(), prime.sum(), (prime & rule).sum())
    assert len(exponents) == (29 if offset == 0 else 19)
    print("Strips, distinct new labels, repeats, local estimate",
          len(exponents), total_count-repeats, repeats, reference)
    for name, score in scores.items():
        score.report(name)
    return scores


def controls(multiplier):
    sources = {f: source_predictions(f) for f in (13, 15, 17)}
    print("Source pixels and primes", sum(len(p) for p, _ in sources.values()),
          sum(int(p.sum()) for p, _ in sources.values()))
    seen = previous_labels()
    original = len(seen)
    first = holdout(sources, seen, 0, multiplier)
    second = holdout(sources, seen, 2, multiplier)
    print("All distinct new labels", len(seen)-original)
    for name, score in first.items():
        combined = Score(**{field: value + getattr(second[name], field)
                            for field, value in vars(score).items()})
        combined.report(name)


def l_value():
    """L(1, chi_24) from its eight residue classes and the real quadratic unit."""
    negative = (7, 11, 13, 17)
    value = (sum((arb(i)/24).digamma() for i in negative)
             - sum((arb(i)/24).digamma() for i in SPLIT_CLASSES)) / 24
    assert value.overlaps((5 + 2*arb(6).sqrt()).log() / arb(6).sqrt())
    return float(value)


def viewer_screen():
    # Each odd value occurs in both halves. Read one copy in batches.
    tracked = (-1301754, -1301748, 1301722, -1301718, 1301644, -1301586, 1301562)
    hits = {j: [] for j in tracked}
    count = 1  # two
    through_80m = 1
    eligible = 0
    # Conditional Bateman-Horn heuristic. The note derives the tail correction.
    log_density = log(3 / l_value())
    rollback = 0
    assert EXPONENT == 13 * 2**23 and LAST < 2**30
    size = 2**23
    for lo in range(3, LAST + 1, 2*size):
        hi = min(lo + 2*size - 2, LAST)
        length = (hi-lo)//2 + 1
        raw = viewer_sieve(LAST, f"""
            process.stdout.write(primeProgression({hi}, {length}, 2));
        """)
        assert len(raw) == length
        q = hi - 2*np.flatnonzero(np.frombuffer(raw, dtype=np.uint8))
        count += len(q)
        through_80m += int((q <= LIMIT).sum())
        if lo <= LIMIT:
            small = q[(q >= 5) & (q <= LIMIT)]
            split = np.isin(small % 24, SPLIT_CLASSES)
            log_density -= 2*np.log1p(-1.0 / small[split]).sum()
            log_density -= np.log1p(-1.0 / small[~split]**2).sum()
            rollback += np.log1p(-2.0 / small[split & (small > 719)]).sum()
        # T is 6 times a square. For q>=5 only these classes can divide a target.
        q = q[np.isin(q % 24, SPLIT_CLASSES)]
        eligible += len(q)
        y = 3**13 % q
        for _ in range(23):
            y = y*y % q
        for j in tracked:
            # Reduce after each product so every intermediate fits signed int64.
            linear = ((TOTAL-j*j) % q * y - 2*j) % q
            for p in q[linear*y % q == 1].tolist():
                z = pow(3, EXPONENT, p)
                assert fmpz(p).is_prime() and (TOTAL*z*z - (1+j*z)**2) % p == 0
                hits[j].append(p)
    assert count == prime_counts(LAST)[LAST]
    assert through_80m == prime_counts(LIMIT)[LIMIT]
    print("Primes through 80M, through last, eligible", through_80m, count, eligible)
    assert sum(bool(v) for v in hits.values()) == 4
    for j, divisors in hits.items():
        print("Pixel, j, factors", TOTAL-(j+1)**2, j, sorted(divisors))
    return exp(log_density), exp(log_density + rollback)


def model(multiplier):
    # The 80M cohort includes every prime in the merged cohort and vice versa.
    # Using that earlier count avoids an independence assumption for the extra cuts.
    count = 124_468
    probability = multiplier / (2*EXPONENT*log(3) + log(TOTAL))
    print("Heuristic 80M per input, expected primes, independent probability",
          probability, count*probability, -expm1(count*log1p(-probability)))
    print("Equal odds independent tests for half", ceil(log(0.5)/log1p(-probability)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 128
    start = perf_counter()
    large, small = viewer_screen()
    print("Viewer seconds", round(perf_counter()-start, 3))
    print("Heuristic multipliers at 80M and 719", large, small)
    model(large)
    controls(small)
    print("Total seconds", round(perf_counter()-start, 3))
