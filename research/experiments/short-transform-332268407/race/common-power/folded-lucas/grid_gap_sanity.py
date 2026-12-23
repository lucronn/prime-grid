"""Fixed gap-12 replication on the two unused nontrivial k classes."""
from math import comb, sqrt

import numpy as np
from flint import ctx, fmpz

from grid_companion_powers import GRID, LAST, SHIFTS, WIDTH, viewer_sieve

ctx.threads = 1
STEP = WIDTH + 1
OFFSETS = [sign * 3**exponent for sign in (-1, 1) for a in range(1, 5)
           for exponent in (a, a + 12)]
SHARED = (5, 7, 13, 73)
assert 3**12 - 1 == 16 * 5 * 7 * 13 * 73
assert set(OFFSETS) <= set(SHIFTS)
assert len(set(u % STEP for u in SHIFTS)) == len(SHIFTS)


def sample(residue):
    low = (1 + 3**16 + STEP - 1) // STEP
    high = (LAST - 3**16) // STEP
    ks = np.arange(low + (residue - low) % 6, high + 1, 6)
    assert residue in (1, 4)
    assert np.all((STEP * ks + 1) % 3 == 0)
    return read_pixels(ks, STEP, OFFSETS)


def read_pixels(ks, step, offsets):
    assert (ks[0]*step + min(offsets)) > 251
    assert (ks[-1]*step + max(offsets)) <= LAST
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function at(n"):source.index("function screen(p)")]
    program = f"""
    const W={WIDTH}, X=Math.floor(W/2), C=X, both=true, downward=false, rowCount=W;
    {mapping}
    if(changeInNumber(-1,-1)!=={STEP}) throw Error("stride");
    const stride={step};
    for (const u of {offsets}) {{
      const high={ks[-1]}*stride+u;
      const line=primeProgression(high,{len(ks)},6*stride);
      for (let i=0; i<line.length; i++) {{
        const n=high-6*i*stride, p=at(n,false), q=at(n,true);
        if(valueAt(p.x,p.y)!==n || valueAt(q.x,q.y)!==n ||
           p.x+q.x!==W || p.y+q.y!==W) throw Error("pixel");
      }}
      process.stdout.write(line.reverse());
    }}
    """
    flags = np.frombuffer(viewer_sieve(LAST, program), dtype=np.uint8)
    numbers = np.array(offsets)[:, None] + step * ks
    independent = np.fromiter((fmpz(int(n)).is_prime() for n in numbers.flat), bool)
    assert np.array_equal(flags, independent)
    print(f"step={step}, k={ks[0]}..{ks[-1]}, {flags.size} pixels, "
          f"{int(flags.sum())} primes, min={numbers.min()}, max={numbers.max()}")
    return numbers, flags.reshape(numbers.shape).astype(bool)


def center_sample(s):
    step = 1 << s
    ks = np.arange(5 if s % 2 else 1, step, 6)
    numbers, flags = read_pixels(ks, step, [1, 3**12])
    assert np.all(numbers[0] % 12 == 5)
    assert not set((numbers % STEP).flat).intersection(u % STEP for u in SHIFTS)
    # A direct Proth test for every center, independent of the viewer sieve.
    for n, prime in zip(numbers[0].tolist(), flags[0], strict=True):
        assert (pow(3, (n-1)//2, n) == n-1) == prime
    return numbers, flags


def strata(numbers, flags, divisors):
    allowed = np.ones_like(flags)
    for prime in divisors:
        allowed &= numbers % prime != 0
    assert np.all(allowed[flags])
    if divisors == SHARED:
        assert np.array_equal(allowed[::2], allowed[1::2])
    for i in range(0, len(flags), 2):
        for block in range(12):
            sl = slice(block * flags.shape[1] // 12, (block + 1) * flags.shape[1] // 12)
            keep = allowed[i, sl] & allowed[i + 1, sl]
            left, right = flags[i:i + 2, sl][:, keep]
            if left.size:
                yield left.size, int(left.sum()), int(right.sum()), int((left & right).sum())


def summarize(label, groups):
    # One hypergeometric match count per disjoint line pair and block.
    pmf = np.ones(1)
    eligible = hits = mean = variance = 0
    for n, a, b, observed in groups:
        eligible += n
        hits += observed
        mean += a * b / n
        if n > 1:
            variance += a * b * (n - a) * (n - b) / (n**2 * (n - 1))
        denominator = comb(n, b)
        local = [comb(a, i) * comb(n - a, b - i) / denominator
                 for i in range(min(a, b) + 1)]
        pmf = np.convolve(pmf, local)
    support = np.arange(pmf.size)
    assert np.isclose(pmf.sum(), 1)
    assert np.isclose((support * pmf).sum(), mean)
    assert np.isclose(((support - mean)**2 * pmf).sum(), variance)
    lo, hi = np.searchsorted(pmf.cumsum(), [.025, .975])
    print(f"{label}: {hits}/{eligible}, mean {mean:.3f}, ratio {hits / mean:.5f}, "
          f"SD {sqrt(variance):.3f}, 95% [{lo}, {hi}], upper tail {pmf[hits:].sum():.5g}")


if __name__ == "__main__":
    samples = [sample(r) for r in (1, 4)]
    centers = [center_sample(s) for s in (13, 14)]
    assert np.unique(np.concatenate([n.ravel() for n, _ in centers])).size == 8192
    all_small = tuple(p for p in range(5, 252) if fmpz(p).is_prime())
    for name, primes in [("raw", ()), ("shared", SHARED), ("5..251", all_small)]:
        first, second = [list(strata(ns, flags, primes)) for ns, flags in samples]
        summarize(name + " k=1", first)
        summarize(name + " k=4", second)
        summarize(name + " pooled", first + second)
        center_groups = [group for ns, flags in centers for group in strata(ns, flags, primes)]
        summarize(name + " Proth centers", center_groups)
        print("Surviving center primes and neighbor primes",
              sum(g[1] for g in center_groups), sum(g[2] for g in center_groups))
