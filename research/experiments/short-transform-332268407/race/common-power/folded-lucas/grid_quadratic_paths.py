"""Rank quadratic paths by modular root counts, then read the HTML Prime Grid."""
from math import prod

import numpy as np
from flint import arb, ctx, fmpz

from grid_companion_powers import viewer_sieve
from grid_straight_transfer import STOP as BOUND
from grid_strip_holdout import BLOCK, CUTOFF, PRIMES, Score
from mersenne_grid_selection import GRID, LAST, WIDTH
from proth_interval_budget import mertens

VISIBLE = range(8192, 23168)
EXTENSION = range(23170, 38146)
DEEP = 4096
GROUPS = ("bottom", "middle", "top")
SIZE = 64


def admissible(c, p):
    """Count allowed steps by the quadratic character, independently of the sieve."""
    symbol = pow(1-4*c, (p-1)//2, p)
    return p if symbol == p-1 else p-1-symbol


def ranked_paths():
    """Sort by exact integer products. Every path has the same denominator."""
    constants = np.arange(1, 16_384, 2)
    primes = [p for p in PRIMES if CUTOFF < p <= DEEP]
    numerators = np.ones(len(constants), dtype=object)
    for i in range(0, len(primes), 4):
        # Four factors fit in 48 bits. Accumulate the rest in Python integers.
        chunk = np.ones(len(constants), dtype=np.int64)
        for p in primes[i:i+4]:
            j = np.arange(p)
            roots = np.bincount((-j*(j+1)) % p, minlength=p)
            chunk *= p-roots[constants % p]
        numerators *= chunk
    order = np.argsort(numerators, kind="stable")
    starts = (0, (len(order)-SIZE)//2, len(order)-SIZE)
    indices = np.array([order[start:start+SIZE] for start in starts])
    chosen = constants[indices]
    assert chosen[-1, -1] == 2141
    # Check every selected score by computing the discriminant's character.
    for c, index in zip(chosen.flat, indices.flat, strict=True):
        assert prod(admissible(int(c), p) for p in primes) == numerators[index]
    denominator = prod(p-1 for p in primes)
    return chosen, np.array(numerators[indices]/denominator, dtype=float)


def viewer_flags(steps, constants):
    """Run the viewer's actual sieve and check both mirrored pixel addresses."""
    source = GRID.with_name("Explore Prime Grid.html").read_text()
    mapping = source[source.index("function numberAt("):source.index("function changeInNumber(")]
    upper = steps[-1]*(steps[-1]+1)+16_383
    data = viewer_sieve(max(upper, LAST), f"""
    const W={WIDTH}, C=(W-1)/2, both=true, visible={str(steps == VISIBLE).lower()};
    const offsets={constants.ravel().tolist()}, result=Buffer.alloc({len(steps)*constants.size});
    {mapping}
    let pos=0;
    for(let t={steps.start}; t<{steps.stop}; ++t) {{
        const high=t*(t+1)+16383, line=primeProgression(high,8192,2);
        for(const c of offsets) {{
            const n=t*(t+1)+c, y=Math.floor(({LAST}-n)/W), x={LAST}-n-y*W;
            if((y>=0)!==visible || x<0 || x>=W ||
               numberAt(x,y)!==n || numberAt(W-1-x,W-1-y)!==n)
                throw new Error("Coordinate mismatch");
            result[pos++]=line[(16383-c)/2];
        }}
    }}
    process.stdout.write(result);
    """)
    return np.frombuffer(data, np.uint8).reshape(len(steps), *constants.shape)


def screens(labels):
    """Use ordinary division on the labels independently of the path ranking."""
    values = labels.ravel()
    ids = np.arange(values.size)
    for p in PRIMES:
        if p > DEEP:
            break
        ids = ids[values[ids] % p != 0]
        if p == CUTOFF:
            shallow = np.zeros(values.size, dtype=bool)
            shallow[ids] = True
    deep = np.zeros(values.size, dtype=bool)
    deep[ids] = True
    return shallow.reshape(labels.shape), deep.reshape(labels.shape)


def compare(prime, eligible, cutoff):
    """Collect hits and compare against uniform picks within each 256-step block."""
    starts = np.arange(0, len(prime), BLOCK)

    def blocks(mask):
        return np.add.reduceat(mask.sum(axis=2), starts, axis=0)

    counts = blocks(eligible)
    hits = blocks(prime)
    assert not np.any(prime & ~eligible)
    for index, group in enumerate(GROUPS):
        count = counts[:, index].sum()
        found = hits[:, index].sum()
        print(cutoff, group, count, found, f"{found/count:.8%}")
    score = Score()
    score.add(counts.sum(axis=1), counts[:, -1], hits.sum(axis=1), hits[:, -1])
    score.report(f"Top vs all, cutoff {cutoff}")
    middle_mean = (counts[:, -1]*hits[:, 1]/counts[:, 1]).sum()
    print("Matched middle mean and ratio", round(middle_mean, 4), round(score.hits/middle_mean, 7))
    return score


def trace(steps, labels, prime):
    """Seven consecutive prime stops on the highest-scoring path."""
    part = slice(steps.index(15659), steps.index(15667)+1)
    assert prime[part, -1, -1].tolist() == [0]+[1]*7+[0]
    for t, n in zip(steps[part], labels[part, -1, -1], strict=True):
        y, x = divmod(LAST-int(n), WIDTH)
        print("t, n, (x,y)", t, n, (x, y))


def run(steps, constants):
    t = np.arange(steps.start, steps.stop)[:, None, None]
    labels = t*(t+1)+constants
    assert 2*steps.start+2 > int(np.ptp(constants))
    assert (labels.max() <= LAST if steps == VISIBLE else labels.min() > LAST)
    print("Range, distinct labels", steps, labels.size)
    shallow, deep = screens(labels)
    pixels = viewer_flags(steps, constants)
    independent = np.fromiter((fmpz(int(n)).is_prime() for n in labels.flat),
                              dtype=np.uint8, count=labels.size)
    assert np.array_equal(pixels.ravel(), independent)
    print("Prime flags checked", pixels.size, "bright", pixels.sum())
    a = compare(pixels, shallow, CUTOFF)
    b = compare(pixels, deep, DEEP)
    if steps == VISIBLE:
        assert (a.picks, b.picks, a.hits) == (200_760, 140_293, 110_869)
        trace(steps, labels, pixels)
    else:
        assert (a.picks, b.picks, a.hits) == (200_559, 143_276, 103_179)


def transfer_limits():
    """Bounds on the local score beyond the existing Proth sieve."""
    assert BOUND == 17_873_999_521
    ceiling = mertens(2**64, 1)/mertens(BOUND, -1)
    threshold = (2*arb(8192*100).log()/(BOUND-1)).sqrt().exp()
    assert ceiling < arb("1.881") and threshold < arb("1.00003904")
    print("Score ceiling through 2^64", ceiling)
    print("99% bound for 8192 random translated wheel scores", threshold)


def main():
    assert BLOCK == 256 and CUTOFF == 251 and VISIBLE.stop < EXTENSION.start
    constants, scores = ranked_paths()
    print("Top eight c", constants[-1, -1:-9:-1])
    print("Mean scores", scores.mean(axis=1))
    print("Highest score", scores[-1, -1])
    for steps in (VISIBLE, EXTENSION):
        run(steps, constants)
    transfer_limits()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    main()
