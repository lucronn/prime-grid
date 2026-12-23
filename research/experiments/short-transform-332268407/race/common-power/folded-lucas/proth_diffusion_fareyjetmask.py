"""Exact inverse masking of residue bits using a partially imposed norm equation."""

from collections import Counter
from math import ceil, isqrt
from random import Random
from time import process_time

import numpy as np
from flint import ctx, fmpz


def posterior(width, bits, k, depths, a_start=0, a_step=1, z_start=None, z_step=1):
    """Count class populations from the unique dyadic z per a, using bounded chunks."""
    size = 1 << width
    if z_start is None:
        z_start = -size
    top = max(depths)
    assert top < 61 and a_step % 2 and z_step % 2
    modulus = 1 << top
    stride_inverse = pow(z_step, -1, modulus)
    classes = 1 << bits
    tables = {t: np.zeros(classes, dtype=np.int64) for t in depths}
    chunk = 1 << 15
    for lo in range(0, size, chunk):
        a = a_start+a_step*np.arange(lo, min(lo+chunk, size), dtype=np.int64)
        value = (k-a*a) & (modulus-1)
        z = value
        # This fixed-point iteration gains at least one correct bit per step.
        for _ in range(top-1):
            z = (value-2*z*z) & (modulus-1)
        assert np.all((z+2*z*z-value) % modulus == 0)
        index = ((z-z_start)*stride_inverse) & (modulus-1)
        for t, table in tables.items():
            q = 1 << t
            complete, remaining = divmod(2*size, q)
            labels = a & (classes-1)
            if complete:
                table += complete*np.bincount(labels, minlength=classes)
            if remaining:
                valid = (index & (q-1)) < remaining
                table += np.bincount(labels[valid], minlength=classes)
    return tables


def reverse_draws(table, rng, count):
    """Reveal bits from high to low using the exact posterior at each step."""
    totals = table
    levels = []
    while len(totals) > 1:
        parents = totals[::2]+totals[1::2]
        levels.append((totals[::2], parents))
        totals = parents
    labels = np.zeros(count, dtype=np.int64)
    for left, parent in reversed(levels):
        rolls = rng.integers(parent[labels])
        labels = 2*labels+(rolls >= left[labels])
    assert np.all(table[labels] > 0)
    return labels


def small_checks():
    rng = Random(2026121790)
    compared = 0
    for width in range(3, 8):
        size = 1 << width
        for _ in range(8):
            bits = rng.randint(1, width)
            k = rng.randrange(0, 8*size**2)
            a0, z0 = rng.randint(-size, size), rng.randint(-size, size)
            da, dz = rng.choice((1, 3, 7)), rng.choice((1, 5, 9))
            depths = (width-1, width+1, width+2, 2*width)
            tables = posterior(width, bits, k, depths, a0, da, z0, dz)
            pairs = [(a, a*a+2*z*z+z-k)
                     for a in range(a0, a0+size*da, da)
                     for z in range(z0, z0+2*size*dz, dz)]
            for t, table in tables.items():
                direct = Counter(a % len(table) for a, f in pairs if f % (1 << t) == 0)
                assert table.tolist() == [direct[j] for j in range(len(table))]
                if t <= width+1:
                    assert table.min() == table.max()
                for split in range(bits):
                    prefix = Counter(a >> split for a in direct.elements())
                    totals = table.reshape(-1, 1 << split).sum(axis=1)
                    assert totals.tolist() == [prefix[j] for j in range(len(totals))]
                compared += 1
    print("Independent exhaustive histograms", compared)


def prime_roots(r, bits):
    """Obtain the wanted classes by an independent Euclidean descent."""
    m = 2*r+3
    wanted = []
    for s in range(1, 44, 6):
        n = 1+(29*s*s << m)
        assert n < 1 << (2*m) and n % 24 == 17
        prime = pow(3, (n-1)//2, n) == n-1
        assert prime == bool(fmpz(n).is_prime())
        if prime:
            root = int(fmpz(n-2).sqrtmod(n))
            prev, x = n, min(root, n-root)
            while x*x > n:
                prev, x = x, prev % x
            a = isqrt((n-x*x)//8)
            z = ((x if x % 4 == 1 else -x)-1)//4
            assert a*a+2*z*z+z == (n-1)//8
            assert 0 < a < 1 << (r+8) and abs(z) < 1 << (r+8)
            wanted.append(a % (1 << bits))
    return wanted


def experiment():
    rng = np.random.default_rng(2026121789)
    totals = np.zeros((3, 5))
    sessions = 4096
    for r in range(8, 14):
        width, m = r+8, 2*r+3
        bits = ceil(m/4)
        depths = (width+1, min(4*width//3, m-1), m)
        tables = posterior(width, bits, 5 << (m-3), depths)
        wanted = prime_roots(r, bits)
        print("r, L, target classes", r, bits, wanted)
        for row, t in enumerate(depths):
            table = tables[t]
            assert np.all(table[wanted] > 0)
            if row == 0:
                assert table.min() == table.max()
            hits = 0
            mass = 0
            chance = 0
            for label in wanted:
                probability = table[label]/table.sum()
                samples = reverse_draws(table, rng, 12*sessions).reshape(sessions, 12)
                hits += np.any(samples == label, axis=1).sum()
                mass += probability
                chance += 1-(1-probability)**12
            totals[row] += (len(wanted), mass, chance, hits/sessions, hits)
            print("t, population, min, max, selected class counts, successes", t,
                  table.sum(), table.min(), table.max(), table[wanted].tolist(), hits)
    for count, mass, chance, sample, hits in totals:
        print("Prime count, one draw, twelve draws, observed, hits",
              int(count), mass/count, chance/count, sample/count, int(hits))


def prize_bound():
    width, length, depth = 166096434, 83048202, 221461712
    assert length == ceil(332192807/4)
    assert 2*length <= width+1 < depth <= 3*length
    assert depth-2*length <= width-length
    assert 16*(depth+2)**2 < 1 << 60
    assert (4*(depth+2))**2*(5+2*depth) < 1 << 90
    assert depth % 2 == 0
    gap = 2*width+1-3*depth//2-60
    bias_bits = width+1-depth//2-45
    assert gap == 241 and bias_bits == 55365534
    assert length >= bias_bits+2 and gap >= 2
    print("Relative error exponent, max class exponent, union exponent",
          -gap, 1-bias_bits, 1-bias_bits+26+100)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    prize_bound()
    small_checks()
    experiment()
    print("CPU", process_time()-start)
