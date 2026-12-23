"""Exact checks for simultaneous isolation of keys on intercept subcubes."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from itertools import combinations, product
from random import Random

from prime_norm_window_wheel_caps import CHARGED, YEAR


def det(x, y):
    return (x[0]-x[1])*(y[0]-y[2])-(x[0]-x[2])*(y[0]-y[1])


def determinants():
    stats = Counter()
    rng = Random(286)
    for a in range(10):
        base, wheel, q, radius = 256, 7, 11, 2**18
        power = 2**a
        for _ in range(120):
            h = rng.randrange(1, q)
            slope = 3+2*((h*radius+rng.randrange(q))//q)
            g = q*slope-2*h*radius
            origin = rng.randrange(base)
            linear = 72*origin+21
            z = [27*wheel*n for n in rng.sample(range(-128, 129), 3)]
            energy = [(36*base*v+linear)*v for v in z]
            lift = [v//(27*wheel) for v in energy]
            rank = [n*pow(slope, -1, power) % power for n in lift]
            u = [(v-i*slope)//power for v, i in zip(lift, rank)]
            j = [g*i+q*power*v for i, v in zip(rank, u)]
            assert det(z, j) == g*det(z, rank)+q*power*det(z, u)
            assert det(z, j) % base == 0
            assert det(z, rank) % min(power, base) == 0
            assert (rank[0]-rank[1])*det(z, u) == (
                (z[0]-z[1])*det(rank, u)+(u[0]-u[1])*det(z, rank))
            for y in (rank, j):
                curvature = 36*base*(z[0]-z[1])*(z[0]-z[2])*(y[1]-y[2])
                full = (linear+36*base*(z[1]+z[2]))*det(z, y)+curvature
                assert full == det(energy, y)
                stats["noncollinear"] += full != curvature
                stats["identities"] += 1
            assert q*det(energy, j) == 27*wheel*2*h*radius*det(rank, j)
            assert det(energy, rank) == 27*wheel*power*det(u, rank)
            if power <= base:
                k = det(z, rank)//power
                check = g*k*(rank[0]-rank[1])+q*(z[0]-z[1])*det(rank, u)
                assert check % min(power, base//power) == 0
                stats["middle"] += 1
    for dx in range(2, 40):
        x, y = -dx, dx
        assert abs(36*(x+y)+21)*abs(x-y) < 15*(x-y)**2
        stats["opposite signs"] += 1
    print("quadratic controls", dict(stats))


def gap_controls():
    bits, start, gap = 15, 8, 4
    radius = 1 << bits
    sparse = defaultdict(list)
    for count in range(4):
        for mask in combinations(range(bits+4), count):
            width = max((n for n in range(bits-start+1)
                         if any(not set(mask).intersection(range(left, left+n))
                                for left in range(start, bits-n+1))), default=0)
            for signs in product((-1, 1), repeat=count):
                delta = sum(sign*2**i for sign, i in zip(signs, mask))
                sparse[delta].append(width)
    stats = Counter()
    for q in (5, 7, 11, 13):
        shifts = sorted({(h, (h*radius+b)//q) for h in range(1, q) for b in range(q)})
        for (h1, t1), (h2, t2), (h, t) in product(shifts, repeat=3):
            for d in range(-3, 4):
                offset = t1-t2+(3+2*t)*d
                numerator = h1-h2+2*h*d
                error = q*offset-radius*numerator
                assert abs(error) < 2**start
                stats["offsets"] += 1
                if offset not in sparse:
                    continue
                for width in sparse[offset]:
                    if width >= gap:
                        assert numerator % q == 0 and error % q == 0
                        stats["valid"] += 1
                        stats["equal numerator"] += h1 == h2 and not d
                        stats["other coincidences"] += bool(d)
                    elif width >= 1:
                        stats["short failures"] += numerator % q != 0
    assert all(stats[k] > 0 for k in ("valid", "short failures", "equal numerator",
                                       "other coincidences"))
    print("gap controls", len(sparse), dict(stats))


def adaptive():
    stats = Counter()
    for bits in range(5, 10):
        size = 1 << bits
        for hidden in range(2, bits):
            # Exact singleton keys with an optional pair in the same subcube.
            for duplicate in (False, True):
                target = [(v*13+7) % size for v in range(size)]
                if duplicate:
                    target[1] = target[0]
                cells = defaultdict(list)
                for v in range(size):
                    visible = 0
                    mask = 0
                    guesses = []
                    for j in range(bits-hidden):
                        pos = (visible*3+5*j+1) % bits
                        while mask >> pos & 1:
                            pos = (pos+1) % bits
                        mask |= 1 << pos
                        visible = v & mask
                        if j == 0:
                            guesses.append((visible*13+7) % size)
                    guesses.append(((visible | ((size-1) ^ mask))*13+7) % size)
                    cells[mask, visible, tuple(guesses)].append(v)
                good_count = 0
                for (_, _, path), values in cells.items():
                    assert len(values) == 1 << hidden
                    outputs = [target[v] for v in values]
                    if len(set(outputs)) < len(values):
                        stats["exceptional"] += 1
                    else:
                        found = sum(output in path for output in outputs)
                        assert found <= len(path)
                        good_count += found
                    stats["cells"] += 1
                assert good_count*2**hidden <= 2*size
                # With the intercept revealed we can compute the unique correct key.
                informed = [(v*13+7) % size for v in range(size)]
                assert sum(k == j for k, j in zip(informed, target)) > 2*size//2**hidden
    assert stats["exceptional"] > 0
    # A single leaked bit on the first miss permits three hits with two queries.
    covered = {v for v in range(4) if v == 0 or v == (1 if v % 2 else 2)}
    assert len(covered) == 3
    print("adaptive partitions", dict(stats), "leaky hits", len(covered))


def physical():
    b, r, t, p, s = 110730962, 166096404, 55365443, 48402918, 19
    low, high = 54000000, 56000000
    assert r+1-b == t and t+low+166 < b and t+s+1 < high
    # An opposite-sign pair is allowed to share a rank.
    assert b+2+max(3*186, low+99+2*(s-1)) < r+128
    assert high+100 < r+65
    # Same-sign widths from 15*dx**2 <= 27 BP(2RS+2**(a+100)).
    assert p+(r+129)+s+2-b < 2*52000000
    assert p-2+65-7 > 48000000
    assert min(low, b-high) >= 54000000
    assert t+s+1-low < 1366000
    assert 1+max(65+1366000+s, 62+52000000+s+101) < low
    assert 65+1366000+s < 48000000
    assert b+2+3*(s-1) == b+56
    assert p-2-6*s > 56+100+s+1
    mask = 2500000
    slots = 2**23
    assert (r+128-90)//64 > mask
    assert r+240 < 2**28 and 2**62+1 < 2**64
    assert 2*2**62+(2**s-1)*5*2**62 < 2**85
    assert 23000000+2*(23+mask)+t+8+mask+28*mask-r-240 < -10000000
    risk = D(120)*(2**(s+1)-1)*D(2)**-60+D(2)**-77
    assert risk < D("1.11e-10")
    for name, seconds in (("year", YEAR), ("residual", YEAR-CHARGED)):
        queries = int(seconds*320*10**9*8)
        for per_key, debit in ((4*slots, D(0)), (64, D(0)), (1, risk)):
            width = 1
            while D(queries*per_key)/2**width+debit >= D(".5"):
                width += 1
            answer = D(queries*per_key)/2**width+debit
            assert 2*(answer-debit)+debit >= D(".5")
            if name == "year":
                assert width == {4*slots: 93, 64: 74, 1: 68}[per_key]
            print(name, per_key, width, float(answer), "previous", float(2*answer-debit))


if __name__ == "__main__":
    physical()
    determinants()
    gap_controls()
    adaptive()
