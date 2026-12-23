"""Short deterministic binary questions on whole high blocks of the screened cube."""

from collections import Counter
from fractions import Fraction as F
from itertools import accumulate, product
from math import comb, prod
from random import Random

from flint import ctx

from quadratic_line_radius_bilateral import positive_parity
from quadratic_line_radius_moments import response_prices
from quadratic_line_radius_strip_cube import crt, vertices
from quadratic_line_radius_strip_flats import CAP, DEBIT, DEFECT, HIGH, LOW, M, N, inputs, pairs
from quadratic_line_radius_strip_repair import word


RUNS = (170, 84, 42, 20, 10, 4)
BLOCKS = N//M


def tags25(rows):
    counts = [(164, 8), (62, 16), (51, 32), (25, 64)]
    if rows == 8:
        counts.append((12, 128))
    counts.append((40, 24))
    tags = [offset+i % 8 for count, offset in counts for i in range(count)]
    tags += [1+i % 7 for i in range(BLOCKS-len(tags))]
    return tags


def tags23(blocks):
    tags = []
    for bit, width in enumerate(RUNS, 1):
        tags.extend((1 << bit)+(i % 2) for i in range(width))
    return tags+[1]*(blocks-len(tags))


def transform(tags):
    size = 1 << max(tags).bit_length()
    counts = Counter(tags)
    spectrum = [counts[t] for t in range(size)]
    stride = 1
    while stride < size:
        for j in range(size):
            if not j & stride:
                a, b = spectrum[j], spectrum[j+stride]
                spectrum[j], spectrum[j+stride] = a+b, a-b
        stride *= 2
    weights = [(len(tags)-v)//2 for v in spectrum]
    direct = [sum((v & t).bit_count() % 2 for v in tags) for t in range(size)]
    assert weights == direct
    return weights


def sign_bound(r, z):
    f = F(r, BLOCKS)
    rho = z/N
    joint = rho*(rho+DEFECT*(CAP-rho))
    exact = comb(M*r, 2)*joint+M*comb(r, 2)*(CAP*rho-joint)
    relaxed = f*f*pairs(z)[0]
    assert exact <= relaxed
    return max(2*f*z-1, 1-2*f*z+4*relaxed)


def project(tags, groups, limit):
    weights = transform(tags)
    if groups == 6:
        for t, r in enumerate(weights):
            count = sum(v for j, v in enumerate(RUNS, 1) if t >> j & 1)
            assert r == (len(tags)-sum(RUNS)//2 if t & 1 else count)
    distribution = Counter(weights)
    miss = 0
    for r, multiplicity in distribution.items():
        low, high = sign_bound(r, LOW), sign_bound(r, HIGH)
        assert 0 <= high <= low <= 1
        miss += multiplicity*low**groups
    floor = 1-miss/len(weights)-groups*DEBIT/5
    total = M*groups*len(tags)
    rows = [M*groups*weights[2**j] for j in range(max(tags).bit_length())]
    replies = max(i+(v-1).bit_length() for i, v in enumerate(rows, 1))
    assert replies == limit
    visits = max(a+v-1 for a, v in zip(accumulate(rows), rows))
    prices = response_prices(total, replies)
    print("Groups, blocks, replies, slots, floor, max weight", groups, len(tags),
          replies, total, float(floor), max(weights))
    print("Rows, separate and packed visits, seconds/reply", rows, visits,
          total+max(rows)-1, prices)
    print("Seconds/visit range", prices[-1]*replies/visits, (prices[0]+1)*replies/visits)
    if groups == 6:
        print("Full padded budget", response_prices(groups*N, replies))
    return floor


def lower_limit():
    """Exact rational checks for the hidden-placement experiment."""
    rate = F("1.36e-7")
    upper = F("1.361e-7")
    size = 2**100
    leaves = 2**22
    assert F(".76936")*rate > F(".87")/2**23
    assert (rate*size+1)/(size-leaves) < upper < CAP
    # First five terms of inclusion-exclusion give an upper bound.
    bound = sum((-1)**(i+1)*comb(leaves, i)*upper**i for i in range(1, 6))
    assert bound < F(".436")
    print("22 binary answers, one proposed address, upper", float(bound))


def convolution():
    # Weighted support laws with repetitions, including a fully cancelling pair.
    patterns = [(), (0,), (1,), (0, 1), (0, 8), (1, 4, 5), (0, 2, 4, 6)]
    cases = 0
    for tags in (tags25(8), tags23(453)):
        q = 1 << max(tags).bit_length()
        pmf = Counter()
        for mass, subset in enumerate(patterns, 1):
            value = 0
            for i in subset:
                value ^= tags[i]
            pmf[value] += mass
        assert tags[0] == tags[8]
        dist = Counter({0: 1})
        for exponent in range(1, 7):
            new = Counter()
            for i, j in product(dist, pmf):
                new[i ^ j] += dist[i]*pmf[j]
            dist = new
            rhs = sum(sum((-1)**((t & j).bit_count())*w for j, w in pmf.items())**exponent
                      for t in range(q))
            assert rhs == q*dist[0]
            cases += 1
    print("Exact convolution checks", cases)


def high_rows(blocks, row):
    if row == 0:
        return list(range(1, sum(RUNS), 2))+list(range(sum(RUNS), blocks))
    first = sum(RUNS[:row-1])
    return list(range(first, first+RUNS[row-1]))


def recover(flags, tags, size, stats):
    length = len(tags)
    expanded = [t for _ in flags for t in tags for _ in range(size)]
    values = [bit for group in flags for bit in group[:size*length]]
    answer = word(expanded, values)
    for row in range(max(tags).bit_length()):
        if len(flags) == 6:
            indices = high_rows(length, row)
        else:
            indices = [h for h, label in enumerate(tags) if label >> row & 1]
        selected = [(i*length+j)*size+v for i in range(len(flags))
                    for j in indices for v in range(size)]
        assert selected == [i for i, x in enumerate(expanded) if x >> row & 1]
        odd = sum(values[i] for i in selected) % 2
        assert odd == answer >> row & 1
        stats["rows"] += 1
        if not odd:
            continue
        path = row+1
        while len(selected) > 1:
            half = len(selected)//2
            if sum(values[i] for i in selected[:half]) % 2:
                selected = selected[:half]
            else:
                selected = selected[half:]
            path += 1
        assert values[selected[0]]
        stats["found"] += 1
        stats["multiple"] += sum(values) > 1
        stats["max depth"] = max(stats["max depth"], path)
        return
    assert not answer
    stats["zero"] += 1


def miniatures():
    random = Random(250512)
    H = 11
    periods = [7, 17, H]
    Q = prod(periods)
    stats = Counter()
    for a in (11, 13):
        X = 2**a
        labels = [(X-1)**2-X*((1+2*j+Q) % (2*Q)-Q)**2 for j in range(Q)]
        tape = [positive_parity(x) if x > 0 else 0 for x in labels]
        for trial in range(6):
            flags = []
            for group in range(6):
                local = []
                for p in periods[:-1]:
                    while True:
                        start, x, y = (random.randrange(p) for _ in range(3))
                        cube = vertices(start, [x, y], p)
                        if all(labels[i] % p for i in cube):
                            local.append(cube)
                            break
                a0, b = random.randrange(H), random.randrange(H)
                first = [crt([v[i] for v in local]+[a0+b*i], periods) for i in range(4)]
                step = crt([0, 0, 4*b], periods)
                cycle = []
                for h in range(H):
                    for i, origin in enumerate(first):
                        j = (origin+h*step) % Q
                        assert j % H == (a0+(i+4*h)*b) % H
                        assert all(j % p == v[i] for p, v in zip(periods, local))
                        cycle.append(tape[j])
                flags.append((cycle*(BLOCKS//H+1))[:4*BLOCKS])
            for rows in (7, 8):
                recover(flags[:5], tags25(rows), 4, stats)
            for blocks in (452, 453):
                recover(flags, tags23(blocks), 4, stats)
    print("Signed search controls", dict(stats))
    assert stats["multiple"] and stats["zero"] and stats["found"]+stats["zero"] == 48


if __name__ == "__main__":
    ctx.threads = 1
    inputs()
    assert project(tags25(7), 5, 25) < F(1, 2) < project(tags25(8), 5, 25)
    assert project(tags23(452), 6, 23) < F(1, 2) < project(tags23(453), 6, 23)
    lower_limit()
    convolution()
    miniatures()
