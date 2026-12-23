"""Paired-threshold conditioning and affine systems for folded carry reuse."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

from gfn_axis_convolution import DRAW, N, fields, fold, multiply


def parameters():
    large = 1_103_626_242
    qs = fields()[6:]
    assert len(qs) == 5 and max(qs) < large
    assert 2*(F(1, 3)+F(1, 81)+F(1, 1215)) > F(9, 13)
    print("T fields", qs)
    for m, central, denominator, delta, loss, weight in (
        (8, F(5, 8), 64, F(64, 1000), 66, 2078),
        (16, F(3, 4), 32, F(127, 1000), 34, 1151),
    ):
        length = N//m
        assert large < (2*length*delta)**2
        smallest = F(1, denominator)-F(1, 2*DRAW)
        margin = smallest*(1-smallest)/(1+F(3, DRAW))
        assert margin > F(1, loss)
        lower = 3*length*(central/2-F(1, 6)-5*delta/6)/35
        assert lower > weight
        # e > 8/3, so this is a rational upper bound.
        assert (1+large*F(3, 8)**(weight//loss))**m < 2
        bits = (min(qs)**m).bit_length()-1-m-1
        print("Width, Fejer, margin, normalized bits", m, float(lower), float(margin), bits)
        same = 2**51*sum((q-1)*N*256 for q in qs)
        assert same < 2**114
        for menu, count in (("same", same), ("prior", 2**192)):
            cost = (count-1).bit_length()
            # Cost the largest whole number of sixteenths leaving 16 bits.
            sixteenths = (bits-cost-16)*9*DRAW*16//(13*N)
            units = sixteenths*(N//16)
            charge = (13*units+9*DRAW-1)//(9*DRAW)
            assert bits-cost-charge >= 16
            print(menu, "menu bits, units in n/16, ambiguity bits, net",
                  cost, sixteenths, charge, bits-cost-charge)


def unrestricted():
    qs = fields()[6:]
    assert min(qs)**16 > 1 << (462+17)
    assert sum((q-1)*N*256 for q in qs) < 1 << 62
    length = N//16
    lower = 3*(F(3*length, 8)-F(399, 2)-length*(F(1, 6)+5*F(127, 1000)/6))/35
    # Removing at most two draws at each surviving site changes either
    # nominal input probability by no more than 2/DRAW downwards.
    p = F(1, 32)-F(5, 2*DRAW)
    assert p*(1-p) > F(1, 34) and lower > 1134
    assert (1+1_103_626_242*F(3, 8)**(1134//34))**16 < 2
    t = F(5, 4)
    for affected in ((), (1,), (1, 1), (2,)):
        assert sum(t**k-1 for k in affected) <= t**2-1
    assert t**2-1 > 2*(t-1)
    assert N*(t**2-1)/DRAW == 72
    e_upper = F(87, 32)
    assert sum(F(1, factorial(k)) for k in range(8))+F(9, 8*factorial(8)) < e_upper
    chance = e_upper**72/t**400
    assert chance < F(1, 10**7)
    print("Unrestricted margin, Fejer, hit probability", float(p*(1-p)),
          float(lower), float(chance))
    for jobs, retries, reference in (
        (1_562_424, 3_112_512, F("112524.879600")),
        (1_578_221, 3_143_905, F("113642.206628")),
    ):
        steps = jobs*333_192_839+retries*(1 << 20)
        years = chance*steps*F(".00651993273160819188")/31_557_600
        padded = years*F("1.05")
        print("Slots, T4-years, padded years, percent, speedup",
              steps, float(years), float(padded), float(100*padded/reference),
              float(reference/(reference-padded)))


def root_counts():
    counts = Counter()
    for q in (3, 5):
        vectors = list(product(range(q), repeat=4))
        for twist in (1, q-1):
            squares = {x: multiply(x, x, twist, q) for x in vectors}
            linear = []
            for mask in product(range(2), repeat=4):
                linear.append([tuple(i*j for i, j in zip(x, mask)) for x in vectors])
            for k in range(4):
                linear.append([tuple(sum(z*(1+(i+j+k*i*j+k) % (q-1))
                                         for j, z in enumerate(x)) % q for i in range(4))
                               for x in vectors])
            for shift, scalar in product(range(4), range(1, q)):
                unit = tuple(scalar if j == shift else 0 for j in range(4))
                images = [multiply(squares[x], unit, twist, q) for x in vectors]
                for row in linear:
                    histogram = Counter(tuple((u+v) % q for u, v in zip(x, y))
                                        for x, y in zip(images, row))
                    assert max(histogram.values()) <= 16
                    counts[q, twist] += len(vectors)
                    counts["attained"] += sum(k == 16 for k in histogram.values())
    print("Affine root counts including unattained offsets", dict(counts))
    # A singular multiplier at X = 1 in F_5[X]/(X^4-1).
    singular = (4, 1, 0, 0)
    bad = sum(multiply(multiply(x, x, 1, 5), singular, 1, 5) == singular
              for x in product(range(5), repeat=4))
    # Taylor coordinates modulo (X-1)^4.
    repeated = sum(all(sum(x[j]*x[k-j] for j in range(k+1)) % 5 == 0 for k in range(4))
                   for x in product(range(5), repeat=4))
    assert (bad, repeated) == (40, 25)
    print("Nonunit, repeated-factor roots", bad, repeated)


def local(r, s):
    """Compatible joint values mapped to the draw indices permitting them."""
    allowed = defaultdict(set)
    nominal = Counter()
    for j in range(4):
        t = F(2*j+1, 8)
        nominal[int(r+t), int(s+t)] += 1
        inputs = {int(r+t+F(e, 16)) for e in (-1, 1)}
        outputs = {int(s+t+F(e, 16)) for e in (-1, 1)}
        for pair in product(inputs, outputs):
            allowed[pair].add(j)
    chosen = []
    for u in range(2):
        count, w = max((nominal[u, w], w) for w in range(2))
        if not count:
            return allowed, (), None
        chosen.append((u, w))
    slope = chosen[1][1]-chosen[0][1]
    assert slope in (0, 1)
    return allowed, tuple(chosen), slope


def toy():
    # Each integer bit mask records which of the 4^4 distinct tables permit a pair.
    masks = [[0]*4 for _ in range(4)]
    for index, draw in enumerate(product(range(4), repeat=4)):
        for j, u in enumerate(draw):
            masks[j][u] |= 1 << index
    totals = Counter()
    for y, a in product((1, 2, 5, 7, 19, 44, 77, 99, 161, 202, 255, 256), (1, 3)):
        z = a*y*y*pow(7, -1, 257) % 257
        sites = [local(F(y*j % 257, 257), F(z*j % 257, 257)) for j in (64, 16, 4, 1)]
        slopes = []
        for k in range(2):
            available = [s for _, _, s in sites[k::2] if s is not None]
            slopes.append(int(sum(available)*2 > len(available)))
        for q, twist in ((5, 2), (17, 4)):
            assert (4**2-twist) % q and (twist**2+1) % q == 0
            tags = defaultdict(Counter)
            affine = {}
            tables = defaultdict(int)
            weights = Counter()
            for pairs in product(*(row[0] for row in sites)):
                permitted = (1 << 256)-1
                tag = []
                for i, (pair, (allowed, line, slope)) in enumerate(zip(pairs, sites)):
                    permitted &= sum(masks[i][j] for j in allowed[pair])
                    tag.append(None if slope == slopes[i % 2] and pair in line else pair)
                tag = tuple(tag)
                weight = permitted.bit_count()
                assert weight == prod(len(row[0][pair]) for row, pair in zip(sites, pairs))
                u, w = zip(*pairs)
                x = fold(u, 2, twist, q)
                out = fold(w, 2, twist, q)
                offset = tuple((out[j]-slopes[j]*x[j]) % q for j in range(2))
                assert affine.setdefault(tag, offset) == offset
                tags[tag][x] += weight
                square = multiply(x, x, twist, q)
                image = tuple((a*s-v) % q for s, v in zip(square, out))
                tables[image] |= permitted
                weights[image] += weight
                totals["joint vectors"] += 1
            bound = 4*sum(max(row.values()) for row in tags.values())
            for image, admitted in tables.items():
                assert admitted.bit_count() <= weights[image] <= bound
                totals["images"] += 1
                totals["strict union"] += admitted.bit_count() < weights[image]
            totals["tags"] += len(tags)
    assert totals["strict union"] > 0
    same, _, _ = local(F(3, 8), F(3, 8))
    assert sum(map(len, same.values())) == 7 and len(same[0, 0]) == 3
    assert F(3, 4)**4 > F(3, 7)**4
    print("Adversarial toy", dict(totals))


if __name__ == "__main__":
    parameters()
    unrestricted()
    root_counts()
    toy()
