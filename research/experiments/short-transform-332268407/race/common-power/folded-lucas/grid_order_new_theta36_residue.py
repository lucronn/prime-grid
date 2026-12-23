"""Weighted residue parities on affine prime lines. No prize-size oracle."""
from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import gcd, log2, prod
from random import Random

from flint import arb, ctx, fmpz, nmod_poly

from grid_circle_certified import FACTORS, verify
from grid_order_new_theta36_line import K_BITS, coefficients, raw_rates
from grid_strip_holdout import small_primes


LENGTH = 18_400_000


@dataclass
class Code:
    length: int
    blocks: tuple  # Each pair specifies a modulus and the weight of a bit.
    radius: int

    def word(self, index):
        return tuple(1 << (index % d) for d, _ in self.blocks)

    def distance(self, left, right):
        return sum(w*(a ^ b).bit_count() for (_, w), a, b in
                   zip(self.blocks, left, right, strict=True))

    def decode(self, received):
        """Return an index and the numerator of its acceptance probability."""
        singles = [(d, bits.bit_length()-1) for (d, _), bits in
                   zip(self.blocks, received, strict=True) if bits.bit_count() == 1]

        def visit(start, residue, modulus):
            if modulus >= self.length:
                distance = self.distance(received, self.word(residue))
                if distance < self.radius:
                    return residue, self.radius-distance
                return None
            for pos in range(start, len(singles)):
                d, value = singles[pos]
                common = gcd(modulus, d)
                if (value-residue) % common or common == d:
                    continue
                reduced = d//common
                inverse = pow(modulus//common, -1, reduced)
                offset = ((value-residue)//common * inverse) % reduced
                candidate = residue + modulus*offset
                if candidate < self.length:
                    found = visit(pos+1, candidate, modulus*reduced)
                    if found is not None:
                        return found
            return None

        return visit(0, 0, 1) or (None, 0)


def make_code(limit):
    blocks = []
    overlaps = [(1, 0)]
    for p in small_primes(limit):
        weight = round(100*log2(p))
        power, subtotal = p, 0
        previous = overlaps.copy()
        while power <= limit:
            blocks.append((power, weight))
            subtotal += weight
            overlaps.extend((h*power, score+subtotal) for h, score in previous
                            if h*power < LENGTH)
            power *= p
    winning_gap, shared = max(overlaps, key=lambda pair: pair[1])
    weight = sum(w for d, w in blocks)
    total = sum(d*w for d, w in blocks)
    code = Code(LENGTH, tuple(sorted(blocks, reverse=True)), weight-shared)
    assert code.distance(code.word(0), code.word(winning_gap)) == 2*code.radius
    print("Cutoff, divisors, gap, shared, weight, total, radius",
          limit, len(overlaps), winning_gap, shared, weight, total, code.radius)
    return code, winning_gap


def controls(code, gap):
    """Exercise the full index range using fixed artificial answer errors."""
    rng = Random(2310)
    left, right = code.word(0), code.word(gap)
    middle = tuple(a & b for a, b in zip(left, right))
    assert code.distance(middle, left) == code.distance(middle, right) == code.radius
    assert code.decode(middle) == (None, 0)
    assert code.decode(tuple(a ^ b for a, b in zip(left, right))) == (None, 0)
    indices = [0, 1, gap, code.length-1] + [rng.randrange(code.length) for _ in range(256)]
    for i in indices:
        original = code.word(i)
        corrupted = list(original)
        cost = 0
        for j in rng.sample(range(len(code.blocks)), len(code.blocks)):
            d, w = code.blocks[j]
            if cost+w < code.radius:
                corrupted[j] ^= 1 << rng.randrange(d)
                cost += w
        assert code.decode(corrupted) == (i, code.radius-cost)
    print("Synthetic recoveries, minimum distance", len(indices), 2*code.radius)


def campaign(code, rates, plans):
    low, high, second, false, loss = rates
    assert loss < arb(2)**-52
    size = code.length
    moment = size**2*second
    bad_mark = size*false
    single = size*low-moment-bad_mark
    other = moment/6+bad_mark
    weight = sum(w for d, w in code.blocks)
    total = sum(d*w for d, w in code.blocks)
    calls = 2*sum(d for d, w in code.blocks)
    drift = arb(2)**-18
    print("Always-even class accuracy lower", (1-weight*size*(high+false)/total).str(12))
    for permille, trials, threshold in plans:
        error = 2*total*(arb(permille)/1000+drift)/code.radius
        advantage = single-bad_mark-error
        miss = (1-advantage)**trials
        assert 0 < advantage < 1 and miss < arb(1)/2
        chance = arb(1)/2 + advantage*(1-2*miss)/(2*(1-miss))-loss
        assert chance > arb(threshold)
        print("Per mille, lines, calls, advantage, success lower", permille, trials,
              calls*trials, advantage.str(12), chance.str(12))
    if calls == 562:
        mean_error = 2*total*(arb("0.001")+drift)/code.radius
        average = (single-mean_error)*(1-(1-single-other)**6)/(single+other)-loss
        assert average > arb("0.509")
        rounded = (2**15-1)*(high+false) + 2**15*32*drift/size
        assert rounded < arb("0.000841")
        print("Six-line mean-error lower, rank-rounding error upper",
              average.str(13), rounded.str(13))
        missing_bits(single, calls, total, code.radius)


def missing_bits(single, calls, total, radius):
    """Bound prime proposals when each endpoint omits a common address block."""
    scale = 1 << 64
    retained, bits = scale, 0
    for p in small_primes(1 << 24):
        if p > 19:
            retained -= (retained+p-1)//p
            bits += p.bit_length()
    assert bits == 24_678_239
    base = prod(arb(p)/(p-1) for p in FACTORS)*(1+arb(2)**-492)
    for hidden, residue_bits, long_bits, ratio, minimum in (
        (128, 0, 108, base, "0.00111"),
        (256, 0, 224, base, "0.00223"),
        (bits+1024, bits, 992, base*scale/retained, "0.00208"),
    ):
        assert hidden < K_BITS
        short = 3*(calls+1)*arb(2)**(residue_bits+long_bits-hidden)
        ceiling = short + 2*ratio/(long_bits*arb(2).log())
        error = (single-ceiling)*radius/(2*total)-arb(2)**-18
        assert error > arb(minimum)
        print("Hidden bits, ratio, prime ceiling, minimum prefix error",
              hidden, ratio.str(11), ceiling.str(11), error.str(11))


def exhaustive(code):
    """All three-way labels (blank, prime, false mark) and all received words."""
    words = [code.word(i) for i in range(code.length)]
    outcomes = {}
    for received in product(*(range(1 << d) for d, _ in code.blocks)):
        nearest = [(i, code.radius-code.distance(received, word))
                   for i, word in enumerate(words) if code.distance(received, word) < code.radius]
        assert len(nearest) <= 1
        outcomes[received] = code.decode(received)
        assert outcomes[received] == (nearest[0] if nearest else (None, 0))
    checked = 0
    for labels in product(range(3), repeat=code.length):
        truth = [0]*len(code.blocks)
        for kind, word in zip(labels, words):
            if kind:
                for j, block in enumerate(word):
                    truth[j] ^= block
        count = labels.count(1)
        floor = code.radius*(count-count*(count-1)-2*labels.count(2))
        for received, (index, mass) in outcomes.items():
            payoff = mass if index is not None and labels[index] == 1 else -mass
            assert payoff >= floor-code.distance(truth, received)
            checked += 1
    print("Exhaustive label and corrupted answer combinations", checked)


def reduced(code):
    """Compare true prefix coefficients with direct enumeration before corruption."""
    q, size, x = 127, 1 << 15, 1 << 18
    k = (x+24*q-1)//(24*q)
    binary, marked = coefficients(size)
    rng = Random(719)
    counts = Counter()
    for b in range(1, k//code.length+1):
        prefixes = {}
        for d, _ in code.blocks:
            step = q*b*d
            denominator = nmod_poly([1]+[0]*(step-1)+[1], 2)
            prefixes[d] = binary.mul_low(denominator.inverse_series_trunc(size), size)
        for a in range(k, 2*k):
            counts["lines"] += 1
            start, step = (q-1)//2 + q*a, q*b
            labels = [24*(start+step*i)+13 for i in range(code.length)]
            assert x < labels[0] < labels[-1] < 3*x < q**3
            received = []
            for d, _ in code.blocks:
                block = 0
                for r in range(d):
                    last = r + (code.length-1-r)//d*d
                    parity = 0
                    flips = 0
                    for i in (r-d, last):
                        assert 0 <= start+step*i < size
                        parity ^= int(prefixes[d][start+step*i])
                        wrong = (a+i*b+3*d+5*b) % 53 == 0
                        flips ^= wrong
                        counts["wrong endpoints"] += wrong
                        counts["endpoints"] += 1
                    direct = sum(marked[start+step*i] for i in range(r, code.length, d))
                    assert parity == direct % 2
                    block |= (parity ^ flips) << r
                received.append(block)
            index, mass = code.decode(received)
            if rng.randrange(code.radius) < mass:
                n = labels[index]
                proof = verify(n, (q,), 2)
                prime = bool(fmpz(n).is_prime())
                assert not proof or prime
                counts["proposals"] += 1
                counts["prime proposals"] += prime
                counts["proofs"] += proof
    assert counts["proofs"] > 0 and counts["proposals"] > counts["prime proposals"]
    print("Reduced deterministic errors and certificates", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    rates = raw_rates()
    for limit, plans in ((23, [(1, 5, "0.5029")]),
                         (32, [(1, 4, "0.502"), (2, 8, "0.5033"), (3, 51, "0.50008")])):
        code, gap = make_code(limit)
        controls(code, gap)
        campaign(code, rates, plans)
    toy = Code(6, ((2, 100), (3, 158), (5, 232)), 258)
    exhaustive(toy)
    reduced(toy)
