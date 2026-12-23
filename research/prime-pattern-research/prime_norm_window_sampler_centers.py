"""Adaptive near-rational directions on the cubic grid after first strikes."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from math import ceil, gcd, prod

from flint import arb, ctx

from cf_sieve import prime_quotients
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MAX, V_MIN, WIDTH, interval
from prime_norm_window_sampler_prefixbank import V25_HI, V25_LO
from prime_norm_window_sampler_transcript import EXTRA_BITS, START_BITS, direct_record


EARLY = 46_925_000
EXCESS = ".043"
MEAN = 193_625_000
FOURTH = 129*10**19
PLANS = (
    # Effective information, cost margin, square margin
    (0, 5_300_000, 210_000),
    (1_000_000, 5_200_000, 210_000),
    (5_000_000, 4_800_000, 190_000),
    (10_000_000, 4_100_000, 180_000),
    (15_000_000, 3_200_000, 180_000),
    (20_000_000, 2_300_000, 160_000),
    (24_000_000, 900_000, 130_000),
    (25_000_000, 300_000, 21_000),
    (25_060_000, 245_000, 18_500),
)


def moments():
    two = arb(2)
    ln2 = two.log()
    gamma = arb.const_euler().exp()
    counts, sums = prime_quotients(25)
    cuts = [2**25//j for j in range(1, 33)]
    early = arb(0)
    for b, a in zip(cuts, cuts[1:]):
        count = counts[b]-counts[a]
        early += count*(arb(sums[b]-sums[a])/count).log()/ln2
    assert cuts[-1] == 2**20 and early < EARLY

    error = arb(EXCESS)
    eta = 1/(2*(25*ln2)**2-1)
    for endpoint in (V25_LO, V25_HI):
        discrepancy = abs((arb(endpoint)*gamma*25*ln2).log())
        assert 25*(eta+discrepancy) < error
    start = 25+2*error
    peak = start+21
    shift = 1/(50*ln2**2)
    tiny = two**-352
    lo25 = arb(V25_LO)/arb(V_MAX)-tiny
    hi25 = arb(V25_HI)/arb(V_MIN)+tiny
    lo32, hi32 = interval(32)
    plus = ((32-shift)/(25-shift)).log()
    minus = ((32+shift)/(25+shift)).log()
    integral_lo = minus/(arb(V_MAX)*gamma*ln2)-7*tiny
    integral_hi = plus/(arb(V_MIN)*gamma*ln2)+7*tiny
    lo = start*lo25+3*integral_lo-32*hi32
    hi = start*hi25+3*integral_hi-32*lo32
    integral_sq = (21+(start-75+3*shift)*plus)/(arb(V_MIN)*gamma*ln2)+7*peak*tiny
    second = start**2*hi25+6*integral_sq+((peak-32)**2-peak**2)*lo32
    assert lo > 0 and peak-lo > hi and peak+32 < 79
    var = WIDTH*(second-lo**2+(WIDTH-1)*79**2*two**-351)
    radius = WIDTH*(peak-lo)
    fourth = BLOCKS*radius**2*var+3*BLOCKS*(BLOCKS-1)*var**2
    assert EARLY+SLOTS*hi < MEAN and fourth < FOURTH
    print("early, mean interval, second moment, row variance and radius",
          *map(float, (early, lo, hi, second, var, radius)))
    print("grid mean and centered fourth upper", float(EARLY+SLOTS*hi), float(fourth))


def ceilings():
    two = arb(2)
    ln2 = two.log()
    emax = SLOTS*(7+arb(EXCESS))
    assert 2*SLOTS < 2**25
    assert 301*(2+START_BITS*ln2) < two**37
    for bits, margin, excess in PLANS:
        room = START_BITS-MEAN-margin-EXTRA_BITS-bits-512
        rank = room//2-excess-1
        assert rank > 0
        exponent = ((emax+excess)*(1+excess/emax).log()-excess)/32
        chernoff = 1-(-exponent).exp()
        cantelli = excess**2/(32*emax+excess**2)
        mass = max(chernoff, cantelli)
        density = arb(".02528726")*(1-arb(bits)/(32*(2**32-1)))
        debit = arb(FOURTH)/margin**4+arb("8.763e-10")
        rate = (1+two**-450)/(density*rank*ln2*mass)
        probability = debit+3*rate
        upper = (probability*10**12).ceil().unique_fmpz()
        print("bits, R, retention, three-choice upper in trillionths",
              bits, rank, float(mass), upper)
        assert probability < arb(".5")
    assert SLOTS*(1+2**64)+1 <= 2**88
    assert 1_300_000*SLOTS*(1+2**64)+1 <= 2**108
    budget = PLANS[-1][0]
    print("adaptive 88-bit batches, independent 64-bit denominators",
          budget//88, budget//64)


def splits(path, offsets, stats):
    """Exact progression lengths and missing-prime cancellation on two adaptive rounds."""
    primes = (7, 11)
    inputs = 67
    parity, record = path
    step = 2*5*prod(p for p in primes if p in record[1])
    forbidden = {}
    for p in primes:
        if p in record[1]:
            continue
        live = [i for i, first in enumerate(record[1]) if not first or first > p]
        forbidden[p] = {(-101*pow(6, -1, p)-offsets[i]) % p for i in live}
    root = next(a for a in range(parity, inputs, 2) if direct_record(a, offsets, primes) == record)
    recovered = []

    def visit(depth, lo, hi, base, stride, answer):
        if depth == 2:
            for a in range(lo+(base-lo) % stride, hi, stride):
                if all(a % p not in banned for p, banned in forbidden.items()):
                    assert direct_record(a, offsets, primes) == record
                    recovered.append(a)
            stats["leaves"] += 1
            return F(hi-lo, stride), F(1), 1

        modulus = 7 if depth == 0 else (11 if answer % 2 else 3)
        q = modulus//gcd(modulus, stride)
        rho = prod(F(p-len(banned), p) for p, banned in forbidden.items() if q % p == 0)
        if rho < 1:
            stats["conditioned"] += 1
        drift = F(1 if depth == 0 else -1, 2*inputs)
        shifts = (F(answer, 11), F(-answer, 13))
        width = 1+2*ceil(4*(hi-lo)*abs(drift))
        length = endpoints = F(0)
        branches = 0
        child_cost = 1

        def words(a, residue):
            center = F(residue, modulus)
            return tuple((4*(center+beta+drift*a))//1 % 4 for beta in shifts)

        for j in range(q):
            residue = base+j*stride
            if any(q % p == 0 and residue % p in banned for p, banned in forbidden.items()):
                continue
            branches += 1
            cuts = [lo]+[a for a in range(lo+1, hi)
                         if words(a, residue) != words(a-1, residue)]+[hi]
            assert len(cuts)-1 <= width
            for left, right in zip(cuts, cuts[1:]):
                pair = words(left, residue)
                for a in range(left+(residue-left) % (q*stride), right, q*stride):
                    assert words(a, a) == pair
                    stats["direct"] += 1
                mass, loss, cost = visit(depth+1, left, right, residue, stride*q, sum(pair))
                length += mass/rho
                endpoints += loss/rho
                child_cost = max(child_cost, cost)
        assert branches == q*rho and length == F(hi-lo, stride)
        assert endpoints <= q*width*child_cost
        return length, endpoints, q*width*child_cost

    visit(0, 0, inputs, root, step, sum(record[1]))
    return sorted(recovered)


def controls():
    stats = Counter()
    for offsets in ((0, 1, 3), (3, 3, 10, 14)):
        records = defaultdict(list)
        for a in range(67):
            records[a % 2, direct_record(a, offsets, (7, 11))].append(a)
        for path, expected in records.items():
            assert splits(path, offsets, stats) == expected
            stats["records"] += 1
    assert stats["conditioned"] and stats["direct"]
    print("two adaptive rounds", dict(stats))


if __name__ == "__main__":
    ctx.prec = 192
    moments()
    ceilings()
    controls()
