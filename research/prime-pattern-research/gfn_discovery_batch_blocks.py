"""Bound within-residency GFN repeats from real 25-bit exponent words."""

from argparse import ArgumentParser
from decimal import Decimal
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product

import gmpy2 as mp
import numpy as np
from flint import arb, ctx

from gfn_discovery_batch_frontier import L, QUOTAS, SUPPLY, candidates, panel
from gfn_discovery_batch_pairs import PACKED, PRICE, YEAR


WIDTH = 131_072
BLOCKS = 1_855
SAMPLE_SIZE = 14
TARGET = 90_000
MAX_SLOTS = 199
CUT = 24
RAW = (
    5591130523, 6958676968, 7278818364, 6312782336, 7440593051,
    9141873062, 8273842667, 9843115844, 7583930220, 5680490411,
    5546040094, 7280824665, 9054391342, 8485867224, 5387091772,
    2708438967, 6844761854, 2400808222, 7603469732, 6437910372,
    6878718267, 10110990119, 9770157866, 7061035213, 7078866307,
    4059717555, 3281042321, 1043446924, 3217926462, 10031648812,
    8326604883, 601510745, 2494261695, 6389803306, 4323646292,
    8754268874, 3635518039, 905598587, 3085357312, 7882712278,
    6991686145, 2139899585, 2855317747, 534713628, 561616979,
    1101479184, 1725376384, 5854091689, 7766894789, 2781153448,
    162560775, 7100866322, 555531380, 6061569861, 3417927035,
    9664564644, 8792414002, 6629297151, 4743504920, 1279332677,
    9511261457, 8290657587, 10445029266, 6200891800,
)
GATES = (TARGET, 85_000, 74_000)
HISTORY = (2, 3, 5)
MASK = (1 << (CUT+1))-1
# Draw, product, block, length of H, marks, three collision counts, block digest.
RECEIPTS = (
    (1, 55203979687, 993, 299339373, 98378, 332, 871, 1892,
     '5c4e61db762a9ce7a96d5fa96304154291c6c08fbea3bcf35b280200d81d6957'),
    (2, 53626385338, 628, 290599888, 98269, 246, 686, 1643,
     '2b95243819b3ad125c5fe6ab5c2fba0b35473becce4701eec3f650a90b424701'),
    (3, 55744584740, 559, 282680057, 98615, 290, 809, 1774,
     'e95a4b1043fd136ac17b893958d36debbf0de93d09ba435934864370bd50d149'),
    (7, 54821559856, 1007, 265700813, 98167, 233, 736, 1775,
     'a736d00b295b45178a3d0ef818e3409fcc57e8ce1144a53987b6b78c80faf390'),
    (9, 54758690308, 160, 282464143, 98466, 260, 775, 1818,
     'da02c62ed0620403aa86da6c7b3509e05372798b1579c5e813e9deb61b018cf2'),
    (10, 55379887480, 1821, 274212017, 98211, 281, 817, 1906,
     '80563742c1ad88f7e7ad59d8fd0490a3d33068185802e68ffe973143777added'),
    (11, 54902242325, 49, 299273041, 98479, 226, 734, 1794,
     '360b12f02c921d45378fd0dc0ed10a0bb98834b688643ef85b40530deaf548ee'),
    (12, 54504310640, 1605, 265630537, 98385, 243, 744, 1795,
     'a3b63f622ea08434a38e663cfc48f741a7421b83342acae404e93b93c1025e9a'),
    (13, 55738674740, 927, 282678777, 98244, 260, 748, 1713,
     '1851c8b97792880440f4df92647dea16dc1a0645eca9aa40f3edcea0c229eeef'),
    (15, 53294925710, 1112, 290524807, 98520, 258, 799, 1858,
     '483251f53029f082a82368405d8bb2b76f52b95a157c5081f8ae32b1b00d2f4c'),
    (20, 53575760236, 1167, 282199831, 98596, 252, 762, 1758,
     'd65977130fea681e825d172ae774e5be6c07a3794839e2430225807429e35d36'),
    (21, 53698397506, 1702, 290616113, 98284, 210, 682, 1623,
     '300b9674d59a3c4862d55d146cc06d9f1f0f2522b3312aa5bacd45e605efce80'),
    (23, 55375227712, 861, 249045204, 98548, 261, 742, 1726,
     'ba2596d5741ab4c7466d27b95ab46242e112ddd565f3c9c43f03e45846c7f898'),
    (24, 53628973307, 1828, 298989066, 98247, 279, 797, 1786,
     '348791c3a3588d451d50273300f016fa1966c93657db53913caa331d95614b45'),
)


def accepted():
    assert len(RAW) == 64 and all(0 <= x < 2400**2 * BLOCKS for x in RAW)
    raw_rows = [value//BLOCKS for value in RAW]
    return candidates(*panel(), draws=raw_rows, sample=SAMPLE_SIZE)


def near_repeats(words):
    """Count exact repeats or earlier cyclic neighbors at distance 1 or 3."""
    seen = set()
    duplicates = one = three = 0
    for word in words:
        if word in seen:
            duplicates += 1
        elif ((word-1) & MASK) in seen or ((word+1) & MASK) in seen:
            one += 1
        elif any(((word+t) & MASK) in seen for t in (-3, -2, 2, 3)):
            three += 1
        seen.add(word)
    return duplicates, duplicates+one, duplicates+one+three


def sorted_repeats(keys):
    """Each distinct word loses its first use if a previous neighbor exists."""
    words, indices = np.unique(keys, return_index=True)
    exact = len(keys)-len(words)
    first = np.zeros(len(words), dtype=bool)
    wide = first.copy()
    for offset in (-3, -2, -1, 1, 2, 3):
        earlier = np.roll(indices, offset) < indices
        delta = np.abs(words-np.roll(words, offset))
        distance = np.minimum(delta, MASK+1-delta)
        first |= earlier & (distance <= 1)
        wide |= earlier & (distance <= 3)
    return exact, exact+int(first.sum()), exact+int(wide.sum())


def block_counts(block):
    data = block.to_bytes((WIDTH+CUT)//8, "big")
    # Every four consecutive bytes supply eight consecutive 25-bit words.
    groups = np.ndarray(shape=(WIDTH//8,), dtype=">u4", buffer=data, strides=(1,))
    keys = (groups[:, None] >> np.arange(7, -1, -1)) & MASK
    collisions = sorted_repeats(keys.ravel())
    transitions = block & ((1 << WIDTH)-1)
    changes = transitions ^ (transitions >> 1)
    marked = (((changes | (changes >> 1)) >> 5) & ((1 << (WIDTH-7))-1)).bit_count()
    bits = f"{block:0{WIDTH+CUT}b}"
    direct = sum(bits[j:j+3] not in ("000", "111") for j in range(CUT, len(bits)-7))
    assert direct == marked
    assert near_repeats(int(bits[i:i+25], 2) for i in range(WIDTH)) == collisions
    return marked, *collisions, sha256(data).hexdigest()


def extraction(core, divisor, offset):
    value, remainder = divmod(mp.mpz(core)**L, divisor)
    assert not remainder and value % 2
    assert value.bit_length() >= 29*L-369 > BLOCKS*WIDTH+CUT
    for p in (1_000_000_007, 1_000_000_009):
        assert value % p == pow(core, L, p)*pow(divisor, -1, p) % p
    low = offset*WIDTH
    return int(value[low:low+WIDTH+CUT]), value.bit_length()


def read_blocks(physical, receipts):
    floors = [WIDTH]*3
    for row, (i, x, y, core, divisor) in enumerate(accepted()):
        offset = RAW[i-1] % BLOCKS
        if physical:
            block, length = extraction(core, divisor, offset)
            record = (i, x*y, offset, length, *block_counts(block))
            print("Block", record)
            assert record == receipts[row]
        else:
            record = receipts[row]
        assert record[:3] == (i, x*y, offset)
        assert record[3] > BLOCKS*WIDTH+CUT
        marked, repeats = record[4], record[5:8]
        assert 0 <= repeats[0] <= repeats[1] <= repeats[2] <= WIDTH
        retained = [marked-8*(loss+history*MAX_SLOTS)
                    for loss, history in zip(repeats, HISTORY)]
        floors = [min(a, b) for a, b in zip(floors, retained)]
        print("Retained", i, retained)
        assert retained[0] >= GATES[0], "first miss on binary gate"
    assert row+1 == SAMPLE_SIZE
    print("Worst guaranteed sample counts", floors)
    assert all(v >= threshold for v, threshold in zip(floors, GATES))


def neighbor_controls():
    checked = 0
    for keys in product((0, 1, 3, 4, MASK-2, MASK), repeat=4):
        errors = [min((min(abs(x-y), MASK+1-abs(x-y)) for y in keys[:j]),
                      default=100) for j, x in enumerate(keys)]
        truth = tuple(sum(z <= bound for z in errors) for bound in (0, 1, 3))
        assert near_repeats(keys) == sorted_repeats(np.asarray(keys)) == truth
        checked += 1
    print("Ordered wrap controls", checked)


def signed_controls():
    # The prefix discrepancy for a formal signed expansion follows by
    # integer division of its omitted suffix. Also check negative words.
    cases = forced = 0
    for k in (1, 2):
        digits = range(-k, k+1)
        for word in product(digits, repeat=6):
            prefixes = [0]
            for d in word:
                prefixes.append(2*prefixes[-1]+d)
            for j, e in enumerate(prefixes):
                ordinary = prefixes[-1] >> (6-j)
                assert 1-k <= e-ordinary <= k
            assert pow(3, prefixes[-1], 257) == pow(3, prefixes[-1] % 256, 257)
            cases += 1
        for start, end, w in product(range(1-k, k+1), range(1-k, k+1), range(32, 224)):
            signed = w+end-256*start
            assert 25 < signed % 256 < 256-25
            forced += 1
        # A shared value at the start of a seven-step exact suffix has
        # a fixed valuation v. An eight-mark defect must have parity v+1.
        for b, d, u, v, delta, final in product(
                range(2), digits, range(128), range(-3, 4), range(1-k, k+1), range(1-k, k+1)):
            if (b << 7 | u) >> 5 in (0, 7):
                continue
            target = 2*delta+d-b
            if not 1-k <= target <= k:
                continue
            if abs(128*(v-target)+u+final) <= 25:
                assert d == v+1-2*delta
    print("Signed expansions and forced windows", cases, forced)


@cache
def record_prices(k):
    """Return the potential certificate for arbitrary in-place batch sizes."""
    if k == 0:
        return Q(16), Q(14), 2  # the established binary coefficient
    loss = Q(1, 2)+k*Q("1.585")
    heights = [loss+(52-loss)/2**r for r in range(8)]
    digits = range(-k, k+1)
    alpha = Q(49 if k == 1 else 81, 2)
    span = alpha-len(digits)
    potentials = (span, len(digits), len(digits), 0, 0, 0, 0, 0)
    for r, s in product(range(8), repeat=2):
        caps = [(2*heights[r]+abs(d)*Q("1.585")+heights[s])//Q("39.59") for d in digits]
        if s < 7:
            weight = (1+s)*sum(caps)
        else:
            # Only one parity can have eight marks on this target.
            weight = 7*sum(caps)+max(sum(caps[::2]), sum(caps[1::2]))
        assert weight <= alpha+potentials[r]-potentials[s], (k, r, s, weight)
    assert heights[1]+4 < Q("39.59") and 52+4 < 2*Q("39.59")
    return alpha, span, len(digits)


def good_lower(n):
    """Smallest population not rejected by a one-sided all-successes test."""
    population = SUPPLY*BLOCKS
    lo, hi = 0, population
    while hi-lo > 1:
        mid = (lo+hi)//2
        if 20*mid**n < population**n:
            lo = mid
        else:
            hi = mid
    assert 20*(hi-1)**n < population**n <= 20*hi**n
    return hi


def ceiling(ratio):
    return -(-ratio.numerator//ratio.denominator)


def cost_terms(k, slots):
    """Lower mark count per passing block and upper mark count per admission."""
    alpha, span, self_charge = record_prices(k)
    # After the close-neighbor exclusions only two separated tags can
    # cross per old source, for all three alphabets.
    per_block = GATES[k]+8*(HISTORY[k]*MAX_SLOTS-2*slots)
    capacity = (2*alpha+span/2)*(slots-1)+alpha+self_charge
    return per_block, capacity


def annual_caps():
    """Give the selector all earlier screen information and binary feedback."""
    from gfn_discovery_channels import K as wider_cut, POOL, correction, cutoff

    ctx.prec = 224
    good = good_lower(SAMPLE_SIZE)
    budget = int(Decimal(YEAR)/PRICE)
    assert budget*PRICE <= YEAR < (budget+1)*PRICE
    print("One-year admission budget", budget)
    bits = 1 << 33
    for density in ("1", ".99"):
        exposure = arb(".11846039550956")+arb(1)/(2*(2**55-1))
        upper = arb("1.781072417990198")*79*arb(density)*exposure.exp()/332_192_807
        half = cutoff(upper, bits)
        print("Density, marginal cap, first permitted half", density, upper.str(14), half)
        for k in range(3):
            per_block, capacity = cost_terms(k, MAX_SLOTS)
            rate = Q(per_block)/capacity
            count = (SUPPLY*BLOCKS-good+budget//rate)//BLOCKS
            passed = good-(SUPPLY-count)*BLOCKS
            assert 0 < count < half < POOL
            assert passed*rate <= budget < (passed+BLOCKS)*rate
            base = 1-(1-upper)**count
            premium = correction(count, upper, bits)
            overall = base+arb(256)/(wider_cut-1)+premium
            assert overall < arb(".5")
            required = ceiling((good-(SUPPLY-half)*BLOCKS)*rate)
            minimum = Decimal(required)*PRICE/YEAR
            print("K, paths, union, independent, with summaries, admission years and ms at half",
                  k, count, (count*upper).str(12), base.str(12), overall.str(12),
                  round(minimum, 9), round(Decimal(1000*YEAR)/required, 9))


def price():
    assert MAX_SLOTS == (16 << 30)//PACKED
    assert BLOCKS == (29*L-369-CUT-1)//WIDTH
    assert good_lower(SAMPLE_SIZE) == 5_391_575_620
    bandwidth = 320_000_000_000
    print("Population and pass floor", SUPPLY*BLOCKS, good_lower(SAMPLE_SIZE))
    for count in QUOTAS:
        live = good_lower(SAMPLE_SIZE)-(SUPPLY-count)*BLOCKS
        print("Jobs and guaranteed blocks", count, live)
        if count == QUOTAS[0]:
            for n in (13, 14):
                blocks = good_lower(n)-(SUPPLY-count)*BLOCKS
                admissions = ceiling(Q(blocks*TARGET, 39*32-21))
                assert (admissions*PACKED > YEAR*bandwidth) == (n == 14)
                print("Samples, C=32 primary minimum write years", n,
                      round(admissions*PACKED/(YEAR*bandwidth), 9))
        for k in range(len(GATES)):
            largest_write = largest_price = 0
            for slots in range(1, 1025):
                per_block, cost = cost_terms(k, slots)
                total = live*per_block
                admissions = ceiling(total/cost)
                if admissions*PACKED > YEAR*bandwidth:
                    largest_write = slots
                if admissions*PRICE > YEAR:
                    largest_price = slots
                if slots in (32, MAX_SLOTS):
                    print("K, slots, marks, charge, admissions, years, ms, write years",
                          k, slots, total, str(cost), admissions, round(admissions*PRICE/YEAR, 9),
                          round(Decimal(1000*YEAR)/admissions, 9),
                          round(admissions*PACKED/(YEAR*bandwidth), 9))
                    if slots == MAX_SLOTS:
                        assert admissions*PRICE > YEAR
            assert 0 < largest_write < largest_price < 1024
            print("Largest slots clearing one year by bandwidth, borrowed price",
                  largest_write, largest_price)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--physical", action="store_true")
    args = parser.parse_args()
    neighbor_controls()
    signed_controls()
    assert len(RECEIPTS) == SAMPLE_SIZE
    read_blocks(args.physical, RECEIPTS)
    price()
    annual_caps()
