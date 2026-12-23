"""Adaptive shared linear phases after first strikes on the complete cubic grid."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, e, log2, prod

from flint import arb, ctx

from cf_sieve import prime_quotients
from prime_norm_window_sampler_cubic import START_BITS
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MIN, WIDTH
from prime_norm_window_sampler_transcript import EXTRA_BITS, TAIL, direct_record


BANK = 1_300_000
PHASE_BITS = 64*5_190_514
BASE = 89
EXTRA = 793_000
EARLY = 47_000_000
LIVE = 8_100_000
LATE = 6_523*LIVE//1000+540_000
V25_LO = ".03239948080246"
V25_HI = ".03240054817058"


def side_alphabet():
    """Certify the early alphabet and bound the information in the later strikes."""
    counts, sums = prime_quotients(25)
    total = weighted = scaled = 0
    for h in range(21, 26):
        a, b = 2**(h-1), 2**h
        total += counts[b]-counts[a]
        weighted += h*(counts[b]-counts[a])
        scaled += (sums[b]-sums[a]) << (25-h)
    assert 4*scaled < 3*total*2**25 and 4*3**5 < 4**5
    assert 5*weighted-2*total < 5*EARLY
    print("early primes, dyadic bits, improved cap", total, weighted, weighted-.4*total)

    two = arb(2)
    ln2 = two.log()
    upper = arb(V25_HI)/arb(V_MIN)+two**-352
    order = 3900
    assert BLOCKS*27000 == LIVE and order <= 4096
    tail = comb(WIDTH, order)*(upper**order+two**-65536)/comb(27000, order)
    assert BLOCKS*tail < two**-78
    gamma = arb.const_euler().exp()
    sigma = 1/(50*ln2**2)
    q32 = 1/(arb(V25_HI)*gamma*ln2*(32+1/(64*ln2**2)))
    integral = ((32-sigma)/(25-sigma)).log()/(arb(V25_LO)*gamma*ln2)
    future = 25+1/ln2+integral-(32+1/ln2)*q32
    mean = -LIVE*q32.log()
    assert future < arb("6.523") and (32+1/ln2)*(1-q32) < 8
    assert LATE > LIVE*future+540_000
    t = arb(".00027")
    log_drop = (mean*((32*t).exp()-1-32*t)-t*540_000)/ln2
    assert log_drop < -100
    print("occupancy log2 risk, future bits, intensity, log2 late risk",
          *map(float, ((BLOCKS*tail).log()/ln2, future, mean, log_drop)))
    # Every admitted record has mass >= 2^(-EARLY-LATE) in its auxiliary tree.
    return EARLY+LATE+EXTRA_BITS+9+2  # wrap cuts, one target bit and a dummy


def information():
    side = side_alphabet()
    two = arb(2)
    ln2 = two.log()
    assert 301 < 2**9 and BASE+EXTRA+START_BITS+2 <= PHASE_BITS
    # In the ideal experiment the slot boundaries are arbitrary translations.
    p = SLOTS*two**(64-BASE)
    v = arb("1.015")
    tail = (BANK*(1+2*p*(v-1)/(2-v)).log()-EXTRA*v.log())/ln2
    assert tail < -370
    delta = arb(EXTRA)/BANK
    profiles = BANK*((1+delta)*(1+delta).log()-delta*delta.log())/ln2
    slack = START_BITS-1-side-BASE*BANK-EXTRA-profiles
    assert slack > 100_000
    # The retained-path estimate is an expected number of selected prime slots.
    debit = arb("2.242e-6")+arb("8.763e-10")+two**-78+two**-99
    per = (1+two**-450)/((1-arb(".000021"))*arb(".02528726")*TAIL*ln2)
    ceiling = debit+3*per+SLOTS*two**-369
    assert ceiling < arb(".00002486")
    print("side, charged prefixes, log2 profiles, slack, log2 overflow, three guesses",
          side, BASE*BANK+EXTRA, *map(float, (profiles, slack, tail, ceiling)))


def late_paths():
    """Rebuild a first-strike tree from exact small residue counts and compare."""
    primes = (11, 13, 17)
    period = prod(primes)
    costs = [0.]*(len(primes)+1)
    for j in reversed(range(len(primes))):
        p = primes[j]
        costs[j] = (1-1/p)*costs[j+1]+(log2(p)+log2(e))/p
    leaves = simultaneous = 0
    for offsets in ((0, 1, 2, 3), (0, 0, 11, 13), (2, 19, 15, 24, 3)):
        direct = Counter(direct_record(a, offsets, primes)[1] for a in range(period))
        mass = F(0)
        mean = 0.
        for path, count in direct.items():
            weight = F(1)
            for j, p in enumerate(primes):
                live = [k for k, first in enumerate(path) if not first or first >= p]
                residues = {offsets[k] % p for k in live}
                hit = path.count(p)
                weight *= F(1 if hit else p-len(residues), p)
                simultaneous += hit > 1
                lam = len(residues)/p
                expected = lam*(log2(p)-costs[j+1])-(1-lam)*log2(1-lam)
                assert expected <= len(live)*(costs[j]-costs[j+1])+1e-13
            assert weight == F(count, period)
            mass += weight
            mean -= float(weight)*log2(weight)
            leaves += 1
        assert mass == 1 and mean < costs[0]*len(offsets)
    assert simultaneous > 0
    print("direct input cases, strike paths, simultaneous groups", 3*period, leaves, simultaneous)


def pair_control():
    checks = unsafe = 0
    for step, x, y in product((1, 2), range(4), range(4)):
        if x >= y:
            continue
        difference = step*(y-x)
        valuation = (difference & -difference).bit_length()-1
        limit = 5-valuation
        for length in range(1, limit+1):
            frequencies = Counter()
            for c, b in product(range(32), repeat=2):
                key = tuple((step*c*a+b) % 32 >> (5-length) for a in (x, y))
                frequencies[key] += 1
            assert len(frequencies) == 2**(2*length) and len(set(frequencies.values())) == 1
            checks += 1
        # One extra high bit beyond the safe range exposes a shared bit.
        if limit < 5:
            length = limit+1
            pairs = {tuple((step*c*a+b) % 32 >> (5-length) for a in (x, y))
                     for c, b in product(range(32), repeat=2)}
            assert len(pairs) < 2**(2*length)
            unsafe += 1
    print("uniform pair checks, deliberately overlong controls", checks, unsafe)


def prefix_table():
    """Eight phase residues, two top-bit words, translations known to the reader."""
    table = {}
    for u, offset, spacing in product(range(8), repeat=3):
        shifts = offset, offset+spacing
        answer = tuple((u+d) % 8 >> 2 for d in shifts)
        for length in (1, 2, 3):
            low = (u >> (3-length)) << (3-length)
            high = low+(1 << (3-length))-1
            if all((low+d)//4 == (high+d)//4 for d in shifts):
                assert answer == tuple((low+d) % 8 >> 2 for d in shifts)
                table[u, offset, spacing] = (answer[0]+2*answer[1], length)
                break
    return table


def stopped_control():
    """Exhaust two public seeds, adaptive order, and a reply-dependent offset."""
    lookup = prefix_table()
    profiles = ((1, 1), (1, 2), (2, 1))
    squares = Counter()
    paths = Counter()
    actual = ideal = 0
    for c0, b0, c1, b1 in product(range(8), repeat=4):
        c, b = (c0, c1), (b0, b1)
        phases = [((c0*x+b0) % 8, (c1*x+b1) % 8) for x in range(4)]
        for k, l in profiles:
            frequencies = Counter((x % 2, u >> (3-k), v >> (3-l))
                                  for x, (u, v) in enumerate(phases))
            # First term of the squared discrepancy, multiplied by 4**2.
            squares[k, l] += sum(n*n for n in frequencies.values())
        for side in (0, 1):
            i = (c0+b1+side) % 2
            j = 1-i
            records = {}
            volumes = Counter()
            for u in product(range(8), repeat=2):
                first, h = lookup[u[i], (side-b[i]) % 8, c[i]]
                second, k = lookup[u[j], (first-b[j]) % 8, c[j]]
                if h+k > 3:
                    paths["overflow"] += 1
                    continue
                lengths = (h, k) if i == 0 else (k, h)
                key = lengths, u[0] >> (3-lengths[0]), u[1] >> (3-lengths[1])
                answer = first, second
                assert records.setdefault(key, answer) == answer
                volumes[key] += 1
                ideal += 1
                paths[lengths] += 1
            for (lengths, _, _), size in volumes.items():
                assert size == 2**(6-sum(lengths))
            for x in (side, side+2):
                u = phases[x]
                first, h = lookup[u[i], (side-b[i]) % 8, c[i]]
                second, k = lookup[u[j], (first-b[j]) % 8, c[j]]
                for idx, offset, reply in ((i, side, first), (j, first, second)):
                    exact = sum(((c[idx]*(x+slot)+offset) % 8 >> 2) << slot for slot in (0, 1))
                    assert exact == reply
                actual += 1
    for profile, square in squares.items():
        cells = 2**sum(profile)
        error = F(square, 8**4*4**2)-F(1, 2*cells)
        assert error == F(cells-1, 4*cells)
    assert set(paths) == {*profiles, "overflow"}
    print("true words, ideal stopped, overflow, squared discrepancies",
          actual, ideal, paths["overflow"], len(squares))


if __name__ == "__main__":
    ctx.prec = 192
    information()
    late_paths()
    pair_control()
    stopped_control()
