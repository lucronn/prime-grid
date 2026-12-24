"""Test a joint parity summary and bound its inventory, signal and verification cost."""

from collections import Counter
from itertools import product
from math import comb

from flint import arb, ctx


T = 405_946_879_917 << 22
BLOCKS = (1 << 20, 1 << 19, 1 << 17, 1 << 16)
SIZE = sum(BLOCKS)
CHUNKS = 256
SLOTS = 8


def correct(parity):
    """Add one extra parity toggle at the XOR of the odd-count labels."""
    remaining = parity
    label = 0
    while remaining:
        bit = remaining & -remaining
        label ^= bit.bit_length()-1
        remaining ^= bit
    return parity ^ (1 << label)


def checks():
    lines = words = 0
    for m in (2, 4, 8):
        for other in range(1 << m):
            h = 0
            for i in range(m):
                if other >> i & 1:
                    h ^= i
            responses = [correct(other ^ (1 << i)) for i in range(m)]
            counts = Counter(responses)
            assert set(counts.values()) == ({2} if h else {m})
            assert all(responses[i] == responses[i ^ h] for i in range(m))
            lines += 1
        # Explicit sequences include empty gates, repeat hits and multiple hits.
        for seq in product(range(1 << m), repeat=2):
            data = [j for event in seq for j in range(m) if event >> j & 1]
            toggle = 0
            for j in data:
                toggle ^= j
            data.append(toggle)
            literal = sum(1 << i for i in range(m) if data.count(i) % 2)
            assert correct(seq[0] ^ seq[1]) == literal
            words += 1
    assert correct(0) == 1 and correct(1) == 0
    # If one sign mask forbids label 1, label 0 loses its unique partner for h=1.
    active = (0, 2, 3)
    records = [correct(2 ^ (1 << i)) for i in active]
    assert records.count(records[0]) == 1 and records[1] == records[2]
    print("All-output slices, explicit sequences, varying alphabet records", lines, words, records)


def overflow(probability):
    """Binomial tail above the reserved list length."""
    remaining = 1-probability
    return 1-sum(comb(SIZE, j)*probability**j*remaining**(SIZE-j) for j in range(SLOTS+1))


def signals():
    assert SIZE == 1_769_472 and T > 10**18
    prior = arb(445)/10**9
    total = -(2*prior).log()
    h = total/CHUNKS
    even = (1+(-2*h).exp())/2
    raw_rate = even**CHUNKS
    success = 1-(1-prior)**SIZE
    print("Mean per chunk, chance of any winner", h.str(16), success.str(16))
    print("Uncorrected mean survivors (parity, true), overflow (parity, true)",
          (SIZE*raw_rate).str(16), (2*SIZE*prior).str(16),
          overflow(raw_rate).str(16), overflow(2*prior).str(16))
    lost = extra = arb(0)
    for m in BLOCKS:
        # Sum of hit counts of other labels on a nontrivial character
        # is Poisson with mean at least h*(m/2-1).
        atom = arb(1)/m+(-(m-2)*h).exp()
        lost += m*prior*CHUNKS*atom
        # Union over the first raw odd chunk that might be corrected, allowing
        # every other chunk any way of passing its corrected check.
        extra += m*CHUNKS*(1-even)*atom*(even+(1-even)*atom)**(CHUNKS-1)
    print("Expected hidden winners and extra rows at most", lost.str(16), extra.str(16))

    # Couple each local vector with an at-most-one-hit categorical variable,
    # then with independent Poisson counts. Sum TV over independent positions.
    variation = arb(256*SIZE*(SIZE-1)+SIZE**2)/(4*(T-1))
    overshoot = arb(SIZE*CHUNKS)/(2*T)
    variance = arb("0.874093")*4_093_353
    shortage = variance/(variance+(1_844_326-SIZE)**2)+arb("1e-10")
    error = variation+overshoot+shortage
    print("TV, overshoot, stock depletion", variation.str(16), overshoot.str(16), shortage.str(16))
    true_lower = success-overflow(2*prior)-error
    raw_lower = success-overflow(raw_rate)-error
    corrected_lower = raw_lower-lost-extra
    print("Exact, raw and corrected lower bounds",
          true_lower.str(16), raw_lower.str(16), corrected_lower.str(16))
    assert corrected_lower > arb(".50")
    print("Random eight upper bound", (SLOTS*prior).str(16),
          "selector improvement at least", (corrected_lower/(SLOTS*prior)).str(14))
    return total


def pricing(total):
    # A harmonic sum is maximized by packing the positions as early as possible.
    naive = (T-1)*((2*total).exp()-1)
    assert naive > arb("2.149e30")
    # Partial summation up to Y. Each of at most R positions above Y
    # contributes at most 1/(2Y). Use the progression prime count bound.
    log_y = 19_004*arb(10).log()
    scale = 2*(1+arb(1)/(T << 24))
    mass = scale*(1/log_y+(log_y/arb(T).log()).log())+arb(1)/20_000
    print("Contiguous minimum count, mass cap at 10^19000 prime positions, required",
          naive.str(14), mass.str(16), total.str(16))
    assert mass < total
    proof = arb(332_192_639)/200+3*arb("32.214769")
    replay = arb("2916162.38575408310")
    available = 31_557_600-SLOTS*proof-replay
    print("Eight proofs and one replay days, remaining seconds, minimum visits/s even on integers",
          ((31_557_600-available)/86_400).str(16), available.str(16), (naive/available).str(14))
    assert 0 < available < 15_353_000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    checks()
    with ctx.workprec(256):
        pricing(signals())
