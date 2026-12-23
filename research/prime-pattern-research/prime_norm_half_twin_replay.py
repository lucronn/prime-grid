"""Blinded signed-norm integration check, 2026-12-19.

Protocol fixed before execution. Use n=4 and K=8. Exhaust both uniform anchors,
every common slope from 1 through 16, and all 8^4 binary affine maps from the
three bits (completion, slot) to three output bits. Retain nonzero outputs.
Coalesce identical retention sets with exact multiplicity only after checking
the one-, two- and three-point laws. Include zero and constant maps.

Additional pre-execution control: keep outputs 0 through 26 of a five-bit
affine map. Count all maps by combining the sixteen possible one-bit truth
tables, and test a concrete map at all 32 biases by direct evaluation. For
odd A require its cube checksum. Fall through to B when A has three marks.
Require recovery at B in these extra cases as well as when A is empty.

At N=127+480*(anchor+slot*slope), compare signed counts with independent
positive norms. For B reduce the normalized norm modulo 15*K/2, then admit
only the two exact lifts supplied by the low anchor. Test both lift counts
and a wrong unclipped sum. Use the 22-bit polynomial field for both 45-bit
words. Expose A completely, B only through the masked sum over both lifts.
The selector sees only those two words. Reveal each B high bit after the
single row and index have been chosen, then verify the actual label by FLINT.

Check every credited singleton or pair at A, and those at B when A is empty
and no slot is repeated. Require exact address recovery on marks, and at
least one true prime among the two B completions on the prime-only control.
Count composite marks, twin cancellations, and realized verification outcomes
separately. Test the whole decoder on every abstract pair of support masks.
Reject mismatches in the credited cases. No fitted rates or extrapolation.
"""

from collections import Counter
from functools import cache
from itertools import combinations, product
from operator import and_, or_

from flint import fmpz

from prime_norm_half_jump import first, positive, second
from prime_norm_half_mix import decode_pair
from quadratic_line_radius_code import artin_schreier_basis
from theta_decode import Field


N = 4
K = 8
SLOPES = range(1, 17)
SLOTS = (1 << N)-1
PAIRS = (1 << (2*N))-1
FIELD = Field(22)
BASIS = artin_schreier_basis(FIELD)


def affine(columns, bias, keep):
    table = 0
    for index in range(2*N):
        output = bias
        for bit, column in enumerate(columns):
            if index >> bit & 1:
                output ^= column
        table |= int(keep(output)) << index
    return table


def merge(left, right, operation):
    counts = Counter()
    for a, mult_a in left.items():
        for b, mult_b in right.items():
            counts[operation(a, b)] += mult_a*mult_b
    return counts


def masks():
    bit = Counter(affine(cols, bias, bool) for cols in product(range(2), repeat=3)
                  for bias in range(2))
    assert len(bit) == 16
    three = merge(bit, merge(bit, bit, or_), or_)
    direct = Counter(affine(cols, bias, bool) for cols in product(range(8), repeat=3)
                     for bias in range(8))
    assert three == direct
    # Values 27..31 satisfy b4 & b3 & (b2 | (b1 & b0)).
    both = merge(bit, bit, and_)
    reject = merge(both, merge(bit, both, or_), and_)
    five = Counter({PAIRS ^ mask: count for mask, count in reject.items()})
    for bias in range(32):
        columns = (1, 7, 19)
        bits = [affine(columns, bias, lambda x: x >> j & 1) for j in range(5)]
        lost = bits[4] & bits[3] & (bits[2] | (bits[1] & bits[0]))
        keep = affine(columns, bias, lambda x: x <= 26)
        assert keep == PAIRS ^ lost and keep in five
    for width, kept, table in ((3, 7, three), (5, 27, five)):
        total = 1 << (4*width)
        assert sum(table.values()) == total and table[0] and table[PAIRS]
        checks = 0
        for degree in (1, 2, 3):
            for positions in combinations(range(2*N), degree):
                required = sum(1 << i for i in positions)
                count = sum(mult for mask, mult in table.items() if mask & required == required)
                assert count == kept**degree*(total >> (width*degree))
                checks += 1
        print("mask width, maps, retention sets, marginals", width, total, len(table), checks)
        yield width, table


@cache
def word(marked):
    result = 0
    for j in range(2*N):
        if marked >> j & 1:
            slot = j % N
            result ^= 1 ^ (slot << 1) ^ (FIELD.power(slot, 3) << 23)
    assert result.bit_length() <= 45
    return result


@cache
def decode(value):
    address = (value >> 1) & ((1 << 22)-1)
    cubic = value >> 23
    if value & 1:
        if address < N and FIELD.power(address, 3) == cubic:
            return (address,)
    elif address:
        pair = decode_pair(FIELD, BASIS, address, cubic)
        if pair and pair[1] < N:
            return pair
    return ()


@cache
def select(a_word, b_word):
    """Only these two words are visible before committing to one row and slot."""
    a = decode(a_word)
    if a:
        return "A", a[0]
    if not a_word or a_word & 1:
        b = decode(b_word)
        if b:
            return "B", b[0]
    return None


def abstract():
    stats = Counter()
    for a, b in product(range(1 << N), range(1 << (2*N))):
        choice = select(word(a), word(b))
        if a.bit_count() in (1, 2):
            assert choice and choice[0] == "A" and a >> choice[1] & 1
            assert decode(word(a)) == tuple(i for i in range(N) if a >> i & 1)
            stats["A credit"] += 1
        if a.bit_count() == 3:
            assert word(a) & 1 and not decode(word(a))
            stats["three A rejected"] += 1
        low, high = b & SLOTS, b >> N
        assert word(b) == word(low) ^ word(high)
        if a.bit_count() in (0, 3) and b.bit_count() in (1, 2) and not (low & high):
            assert choice and choice[0] == "B"
            assert decode(word(b)) == tuple(i for i in range(N) if (low | high) >> i & 1)
            assert (low | high) >> choice[1] & 1
            stats["B after triple" if a else "B after empty"] += 1
        if not a and b and low == high:
            assert not word(b) and choice is None
            stats["twin cancellations"] += 1
        stats["abstract"] += 1
    print("decoder", dict(stats))


def label(anchor, slope, slot):
    return 127+480*(anchor+slot*slope)


def norm_tables():
    maximum = label(K-1, max(SLOPES), N-1)
    k = (maximum.bit_length()+1)//2
    signed = Counter(first(r)+second(s) for r in range(-2**(k-3), 2**(k-3))
                     for s in range(-2**(k-4), 2**(k-4)))
    independent = positive(maximum)
    stats = Counter()
    marks, primes, lifts = {}, {}, {}
    for slope, anchor in product(SLOPES, range(K)):
        row = oracle = 0
        for slot in range(N):
            value = label(anchor, slope, slot)
            count = signed[(value-31)//32]
            assert count == independent[value]
            prime = int(fmpz(value).is_prime())
            assert not prime or count % 2
            row |= (count % 2) << slot
            oracle |= prime << slot
            stats["signed labels"] += 1
            stats["composite marks"] += (count % 2)-prime
            stats["multiple points"] += count > 1
        marks[slope, anchor] = row
        primes[slope, anchor] = oracle
    gap = 15*K//2
    for slope, low in product(SLOPES, range(K//2)):
        row = 0
        for slot in range(N):
            base = (label(low, slope, slot)-31)//32
            aliases = Counter()
            for value, count in signed.items():
                lift, remainder = divmod(value-base, gap)
                if not remainder:
                    aliases[lift] += count
            for high in (0, 1):
                count = aliases[high]
                assert count == independent[label(low+high*(K//2), slope, slot)]
                row |= (count % 2) << (high*N+slot)
                stats["lifts"] += 1
            stats["unclipped errors"] += (sum(aliases.values())-aliases[0]-aliases[1]) % 2
        assert row == marks[slope, low] | (marks[slope, low+K//2] << N)
        lifts[slope, low] = row
    assert stats["composite marks"] and stats["multiple points"] and stats["unclipped errors"]
    print("norms", dict(stats))
    return marks, primes, lifts


@cache
def reveal(slope, anchor_a, low_b, choice):
    """Verify the proposed integer under each high completion after selection."""
    row, slot = choice
    result = []
    for high in (0, 1):
        anchor = anchor_a if row == "A" else low_b+high*(K//2)
        result.append(int(fmpz(label(anchor, slope, slot)).is_prime()))
    return sum(result)


def replay(width, table, marks, primes, lifts):
    stats = Counter()
    for slope, anchor, low in product(SLOPES, range(K), range(K//2)):
        a = marks[slope, anchor]
        b = lifts[slope, low]
        prime_a = primes[slope, anchor]
        prime_b = primes[slope, low] | (primes[slope, low+K//2] << N)
        for mask, multiplicity in table.items():
            retained = b & mask
            chosen = select(word(a), word(retained))
            stats["blind draws"] += multiplicity
            if chosen:
                row, slot = chosen
                successes = reveal(slope, anchor, low, chosen)
                stats[row+" proposals"] += multiplicity
                stats[row+" verified worlds"] += successes*multiplicity
                if row == "A":
                    assert a >> slot & 1
                    assert successes == 2*((prime_a >> slot) & 1)
                else:
                    assert ((retained & SLOTS) ^ (retained >> N)) >> slot & 1
                    assert successes == ((prime_b >> slot) & 1)+((prime_b >> (slot+N)) & 1)
                    if a == prime_a and retained == prime_b & mask:
                        assert successes >= 1
                        stats["clean B proposals"] += multiplicity
                        stats["clean B verified worlds"] += successes*multiplicity
                    stats["B two primes"] += (successes == 2)*multiplicity
                    stats["B no prime"] += (successes == 0)*multiplicity
                stats["composite proposal"] += (successes == 0)*multiplicity
            if a.bit_count() in (1, 2):
                assert chosen and chosen[0] == "A"
                stats["A credit"] += multiplicity
            twins = (retained & SLOTS) & (retained >> N)
            if a.bit_count() in (0, 3):
                if retained.bit_count() in (1, 2) and not twins:
                    assert chosen and chosen[0] == "B"
                    stats["B after triple" if a else "B after empty"] += multiplicity
                if twins and retained.bit_count() == 2:
                    assert chosen is None
                    stats["sole twin lost"] += multiplicity
            # Matched control using true prime flags instead of ordinary norm marks.
            filtered = prime_b & mask
            oracle = select(word(prime_a), word(filtered))
            if oracle:
                verified = reveal(slope, anchor, low, oracle)
                assert verified >= (2 if oracle[0] == "A" else 1)
                stats["prime control B"] += (oracle[0] == "B")*multiplicity
            stats["changed by composite"] += (oracle != chosen)*multiplicity
    assert stats["blind draws"] == len(SLOPES)*K*(K//2)*(1 << (4*width))
    assert stats["B after empty"] and stats["B after triple"] and stats["sole twin lost"]
    assert stats["changed by composite"] and stats["B two primes"] and stats["prime control B"]
    assert stats["clean B verified worlds"] >= stats["clean B proposals"] > 0
    assert stats["B verified worlds"] == stats["B proposals"]+stats["B two primes"]-stats["B no prime"]
    print("end to end", width, dict(stats))


if __name__ == "__main__":
    abstract()
    tables = norm_tables()
    for width, masks_by_count in masks():
        replay(width, masks_by_count, *tables)
