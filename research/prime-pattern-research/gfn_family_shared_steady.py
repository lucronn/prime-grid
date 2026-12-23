"""Independent controls for the fixed point and terminal change of a shared scan."""

from dataclasses import replace

import gmpy2 as mp

import gfn_family_shared_check as scheduler
from gfn_discovery_ordinary import plan as plan538
from gfn_discovery_parity_kernel import N, plan as plan484
from gfn_family_spacing import SPAN
from gfn_family_spacing_check import chunks


FIRST, WIDTH, INSIDE, SIZE = 100, 3102, 338, 4
SHIFT = FIRST+INSIDE
LOCAL = INSIDE*((1 << WIDTH)-1)+(1 << FIRST)-1
WEIGHTED = ((1 << INSIDE)-1)*((1 << WIDTH)-1)+(((1 << FIRST)-1) << INSIDE)
E = (1 << WIDTH)-2


def digits(base):
    """Low and high member of each repeated pair, before adding the final one."""
    assert base >= 4 and base % 3
    if base % 3 == 1:
        low = high = (base-1)//3
    else:
        low, high = (2*base-1)//3, (base-2)//3
    assert 0 <= low < base-1 and 0 <= high < base
    assert 3*(low+base*high) == base*base-1
    return low, high


def check_digits(base, count):
    pair = digits(base)
    assert count >= 2 and count % 2 == 0
    carry = 0
    for i in range(count):
        x = pair[i % 2]+(i == 0)
        carry, remainder = divmod(3*x+carry, base)
        assert remainder == (2 if i == 0 else 0)
    assert carry == 1
    for length in (2, 4, 8, 32):
        x = pow(3, -1, base**length+1)
        for index in range(length):
            x, digit = divmod(x, base)
            assert digit == pair[index % 2]+(index == 0)
        assert not x


def check_words(tail):
    delta = (1 << tail)-1
    block = (mp.mpz(1) << SPAN)-1-delta
    widths, words = chunks(block, scheduler.CHECK)
    assert widths == [FIRST]+[WIDTH]*INSIDE
    c0 = c1 = 0
    for i, (word, size) in enumerate(zip(words, widths, strict=True)):
        assert word == (1 << size)-1-delta*(i == INSIDE)
        c0 += word
        c1 = 2*c1+word
    assert c0 == LOCAL-delta and c1 == WEIGHTED-delta
    assert INSIDE*((1 << WIDTH)-1)+(1 << FIRST)-c0 == 1 << tail
    assert ((1 << INSIDE)-1)*E+(1 << SHIFT)-c1 == 1 << tail
    total = (SIZE-1)*WEIGHTED+c1
    assert SIZE*((1 << INSIDE)-1)*E+(SIZE-1)*((1 << SHIFT)-1)+(1 << SHIFT)-total == 1 << tail
    assert total.bit_length() == 3442
    print("Tail, local, weighted, group bits, triples excluding leading bit",
          tail, c0.bit_length(), c1.bit_length(), total.bit_length(), total.bit_count()-1)
    return words


def reference(base, length):
    modulus = mp.mpz(base)**length+1
    x = mp.invert(3, modulus)
    assert 3*x == modulus+1 and 3*x*x % modulus == x
    powers = [x]
    for _ in range(INSIDE):
        powers.append(powers[-1]**2 % modulus)
    weighted = 3*powers[-1] % modulus
    assert weighted == mp.powmod(x, (1 << INSIDE)-1, modulus)
    local = mp.powmod(x, INSIDE, modulus)
    assert local == powers[8]*powers[6]*powers[4]*powers[1] % modulus
    return modulus, powers, local, weighted


def bit_stream(modulus, x, tail):
    """Direct toy replay. Keep the interior states before the final chunk."""
    state = x
    local = weighted = 1
    for interval in range(INSIDE+1):
        size = WIDTH if interval else FIRST
        zeros = tail if interval == INSIDE else 0
        for _ in range(size-zeros):
            state = 3*state*state % modulus
        for _ in range(zeros):
            state = state*state % modulus
        if interval < INSIDE:
            local = local*state % modulus
            weighted = weighted*weighted*state % modulus
    return state, local, weighted


def group(modulus, rows):
    actual, squares, products = scheduler.shared(rows, modulus, scheduler.design.combined(WIDTH, SIZE, True))
    assert (squares, products) == (3534, 78)
    assert actual == scheduler.independent(rows, modulus)
    return actual


def faults(modulus, x, rows):
    expected = rows[-1].end
    row = rows[0]
    assert expected != x
    # A stale final checkpoint and an off-by-one first correction both fail.
    changed = replace(rows[-1], end=x)
    assert group(modulus, [*rows[:-1], changed]) != changed.end
    changed = replace(row, correction=row.correction-1)
    assert group(modulus, [changed, *rows[1:]]) == expected*x % modulus != expected
    changed = replace(row, acc=row.acc*x % modulus)
    assert group(modulus, [changed, *rows[1:]]) != expected
    # Arithmetic invariances. Whole-image and provenance checks matter.
    assert group(modulus, [replace(row, acc=modulus-row.acc), *rows[1:]]) == expected
    opposite = replace(rows[1], acc=rows[1].acc*3 % modulus)
    assert group(modulus, [changed, opposite, *rows[2:]]) == expected
    assert group(modulus, [rows[1], rows[0], *rows[2:]]) == expected
    assert group(modulus, [replace(row, seed=modulus-x), *rows[1:]]) == expected


def checks(base, length, cases, toy):
    modulus, powers, local, weighted = reference(base, length)
    x = powers[0]
    witnesses = {}
    for tail, words in cases.items():
        delta = (1 << tail)-1
        end = powers[tail]
        if toy:
            assert bit_stream(int(modulus), int(x), tail) == (end, local, weighted)
        else:
            assert len(set(powers[:28])) == 28
        assert (mp.powmod(local, E+1, modulus)*mp.powmod(x, 1 << FIRST, modulus)
                *mp.powmod(3, LOCAL-delta, modulus)) % modulus == end
        witness = scheduler.Witness(x, end, weighted, WEIGHTED-delta)
        assert scheduler.separate(witness, modulus)
        if toy:
            assert scheduler.walk(x, words, modulus, False) == witness
        witnesses[tail] = witness
    for tail, witness in witnesses.items():
        rows = [witnesses[0]]*(SIZE-1)+[witness]
        assert group(modulus, rows) == witness.end != 0
        if tail:
            faults(modulus, x, rows)
    return powers


def main():
    assert (scheduler.FIRST, scheduler.WIDTH, scheduler.INSIDE, scheduler.SIZE) == (FIRST, WIDTH, INSIDE, SIZE)
    assert SHIFT == scheduler.SHIFT and LOCAL > 0 and WEIGHTED == scheduler.LIMIT
    assert SPAN == FIRST+WIDTH*INSIDE == 1 << 20
    cases = {tail: check_words(tail) for tail in (0, 1, 27)}
    for base in (4, 8):
        check_digits(base, 32)
        powers = checks(base, 2, cases, True)
        if base == 4:
            assert powers[4] == powers[27] == 1
        else:
            assert powers[2] == powers[4]
        print("Toy base, X, X^4, X^16, X^(2^27)", base, *(powers[k] for k in (0, 2, 4, 27)))
    assert N == 1 << 21 and 100*N > 1 << 27
    for p in (plan484(), plan538()):
        base = p.radix
        assert base > 3**100 and (pow(base, N, 12)+1)%12 == 5
        check_digits(base, N)
        checks(base, 8, cases, False)
        print("Public d, C mod 3, physical digits, proved order floor", p.d, base % 3, N, 102*N)
    print("Twelve clean schedules and eight sets of seven damage controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable steady-state checks")
    main()
