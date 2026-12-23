"""Exact ternary choices for binary Horner chunks and a range check for multiplier 27."""

from contextlib import redirect_stdout
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise, product
from math import ceil, prod
from re import sub

from flint import fmpz
import numpy as np

import gfn_dither as dither
import gfn_dither_lazy_range as lazy
import gfn_scalar_sensitivity as timing
import gfn_symmetric_carry as carry
from gfn_disjoint_grid import RANKS
from gfn_dither_lazy import raw_weight
from gfn_shift_four import ENDS


BLOCK = carry.checks.MIXED
FIRST = (carry.SPAN-1) % BLOCK+1
HEAD = FIRST+4*BLOCK
FAMILIES = (tuple(16*d for d in ENDS), tuple(2*d for d in RANKS))


def stats(word):
    active = len(word)-word.count("0")
    switches = sum(a != b for a, b in pairwise(word))
    return active+switches, word.count("3"), active


def horner(word):
    value = 0
    for digit in word:
        value = 2*value+int(digit)
    return value


def optimum(bits):
    """Track the surplus carried from the already processed low digits."""
    costs = {(0, None): (0, 0, 0)}
    history = []
    for i, char in enumerate(reversed(bits)):
        bit = int(char)
        choices = (bit,) if i in (0, len(bits)-1) else (0, 1, 3)
        updated = {}
        back = {}
        for state, (score, triples, active) in costs.items():
            extra, last = state
            for digit in choices:
                diff = digit+extra-bit
                if diff % 2:
                    continue
                after = diff//2, digit
                assert 0 <= after[0] <= 2
                switch = last is not None and last != digit
                price = (score+(digit != 0)+switch, triples+(digit == 3), active+(digit != 0))
                if after not in updated or price < updated[after]:
                    updated[after] = price
                    back[after] = state
        costs = updated
        history.append(back)
    state = (0, int(bits[0]))
    best = costs[state]
    digits = []
    for layer in reversed(history):
        digits.append(str(state[1]))
        state = layer[state]
    result = "".join(digits)
    assert stats(result) == best <= stats(bits)
    assert result[0] == bits[0] and result[-1] == bits[-1]
    assert horner(result) == int(bits, 2)
    return result


def guarded(bits):
    """Compress isolated 11 or replace 10(1^k)01 with two zeroes and k+2 threes."""
    def change(match):
        size = len(match[0])
        return "03" if size == 2 else "00"+"3"*(size-2)
    return sub("(?<=0)(?:101*01|11)(?=0)", change, bits)


def controls():
    checked = 0
    for size in range(1, 10):
        best = {}
        for digits in product("013", repeat=size):
            if "3" in (digits[0], digits[-1]):
                continue
            word = "".join(digits)
            value = horner(word)
            if value >= 1 << size:
                continue
            bits = format(value, f"0{size}b")
            if (bits[0], bits[-1]) != (word[0], word[-1]):
                continue
            best[bits] = min(best.get(bits, stats(bits)), stats(word))
        assert len(best) == 1 << size
        for bits, expected in best.items():
            result = optimum(bits)
            assert stats(result) == expected
            assert horner(guarded(bits)) == int(bits, 2)
            for seed, modulus in ((0, 8), (3, 15), (7, 77), (5, 101)):
                value = seed
                for digit in result:
                    value = value*value*3**int(digit) % modulus
                truth = pow(seed, 1 << size, modulus)*pow(3, int(bits, 2), modulus)
                assert value == truth % modulus
            checked += 1
    print("Exhaustive binary words and modular paths", checked, 4*checked)


def edges(base, log_length):
    odd = base//(base & -base)
    w = prod(carry.grid.component(int(p), 37) for p, _ in fmpz(odd).factor())
    lower = upper = odd
    scale = 0
    for _ in range(log_length):
        lower, upper = lower**2, upper**2
        drop = max(0, upper.bit_length()-HEAD-w.bit_length()-100)
        lower >>= drop
        upper = -(-upper >> drop)
        scale = 2*scale+drop
    lower, upper = lower//w, -(-upper//w)
    mixed = lower.bit_length()+scale-1
    drop = mixed-scale-HEAD
    assert drop >= 0 and lower >> drop == upper >> drop
    prefix = bin(lower >> drop)[3:]
    assert len(prefix) == HEAD
    start = [prefix[:FIRST]]+[prefix[i:i+BLOCK] for i in range(FIRST, HEAD, BLOCK)]
    # Ignore an incomplete crossover. The last complete chunk can be short at a span start.
    remainder = mixed % carry.SPAN
    skipped = remainder if remainder < FIRST else (remainder-FIRST) % BLOCK
    pos = mixed-skipped
    sizes = []
    for _ in range(4):
        size = FIRST if pos % carry.SPAN == FIRST else BLOCK
        sizes.insert(0, size)
        pos -= size
    assert pos > HEAD
    modulus = 1 << (mixed-pos)
    tail = pow(odd, 1 << log_length, modulus)*pow(w, -1, modulus) % modulus
    suffix = format(tail >> skipped, f"0{sum(sizes)}b")
    end = []
    offset = 0
    for size in sizes:
        end.append(suffix[offset:offset+size])
        offset += size
    if log_length == 10:
        power, rem = divmod(odd**1024, w)
        exact = bin(power)[3:]
        assert rem == 0 and mixed == len(exact)
        assert exact.startswith(prefix) and exact[pos:mixed-skipped] == suffix
    return start, end


def masks(radix, multiplier, small):
    """Repeat the interval decisions on the actual matrix for a physical packed radix."""
    whole = [dither.nearest(multiplier*m, radix) for m in (*dither.COFACTORS, dither.Q)]
    matrix = [[dither.center(t, q) for t in whole] for q in dither.FIELDS]
    bounds = list(lazy.BOUNDS)
    inputs = outputs = 0
    for i, q in enumerate(dither.FIELDS[:2]):
        if any(bounds[i][1]+row[1-i] >= lazy.H for row in matrix[:2]):
            inputs |= 1 << i
            bounds[i] = (-(q//2), q//2)
    for j, (q, row) in enumerate(zip(dither.FIELDS, matrix, strict=True)):
        lo, hi = -small, small
        for i, ((a, b), weight) in enumerate(zip(bounds, row, strict=True)):
            assert -lazy.H <= a+row[i ^ 1] <= b+row[i ^ 1] < lazy.H
            lo += min(a*weight, b*weight)
            hi += max(a*weight, b*weight)
        left, right = lazy.integer_image(lo, hi, q)
        if left <= -lazy.H or right >= lazy.H:
            assert j < 2 and 2*max(-left, right) < 3*q
            outputs |= 1 << j
    return inputs, outputs, matrix[0][1]


def ranges():
    lazy.certify()
    slope = 411265*dither.UNIT
    top = ceil(lazy.RATIO*slope)+lazy.MASS
    assert 27*15232*dither.UNIT+1 < slope
    assert Fraction(slope, min(dither.FIELDS))+1 < dither.UNIT//2048
    assert top+dither.SPLIT < 7*slope < 1 << 55
    err = Fraction(lazy.MASS+dither.SPLIT, 7864*dither.UNIT)+Fraction(7*slope, 1 << 57)
    assert lazy.RATIO+err+1 < 8 and err < 1-dither.GUARD
    low, high = carry.LOW**4, carry.HIGH**4
    assert Fraction(27*dither.Q+high, low-1) < 411266*low
    assert Fraction(lazy.MASS, dither.SCALE)+Fraction(411267, low) < dither.DELTA
    high_part = lazy.MASS*(dither.UNIT//2+1)+top+7*slope+dither.UNIT
    assert high_part+lazy.MASS < 1 << 63
    small = (high_part+lazy.MASS)//dither.UNIT+1
    for j, q in enumerate(dither.FIELDS):
        bound = lazy.MASS*(q//2)+small
        assert bound < 1 << 63
        quotient = (bound+lazy.H*q)//lazy.R
        assert 2*quotient < 3*q and (j < 2 or quotient < lazy.H)
    print("Lift error, signed top shift, small limit", float(err), top >> 24, small)
    for family in FAMILIES:
        print("Input and quotient masks", [masks(b**4, 27, small)[:2] for b in family])
    radix = FAMILIES[-1][-1]**4
    assert masks(radix, 3, lazy.SMALL)[0] == 0
    ins, outs, weight = masks(radix, 27, small)
    word = 2119397799
    q = dither.FIELDS[0]
    w = dither.center(pow(lazy.R, 6, q)*pow((dither.N//2)*dither.COFACTORS[0], -1, q), q)
    raw = raw_weight(word, w, q)
    assert (ins, outs) == (1, 3) and raw*dither.COFACTORS[0] < dither.GUARD*dither.Q
    assert raw == 1214455407 and raw+weight >= lazy.H
    print("Uncorrected first pair sum at 27", raw+weight)


def evaluate(chunks):
    paths = [chunks, [word.replace("11", "03") for word in chunks],
             [guarded(word) for word in chunks], [optimum(word) for word in chunks]]
    results = []
    print("Chunks, steps, digest", len(chunks), sum(map(len, chunks)),
          sha256("".join(chunks).encode()).hexdigest())
    for name, words in zip(("binary", "pairs", "guarded", "optimal"), paths, strict=True):
        assert all(horner(x) == int(b, 2) for x, b in zip(words, chunks, strict=True))
        score, extra, active = map(sum, zip(*(stats(word) for word in words), strict=True))
        results.append((score, active, score-active))
        print(name, "combined, active, switches, 27s", score, active, score-active, extra)
    savings = [1-after/before for before, after in zip(results[0], results[-1], strict=True)]
    print("Reductions %", *(round(100*v, 6) for v in savings))
    delta = [a-b for a, b in zip(results[0], results[-1], strict=True)]
    print("Break-even multipliers on active and switch costs",
          *(round(x/extra, 8) for x in delta[1:]))
    return results, min(savings[0]-.15, savings[1]-.08, savings[2]-.08) >= 0


def timers():
    """Test for a transferable positive cost of nonunits and multiplier changes."""
    pilot = timing.trial.pilot
    with redirect_stdout(None):
        columns = pilot.replay("high", timing.PILOT)[0]
        scalar = timing.trial.replay("high", timing.SCALAR)[0]
    bits = "".join(f"{w:048b}" for w in pilot.words(pilot.POINTS["high"])[:33])
    design = []
    for i in range(4):
        score, _, active = stats(bits[396*i:396*(i+1)])
        design.append((active, score-active))
    print("Block counts", design)
    rates = np.array(design)/396
    shared = rates.sum(axis=1, keepdims=True)
    print("Condition number", np.linalg.cond(rates))
    differences = []
    for mixed, plain in (columns, scalar):
        gap = [1000*float(m[0][0]-p[0][0]) for m, p in zip(mixed, plain, strict=True)]
        differences.append(np.array(gap))
    supported = True
    for train, test in (differences, differences[::-1]):
        coeff = np.linalg.lstsq(rates, train, rcond=None)[0]
        common = np.linalg.lstsq(shared, train, rcond=None)[0]
        predicted = [rates @ coeff, shared @ common, np.zeros(4)]
        errors = [float(np.mean((p-test)**2))**.5 for p in predicted]
        print("Step gaps us, coefficients, held-out RMSEs", train, coeff, errors)
        supported &= bool(np.all(coeff >= 0)) and errors[0] < min(errors[1:])
    print("Transferable timing gate", supported)
    order = np.array([-1., 1., -1., 1.])
    for train, test in (differences, differences[::-1]):
        effect = (order @ train)/len(order)
        rmse = np.mean((order*effect-test)**2)**.5
        print("Order-only cost and cross-trial RMSE", effect, rmse)
    for code, name in ((timing.PILOT, "gfn-columns-high"),
                       (timing.SCALAR, "gfn-scalar-transition-high")):
        mixed, plain = timing.incumbent(code, name)
        gap = [1000*float(m[1]-p[1]) for m, p in zip(mixed, plain, strict=True)]
        print("Six-field phase gaps", name, gap)
    # The older trials reverse engine order at low D and keep the phase order fixed.
    for point, code in timing.trial.budget.PROTECTED.items():
        with redirect_stdout(None):
            mixed, plain = timing.trial.budget.policy.trial.replay(point, code)[0]
        for j in (0, 1):
            gap = [1000*float(m[j]-p[j]) for m, p in zip(mixed, plain, strict=True)]
            print("Older phase gaps", point, ("six", "paired")[j], gap)


def run():
    controls()
    ranges()
    for family, pilot in zip(FAMILIES, ((63077, 51368), (63300, 51559)), strict=True):
        for base in family:
            edges(base, 10)
        leading, trailing = zip(*(edges(base, 23) for base in family), strict=True)
        rows, _ = evaluate(sum(leading, []))
        assert (rows[0][0], rows[-1][0]) == pilot
        _, passed = evaluate(sum(trailing, []))
        print("Fresh gate", passed)
    timers()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the arithmetic and optimizer checks")
    run()
