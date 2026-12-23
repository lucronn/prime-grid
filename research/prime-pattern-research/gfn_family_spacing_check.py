"""Exercise the longer checkpoint spacings on the d=484 public bit stream."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gmpy2 as mp

from gfn_discovery_middle_reference import HEAD, PREFIX
from gfn_discovery_parity_check import guard_check, output_limit, recover, square, value
from gfn_discovery_parity_schedule import N, plan
from gfn_family_packet_stream import SOURCE, DIGESTS
from gfn_family_spacing import BASE, MIXED, SPAN, price, tune
from gfn_joint_rows import maximum_correction
from gfn_long_rows import build, evaluate
from gfn_rectangular_checks import Arithmetic

WIDTHS = MIXED, 2442, 2*MIXED


def exponent(radix, spans=1):
    bits = spans*SPAN+1
    endpoints = []
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=bits+160, round=direction):
            power = mp.mpfr(radix)**N/(2*(radix//484)**2*11**11)
            mantissa, shift = power.as_mantissa_exp()
            assert mantissa.bit_length()+shift == 332_504_891
            endpoints.append(mantissa >> (mantissa.bit_length()-bits))
    high, low = endpoints
    assert low == high and high.bit_length() == bits
    assert sha256(high[bits-HEAD:].digits(2).encode()).hexdigest() == PREFIX
    return high


def chunks(head, check):
    first = price(check).first
    widths = [first]+[check.width]*(check.exports-2)
    assert sum(widths) == SPAN and 2 <= len(widths) <= 683
    pieces = []
    left = SPAN
    for width in widths:
        left -= width
        pieces.append(int(head[left:left+width]))
    return widths, pieces


def symbolic(binary, widths, words, check):
    """Run the separate C++ big-integer scheduler at full exponent widths."""
    first, b = widths[:2]
    n = len(words)-1
    for label, data in (("real", words), ("ones", [(1 << w)-1 for w in widths]),
                        ("zeros", [0]*len(words))):
        header = f"{first} {b} {n+1} {check.runs[0]} {check.runs[1]} "
        payload = header+" ".join(format(c, "x") for c in data)+"\n"
        rows = list(evaluate(binary, payload.encode()))
        assert len(rows) == 2
        squares, products = n-1, 2*n-1
        for k, ((s, p, tripled), powers) in enumerate(rows):
            correction = sum(x << (i*k) for i, x in enumerate(reversed(data)))
            assert powers == ((1 << b)-(1 << k), 1 << (first+k*n), correction)
            assert 0 <= correction <= maximum_correction(b, k, first, n)
            assert 0 <= correction.bit_count()-tripled <= 1
            squares += s
            products += p
        assert squares <= check.squares and products <= check.products
        if label == "ones":
            assert (squares, products) == (check.squares, check.products)
        print("Symbolic", check.width, label, squares, products,
              "correction bits", *(powers[2].bit_length() for _, powers in rows))


def walk(widths, words, modulus, errors):
    x = 3
    states = []
    for i, (width, word) in enumerate(zip(widths, words, strict=True)):
        x = int(mp.powmod(x, 1 << width, modulus)*mp.powmod(3, word, modulus) % modulus)
        x = x*errors.get(i-len(words), 1) % modulus
        states.append(x)
    return states


def decisions(states, words, check, modulus):
    votes = []
    n = len(words)-1
    for k, run in enumerate(check.runs):
        row = Arithmetic(modulus)
        result = None
        correction = 0
        for i, (word, state) in enumerate(zip(words, states, strict=True)):
            correction = (correction << k)+word
            if i < n:
                if k and result is not None:
                    result = row.square(result)
                result = row.multiply(result, state)
        seed = defaultdict(list)
        seed[price(check).first+k*n].append(3)
        right = row.finish(result, check.width, k, run, seed, correction)
        votes.append(right == states[-1])
    return tuple(votes)


def scalar(head, widths, words, check):
    for modulus in (1009, 10007, 1009*1013, 1_000_000_007):
        endpoint = int(mp.powmod(3, head, modulus))
        reference = walk(widths, words, modulus, {})
        assert endpoint == reference[-1] != 0
        assert decisions(reference, words, check, modulus) == (True, True)
        for bad, predicted in (({-1: -1}, (False, False)),
                               ({-1: -1, -2: -1}, (True, False)),
                               ({-3: 2, -2: pow(8, -1, modulus), -1: 4}, (True, True))):
            damaged = walk(widths, words, modulus, bad)
            assert damaged[-1] != endpoint
            assert decisions(damaged, words, check, modulus) == predicted
        # A last zero is inadmissible regardless of both row verdicts.
        zeros = [0]*len(words)
        assert decisions(zeros, words, check, modulus) == (True, True)
        assert not zeros[-1]
        print("Scalar endpoint and damage controls", check.width, modulus, endpoint)


def signed_call(p, head, width):
    """One uninterrupted transition, entered at the scheduled first full interval."""
    first = price(tune(width)).first
    bits = head.digits(2)
    segment = bits[1+first:1+first+width]
    n = 8
    modulus = p.radix**n+1
    seed = pow(3, int(bits[:first+1], 2), modulus)
    scaled = seed*pow(p.d, -1, modulus) % modulus
    digits = []
    for _ in range(n):
        scaled, digit = divmod(scaled, p.radix)
        digits.append(digit)
    assert not scaled and p.d*value(digits, p.radix) % modulus == seed
    image = [[x*scale % q for x in digits] for q, _, _, scale in p.fields]
    parity = [x & 1 for x in digits]
    bounds = {q: output_limit(q) for q, *_ in p.fields}
    rng, stats = Random(20261223517+width), Counter()
    draws = [4, 65532]+[rng.randrange(8192)*8+4 for _ in range(n-2)]
    for step in segment:
        multiplier = 3 if step == "1" else 1
        raw = square(digits)
        diagonal = [0 if i & 1 else parity[i//2] ^ parity[i//2+n//2] for i in range(n)]
        assert diagonal == [x & 1 for x in raw]
        inverse = recover(raw, image, p.fields, bounds, rng, stats)
        terms = [p.transport(row, b, stats) for row, b in zip(inverse, diagonal, strict=True)]
        outputs = p.project(terms, raw, draws, multiplier, stats)
        digits, parity, image = p.emit(outputs, multiplier, stats)
        seed = seed*seed*multiplier % modulus
        assert p.d*value(digits, p.radix) % modulus == seed
    assert seed == pow(3, int(bits[:1+first+width], 2), modulus)
    assert stats["inverse words"] == 11*n*width
    print("Signed transition: first, steps, threes, inverse words, retags",
          first, width, segment.count("1"), stats["inverse words"], stats["retagged"])


def main():
    name = "gfn_both_segment.cuh"
    assert sha256((SOURCE/name).read_bytes()).hexdigest() == DIGESTS[name]
    guard_check()
    p = plan()
    head = exponent(p.radix)
    assert tune(MIXED).loaded == BASE.loaded
    with TemporaryDirectory() as folder:
        binary = build(Path(folder))
        for width in WIDTHS:
            check = tune(width)
            widths, words = chunks(head, check)
            symbolic(binary, widths, words, check)
            scalar(head, widths, words, check)
            if width != MIXED:
                signed_call(p, head, width)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable interval checks")
    main()
