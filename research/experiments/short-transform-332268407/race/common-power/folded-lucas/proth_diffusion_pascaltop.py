"""Evaluate all high-valuation contributions to the binomial probes at full size."""

from math import isqrt
from time import process_time

from gmpy2 import mpz

from proth_diffusion_cartier import monomials
from proth_diffusion_pascal import PLANS, group_parity, shift
from proth_diffusion_sections import EXCEPTIONS
from proth_diffusion_swap import MAX_H, K, max_root
from proth_eta import COUNT, EXPONENT
from proth_eta_inverse import small_primes

BLOCK = 1 << 15


def sieve_masks():
    """Only the starting phase of a periodic mask changes with the trial parameters."""
    masks = {}
    for q in small_primes(197):
        if q < 5:
            continue
        squares = {i * i % q for i in range(q)}
        pattern = mpz(sum(1 << i for i in range(q) if 6 * i % q in squares))
        repeat = ((mpz(1) << ((BLOCK // q + 2) * q)) - 1) // ((1 << q) - 1)
        masks[q] = pattern * repeat, squares
    return masks


def candidates(e, a, first, masks):
    base = a * a << (2 * e - 1)
    tests = []
    for q, (mask, squares) in masks.items():
        offset = (2 - base + a * pow(2, e - K, q)) * pow(3, -1, q) % q
        # Independent check with the original full norm over all q phases.
        odd = 1 - a * pow(2, K + e, q)
        step = pow(2, EXPONENT, q)
        for t in range(q):
            square = (1 + (2 + 3 * t) * step - odd * odd) % q in squares
            assert square == bool(mask.bit_test((t + offset) % q))
        tests.append((q, offset, mask))
    for low in range(first, COUNT, BLOCK):
        bits = (mpz(1) << min(COUNT - low, BLOCK)) - 1
        for q, offset, mask in tests:
            bits &= mask >> ((low + offset) % q)
            if not bits:
                break
        while bits:
            yield low + bits.bit_scan1()
            bits &= bits - 1


def high_labels():
    masks = sieve_masks()
    assert max_root(MAX_H, 16) == 0
    checked = []
    exceptional = set()
    for e in range(14, 3, -2):
        bound = max_root(MAX_H, e)
        trials = 0
        hits = []
        for a in range(-bound, bound + 1):
            if a % 8 != 1 or a % 3 == 2:
                continue
            base = a * a << (2 * e - 1)
            first = (base + int(a < 0)) // 3
            assert 2 + 3 * (first - 1) < base + int(a < 0) <= 2 + 3 * first
            trials += COUNT - first
            for t in candidates(e, a, first, masks):
                assert 2 + 3 * t == base and a > 0 and isqrt(a) ** 2 == a
                hits.append(base)
        # Independently generate the equality solutions a=u^2.
        assert hits == [
            u**4 << (2 * e - 1) for u in range(1, isqrt(bound) + 1, 2) if u % 3
        ]
        assert not exceptional.intersection(hits)
        exceptional.update(hits)
        checked.append(trials)
        print("e, tested, equalities", e, trials, len(hits))
        if e == 8:
            assert exceptional == set(EXCEPTIONS)
    assert sum(checked[:-2]) == 819_844_441
    assert checked[-2:] == [2_337_425_413, 9_351_598_738]
    axis = {2 * u * u for u in range(1, isqrt(MAX_H // 2) + 1) if u % 3}
    assert exceptional < axis and len(exceptional) == 24 and len(axis) == 6689
    return {(h - 2) // 3 for h in axis - exceptional}


def probes(labels):
    offset = shift(COUNT)
    addresses = [(s + offset) % COUNT for s in labels]
    answers = {}
    words = []
    for p in PLANS[0]:
        top = ((p + 1) << 20) - 1
        word = 0
        for j in (-1, *monomials(top)):
            x = top if j == -1 else top ^ (1 << j)
            if x < offset <= top:
                continue
            t = (x - offset) % COUNT
            answer = group_parity(addresses, x, offset)
            # Use the original, unrotated label differences as an independent check.
            assert answer == sum(s <= t and (t - s) & ~x == 0 for s in labels) % 2
            answers[t] = answer
            word |= answer << (j + 1)
        words.append(word)
        print("Prefix, packed answers", p, f"{word:07x}")
    assert words == [
        0x6548070,
        0x4D31C3C,
        0x0C238D3,
        0x00A87D0,
        0x139EE5F,
        0x2880493,
        0x0103640,
        0x00665BC,
    ]
    assert len(answers) == 191 and sum(answers.values()) == 84
    print("Distinct probes, high ones", len(answers), sum(answers.values()))


if __name__ == "__main__":
    start = process_time()
    labels = high_labels()
    print("High labels", len(labels))
    probes(labels)
    print("CPU seconds", round(process_time() - start, 4))
