"""Exact adaptive strike experiments for shifted prime candidates."""

from functools import cache
from itertools import product
from math import prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import primorial

Z = 2**24
Y = 2**25
GRID_LIMIT = 6_494_721
SIDE = 8192
M = 166_900_000
K = 117_000_000
SMALL_PRIMES = (17, 19, 23, 29)


def full_scale():
    ctx.prec = 120
    log_z = arb(Z).log()
    height = (GRID_LIMIT - 1) * 4 * (SIDE - 1) * arb(6).log()
    x = arb(400_000_000_000)
    log_x = x.log()
    assert x * (1 - arb("0.05") / log_x**2) - Z * log_z > height
    harmonic = (
        log_x * (1 + arb("0.2") / log_x**2) / (log_z * (1 - arb("0.2") / log_z**2))
    )
    correction = arb("1.51012") * (GRID_LIMIT - 1) / ((Z - GRID_LIMIT) * log_z)
    print("Log-height, adaptive multiplier", height, harmonic * correction.exp())
    for probes in (1, 14, 128):
        log_gain = height * probes / (GRID_LIMIT - 1) / (log_z * (Z - probes))
        print("Reports and elementary ceiling", probes, log_gain.exp())
    assert 2 * (2**5 * 3**4) ** 2 < Z

    bits = primorial(Y).bit_length()
    low = bits - 1 + K + M
    high = bits + 1 + K + M + 46
    assert bits + 1 + K + 46 < M
    digits = arb(2).log() / arb(10).log()
    assert low * digits > 10**8
    print("Primorial bits and decimal log bounds", bits, low * digits, high * digits)
    log_y = arb(Y).log()
    mertens = arb.const_euler().exp() * log_y * (1 + arb("0.2") / log_y**2)
    bound = 2 * mertens / (K * arb(2).log())
    print("Conditional prime and 14-test upper bounds", bound, 14 * bound)
    assert (Z // 2) - (Z // 2) // 3 == 5_592_406


def branches(state, targets):
    # Every prime either singles out its forbidden residue or removes that residue.
    local = []
    for possible, target in zip(state, targets):
        mark = possible & target
        local.append([part for part in (mark, possible ^ mark) if part])
    return product(*local)


def optimal_policy(residues, budget):
    """Integer Bellman calculation. Every CRT assignment has equal weight."""
    decisions = {}

    @cache
    def visit(available, state):
        best = -1
        for index in available:
            safe = prod(
                (possible & ~target).bit_count()
                for possible, target in zip(state, residues[index])
            )
            if safe > best:
                best = safe
                decisions[available, state] = (False, index)
        if len(residues) - len(available) < budget:
            for index in available:
                others = tuple(i for i in available if i != index)
                success = sum(
                    visit(others, new_state)
                    for new_state in branches(state, residues[index])
                )
                if success > best:
                    best = success
                    decisions[available, state] = (True, index)
        return best

    root = tuple((1 << p) - 1 for p in SMALL_PRIMES)
    score = visit(tuple(range(len(residues))), root)
    visit.cache_clear()
    return score, decisions, root


def verify_policy(residues, decisions, root, strikes):
    """Replay the selected policy by concrete modular arithmetic on every lift."""

    def visit(available, state, ids):
        assert len(ids) == prod(part.bit_count() for part in state)
        reveal, index = decisions[available, state]
        if not reveal:
            # A singleton residue means an earlier query had a strike here.
            neutral = prod(max(1, part.bit_count() - 1) for part in state)
            return int((strikes[index, ids] == 0).sum()), neutral
        others = tuple(i for i in available if i != index)
        hits = strikes[index, ids]
        wins = neutral = 0
        for report in np.unique(hits):
            child = tuple(
                (possible & target if (int(report) >> j) & 1 else possible & ~target)
                for j, (possible, target) in enumerate(zip(state, residues[index]))
            )
            w, n = visit(others, child, ids[hits == report])
            wins += w
            neutral += n
        return wins, neutral

    return visit(tuple(range(len(residues))), root, np.arange(strikes.shape[1]))


def toy(name, coefficients, offset, stride):
    # Each label is 1 + coefficient * (offset + stride * U).
    period = prod(SMALL_PRIMES)
    lifts = np.arange(period, dtype=np.int64)
    strikes = np.zeros((len(coefficients), period), dtype=np.uint8)
    residues = []
    for i, coefficient in enumerate(coefficients):
        locations = []
        for j, p in enumerate(SMALL_PRIMES):
            forbidden = (-pow(coefficient, -1, p) - offset) * pow(stride, -1, p) % p
            locations.append(1 << forbidden)
            values = (1 + coefficient % p * (offset % p + stride % p * (lifts % p))) % p
            strikes[i] |= (values == 0).astype(np.uint8) << j
        residues.append(tuple(locations))
    base = prod(p - 1 for p in SMALL_PRIMES)
    assert all(int((line == 0).sum()) == base for line in strikes)
    print(name, "lifts, baseline", period, base)
    for budget in (0, 1, 2, 3, 5):
        score, decisions, root = optimal_policy(residues, budget)
        wins, neutral = verify_policy(residues, decisions, root, strikes)
        assert score == wins and neutral == base
        if name == "square":
            assert score == base
        print(
            "Reports, optimal wins, gain, states",
            budget,
            wins,
            wins / base,
            len(decisions),
        )
    return strikes


def reduced():
    period = prod(SMALL_PRIMES)
    factors = [r for r in range(1, 9) if r % 3]
    wheel = int(primorial(13)) // 6
    c = 1 if wheel % 3 == 1 else 5
    offset = wheel * (6 * period + c)
    step = 6 * wheel
    coefficients = [2**40 * r**2 for r in factors]
    hits = toy("square", coefficients, offset, step)
    for count in range(1, len(factors)):
        clean = (hits[:count] == 0).all(axis=0)
        denominator = prod(p - count for p in SMALL_PRIMES)
        numerator = prod(p - count - 1 for p in SMALL_PRIMES)
        assert int(clean.sum()) == denominator
        assert int((clean & (hits[count] == 0)).sum()) == numerator
    checked = prime_count = 0
    for i, coefficient in enumerate(coefficients):
        for u in range(0, period, 541):
            n = 1 + coefficient * (offset + step * u)
            assert n % 24 == 17 and (n - 1) >> 40 < 2**40
            prime = bool(fmpz(n).is_prime())
            assert (pow(3, (n - 1) // 2, n) == n - 1) == prime
            assert not prime or hits[i, u] == 0
            checked += 1
            prime_count += int(prime)
    print("Independent prime checks and primes", checked, prime_count)
    multipliers = [16**i * 81**j for j in range(2) for i in range(3)]
    toy("rectangle", multipliers, 2**22 * 3**13, 2**22 * 3**13 * step)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    ctx.threads = 1
    start = process_time()
    full_scale()
    reduced()
    print("CPU seconds", process_time() - start)
