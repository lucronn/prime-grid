"""Reversible arithmetic simulation and interval bounds for quantum search."""

from fractions import Fraction
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import sys

from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
SIEVE = json.loads((HERE / "sieve.json").read_bytes())
M = SIEVE["m"]
N = SIEVE["noncube_survivors"]
YEAR = 365 * 86400


def doubling(history, pos, n):
    # A reversible XOR into a separate register, also defined on dirty targets.
    history[pos+1] ^= (history[pos]**2 - 2) % n


def ladder(pair, pos, bit, x, n):
    left, right = pair[pos]
    middle = (left * right - x) % n
    if bit:
        a, b = middle, (right**2 - 2) % n
    else:
        a, b = (left**2 - 2) % n, middle
    u, v = pair[pos+1]
    pair[pos+1] = u ^ a, v ^ b


def oracle(state, m):
    """Simulate the reversible Lucas phase gate basis branch by basis branch.

    No superposition is introduced into scratch registers other than by
    the index, so one trajectory per index suffices between diffusions.
    """
    width = (6 * len(state) - 1).bit_length()
    branches = []
    for j, amplitude in enumerate(state):
        k = 5 + 6*j
        n = (k << m) - 1
        assert k < 2**m-1 and n % 24 == 7
        history = [4] + [0] * (m-2)
        for t in range(m-2):
            doubling(history, t, n)
        x = history[-1]
        pair = [(2, x)] + [(0, 0)] * width
        digits = [int(digit) for digit in format(k, f"0{width}b")]
        for pos, bit in enumerate(digits):
            ladder(pair, pos, bit, x, n)
        if pair[-1][0] == 0:
            amplitude = -amplitude
        for pos in reversed(range(width)):
            ladder(pair, pos, digits[pos], x, n)
        assert pair == [(2, x)] + [(0, 0)] * width
        for t in reversed(range(m-2)):
            doubling(history, t, n)
        assert history == [4] + [0] * (m-2)
        branches.append(amplitude)
    return branches


def walsh(values):
    """Unnormalized Hadamards on the index register."""
    size = len(values)
    stride = 1
    while stride < size:
        for start in range(0, size, 2 * stride):
            for i in range(start, start+stride):
                left, right = values[i], values[i+stride]
                values[i], values[i+stride] = left + right, left - right
        stride *= 2


def search(m, size, queries):
    # Amplitudes are stored in units of 1/sqrt(size), exactly.
    state = [Fraction(1)] * size
    snapshots = [state]
    for _ in range(queries):
        marked = oracle(state, m)
        walsh(marked)
        marked[0] = -marked[0]
        walsh(marked)
        state = [-v / size for v in marked]
        assert sum(v*v for v in state) == size
        snapshots.append(state)
    # Trial division is used only after the simulated circuit has finished.
    primes = []
    for j in range(size):
        n = ((5 + 6*j) << m) - 1
        if all(n % d for d in range(2, isqrt(n)+1)):
            primes.append(j)
    actual = [sum((row[j]**2 for j in primes), Fraction()) / size for row in snapshots]
    # Exact Grover recurrence for amplitudes on good and bad states.
    good, bad = Fraction(1), Fraction(1)
    prob = Fraction(len(primes), size)
    for observed in actual:
        assert observed == good**2 * prob
        mean = (1 - prob)*bad - prob*good
        good, bad = 2*mean + good, 2*mean - bad
    return dict(height=m, size=size, prime_indices=primes,
                probabilities=[str(p) for p in actual])


def lower_bound(value, scale):
    return int((value * scale).lower().floor().unique_fmpz())


def model():
    # Allow both endpoints for log2(n). Conditional independence is an assumption.
    p = arb.const_euler().exp()*27 / arb(M + 30.5, 0.5)
    miss = (1 - p)**N
    mass = miss
    total = arb(0)
    upper = arb(0)
    success = {1126: arb(0), 1127: arb(0)}
    for h in range(27):
        theta = (arb(h)/N).sqrt().asin()
        angle = (2*1126+1) * theta
        if angle < arb.pi()/2:
            upper += mass * angle.sin()**2
        else:
            upper += mass
        for queries in success:
            success[queries] += mass * ((2*queries + 1)*theta).sin()**2
        total += mass
        mass *= (N-h) * p / ((h+1)*(1-p))
    # Bound the omitted tail independently; interval dependency in total
    # would give a looser estimate than the ratio of successive masses.
    ratio = N * p / (28*(1-p))
    tail = mass / (1-ratio)
    assert tail < arb("4e-22") and total + tail > arb("0.9999999")
    assert upper + tail < arb("0.5") and success[1127] > arb("0.5")
    assert (1-p)**4788178 > arb("0.5") and (1-p)**4788179 < arb("0.5")
    return dict(survivors=N, density_per_quadrillion_lower=lower_bound(p, 10**15),
                any_hit_ppb_lower=lower_bound(1-miss, 10**9),
                grover_1126_ppb_lower=lower_bound(success[1126], 10**9),
                upper_1126_ppb_ceiling=-lower_bound(-upper - tail, 10**9),
                grover_1127_ppb_lower=lower_bound(success[1127], 10**9),
                minimum_queries=1127, classical_trials=4788179)


def depth_controls():
    # The one-bit perturbations below change bit m-1 of a Lucas update.
    checks = 0
    for m in (40, 64, 96):
        for k in (2**30+1, 2**30+7, 2**30+1+6*((1 << 27)-1)):
            n = (k << m)-1
            mask = 1 << (m-1)
            assert ((-2) % n) & mask
            for i in range(1, m):
                if m//2 <= i < m//2+16:
                    continue
                assert not (((1 << (2*i))-2) % n) & mask
                checks += 1
    return checks


def cost(queries):
    updates = 2 * (M - 2) * queries
    width = M + 31
    dependent = M - 17
    layers = (dependent - 1).bit_length()
    assert layers == 29
    assert M+31 < 3 * 2**27 and 2**29 + 1 < 2*(M+30)
    return dict(full_residue_bits=width, time_per_query_seconds=YEAR//queries,
                trace_updates=updates, nanoseconds_per_update_floor=YEAR*10**9//updates,
                depth_each=layers, depth_all=updates*layers,
                two_qubit_gates=updates*(dependent-1),
                max_ns_per_layer_floor=YEAR*10**9//(updates*layers),
                stored_history_bits=(M-1)*width, influence_checks=depth_controls(),
                product_register_bits_lower=(M+30)*N, distinguishable_after=28)


def unit_power(exponent, n):
    a, b = 1, 0
    for digit in bin(exponent)[2:]:
        a, b = (a*a + 3*b*b) % n, 2*a*b % n
        if digit == '1':
            a, b = (2*a + 3*b) % n, (a + 2*b) % n
    return a, b


def phase_control(k, m, r, length):
    """Exact Fourier probability of the alternating outcome on a short register."""
    n = (k << m) - 1
    stride = k << (m-1)
    signed = {}
    for t in range(length):
        value = unit_power(stride*t, n)
        signed[value] = signed.get(value, 0) + (-1)**t
    probability = Fraction(sum(x*x for x in signed.values()), length**2)
    period = r // gcd(r, stride)
    if fmpz(n).is_prime():
        assert period == 2 and probability == Fraction(1, 2)
    else:
        assert period % 2 and probability <= Fraction(1, length)


def order_control():
    # Check the max 2-part of the order on entire products, including empty hits.
    from product import trace
    cases = []
    checked = 0
    for m, size in [(6, 8), (8, 32), (10, 32)]:
        numbers = [((5 + 6*j) << m) - 1 for j in range(size)]
        orders = []
        for j, n in enumerate(numbers):
            a, b = 1, 0
            r = 0
            while True:
                a, b = (2*a + 3*b) % n, (a + 2*b) % n
                r += 1
                if (a, b) == (1, 0):
                    break
                assert r < 4*n
            orders.append(r)
            for length in (2, 8, 32, 128):
                phase_control(5+6*j, m, r, length)
                checked += 1
        for start in range(0, size, 4):
            subset = numbers[start:start+4]
            modulus = prod(subset)
            assert modulus == lcm(*subset)
            r = lcm(*orders[start:start+4])
            assert unit_power(r, modulus) == (1, 0)
            expected = prod(n for n in subset if fmpz(n).is_prime())
            assert (r % (1 << m) == 0) == (expected > 1)
            if expected > 1:
                assert gcd(trace(4, r//2, modulus)+2, modulus) == expected
            cases.append(expected)
    return dict(blocks=len(cases), empty=cases.count(1), phase_checks=checked)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first calculation")
    ctx.prec = 192
    bounds = model()
    simulations = [search(m, size, 4) for m, size in
                   ((6, 8), (8, 8), (8, 16), (8, 32), (10, 64), (12, 128))]
    result = dict(ideal_model=bounds, arithmetic=cost(bounds["minimum_queries"]),
                  simulations=simulations, combined_order=order_control())
    path = HERE / "quantum.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(bounds, result["arithmetic"], result["combined_order"])
    print(simulations[1])


if __name__ == "__main__":
    main()
