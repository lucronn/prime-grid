"""A shared full-width challenge and a checked root of either sign."""
from fractions import Fraction
import json
from math import gcd
from pathlib import Path
from random import Random
import sys
from time import perf_counter, process_time

from flint import arb, ctx, fmpz

from root_budget import HERE, M, N_BITS, PERFECT_ROUNDS, shared_perfect


def sweep():
    checked = primes = composites = passed = 0
    rng = Random(16623)
    for m in (4, 6, 8):
        Q = 1 << m
        for k in range(5, min(Q-1, 100), 6):
            n = k*Q-1
            roots = {x*x % n for x in range(n)}
            eligible = roots | {(-x) % n for x in roots}
            factors = [int(q) for q, _ in fmpz(n).factor()]
            if len(factors) == 1:
                assert factors[0] == n and len(eligible) == n
                primes += 1
            else:
                a, b = factors[:2]
                assert 2*a*b*len(eligible) <= (a+1)*(b+1)*n
                composites += 1
            assert gcd(k, n) == 1
            for _ in range(64):
                S = rng.getrandbits(2*m+222)
                carry, lo = divmod(S, Q)
                hi, mid = divmod(carry, Q)
                target = ((lo*k+mid)*k+hi) % n
                assert target == k*k*S % n
                assert (target in eligible) == (S % n in eligible)
                r = pow(target, (n+1)//4, n)
                ok = r*r % n in (target, (-target) % n)
                assert not ok or target in eligible
                assert len(factors) != 1 or ok
                passed += int(ok)
                checked += 1
    return dict(primes=primes, composites=composites, labels=checked, power_passes=passed)


def distribution():
    # Total variation of two outputs from one shared 16-bit seed.
    a, b = 5*16-1, 11*16-1
    assert gcd(a, b) == 1
    size = 2**16
    counts = [0]*(a*b)
    for s in range(size):
        counts[(25*s % a)*b + 121*s % b] += 1
    tv = Fraction(sum(abs(c*a*b-size) for c in counts), 2*size*a*b)
    rem = size % (a*b)
    assert tv == Fraction(rem*(a*b-rem), size*a*b)
    return dict(samples=size, pairs=a*b, total_variation=str(tv))


def evaluate():
    base = json.loads((HERE/"screen_band.json").read_bytes())
    density = arb(base["density_per_quadrillion_floor"]) / 10**15
    seed_bits = 2*M+222
    assert seed_bits == 2*N_BITS+160
    beta = arb(1)/2 + arb(1)/2**29
    assert (1+arb(1)/2**30)**2/2 < beta
    eps = arb(1)/2**160
    budget = shared_perfect(base, density, beta+eps, beta-eps, beta**2+eps)
    assert budget["rounds"] == PERFECT_ROUNDS
    return dict(seed_bits=seed_bits, bytes_ceiling_all_rounds=((seed_bits+7)//8)*PERFECT_ROUNDS,
                campaign=budget, controls=sweep(), pair=distribution())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record on first run only")
    ctx.prec = 224
    start, cpu = perf_counter(), process_time()
    data = evaluate()
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(data, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == data
    print(data)
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")
