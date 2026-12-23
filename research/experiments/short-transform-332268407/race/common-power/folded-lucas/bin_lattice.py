"""Continued-fraction records, short lattice guesses and shifted root moments."""

from collections import Counter
from fractions import Fraction
import json
from math import cos, gcd, isqrt, pi, sin
from pathlib import Path
import sys
from time import perf_counter, process_time

from rational_roots import convergents


HERE = Path(__file__).resolve().parent


def nearest_root(n):
    root = isqrt(n)
    return root+int(n > root*(root+1))


def records(p, scale):
    """Test a rounded guess on every convergent except the exact endpoint."""
    assert p % 4 == 3 and all(p % d for d in range(2, isqrt(p)+1))
    # Keep one representative of each pair t,-t.
    inputs = {(scale*t)**2 % p: t for t in range(1, (p+1)//2)}
    assert len(inputs) == (p-1)//2
    actual = set()
    correct = safe = safe_correct = exact = 0
    for z, t in inputs.items():
        for numerator, q in convergents(z, p):
            r = q*z-p*numerator
            if r == 0:
                continue
            assert q*abs(r) < p and gcd(q, r) == 1
            assert (q, r) not in actual
            actual.add((q, r))
            u, v = nearest_root(abs(r)), nearest_root(q)
            prediction = u*pow(scale*v, -1, p) % p
            hit = 100*abs(t-min(prediction, p-prediction)) <= p
            correct += hit
            if 2*q*abs(r) < p:
                safe += 1
                safe_correct += hit
            if u*u == abs(r) and v*v == q:
                assert r > 0 and prediction in (t, p-t)
                exact += 1

    # Independent enumeration of all primitive positive pairs and both signs.
    inner = outer = 0
    for q in range(1, p):
        inv = pow(q, -1, p)
        for w in range(1, (p-1)//q+1):
            if gcd(q, w) > 1:
                continue
            positive = w*inv % p in inputs
            assert positive != (-w*inv % p in inputs)
            r = w if positive else -w
            outer += 1
            if 2*q*w < p:
                assert (q, r) in actual
                inner += 1
    assert safe == inner and inner <= len(actual) <= outer
    return dict(p=p, multiplier=scale**2, all_records=2*len(actual),
                correct=2*correct, exact=2*exact, inner_records=2*safe,
                inner_correct=2*safe_correct, outer_records=2*outer)


def moment_check(p, shifts, reciprocal):
    """Count fourth moments by zero-sum quadruples, with and without scaling."""
    roots = [[] for _ in range(p)]
    for t in range(p):
        if reciprocal and t == 0:
            continue
        x = pow(t, -2, p) if reciprocal else t*t % p
        roots[x].append(t)

    def total(betas):
        answer = 0
        for alpha in range(p):
            for beta in betas:
                values = [t for h in range(1, shifts+1)
                          for t in roots[(alpha+beta*h) % p]]
                pairs = Counter((u+v) % p for u in values for v in values)
                zero = sum(count*pairs[-k % p] for k, count in pairs.items())
                # Sum every nontrivial additive character by orthogonality.
                answer += p*zero-len(values)**4
        return answer

    direct = total(range(1, p))
    scaled = total((1, p-1))
    assert p % 4 == 3 and 2*direct == (p-1)*scaled and scaled % 2 == 0
    phases = [complex(cos(2*pi*t/p), sin(2*pi*t/p)) for t in range(p)]
    trace = [sum(phases[t] for t in options) for options in roots]
    numerical = sum(abs(sum(trace[(a+b*h) % p] for h in range(1, shifts+1)))**4
                    for a in range(p) for b in range(1, p))
    assert abs(numerical-scaled//2) < 1e-7
    return dict(p=p, reciprocal=reciprocal, shifts=shifts,
                unnormalized_fourth_moment=scaled//2)


def multiplicity_check(p, shifts):
    """Verify the second moment of the weights in each short-coordinate range."""
    limit = isqrt(p-1)
    results = []
    for j in range(limit.bit_length()):
        start = 2**j
        weights = Counter()
        for v in range(start, min(2*start, limit+1)):
            inv = pow(v, -1, p)
            for w in range(v, (p-1)//v+1):
                for offset in range(1, shifts+1):
                    weights[w*inv % p, offset*inv % p] += 1
        second = sum(count*count for count in weights.values())
        assert sum(weights.values()) <= 2*p*shifts
        assert second <= 20*p*shifts*(1+p.bit_length())
        results.append(second)
    return dict(p=p, shifts=shifts, second_moments=results)


def bounds():
    data = json.loads((HERE/"sieve.json").read_bytes())
    assert 2**30 < data["k0"] < data["k0"]+data["stride"]*data["count"] < 2**31
    bits = data["m"]+31
    assert bits == 332_192_839 and bits < 2**29
    shift_bits = 8_000_000
    assert 64*shift_bits > bits
    # Pairings cost 128^64 and the product of 128 traces costs 2^128.
    assert 7*64+128 < 600 and 3*128+10 < 600
    # Dyadic Holder bound divided by p, including the averaging denominator.
    saving = (shift_bits-35-600)//128-1
    assert saving >= 62_490
    boundary = (bits-1)//4-2*shift_bits-1010
    assert boundary > 67_000_000
    assert min(saving, boundary)-1000-29-2-30 > 60_000
    # Four signs and orientations, two roots, Fourier l1 sum, divisor tail.
    assert 1000-2-1-30-29 > 900
    # Near-square count for E <= p^(1/5).
    assert (18*9)**2*2 < 2**18
    assert (bits-1)//10-38 > 33_219_000
    # Bound log(2) by truncating 2*atanh(1/3) with a geometric tail.
    lower = sum(Fraction(2, i*3**i) for i in range(1, 18, 2))
    upper = lower+Fraction(3, 19*3**19)
    assert (bits-2)*lower > 200_000_000 and upper < Fraction(693148, 10**6)
    margin = Fraction(1, 2**800)
    dyadic = Fraction(2, 25)*(upper+Fraction(1, 2**20))+margin
    ratio = Fraction(2*(200_000_000+14), 200_000_000-15)
    assert dyadic < Fraction(5546, 100_000)
    assert ratio/25+margin < Fraction(80001, 10**6)
    return dict(modulus_bits=bits, shift_bits=shift_bits, moment=128,
                aggregate_error_power_of_two=-900, fixed_scale_upper_ppm=55460,
                all_records_upper_ppm=80001, square_tolerance_exponent="1/5",
                near_square_probability_power_of_two=-33_219_000)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    start, cpu = perf_counter(), process_time()
    result = dict(records=[records(p, s) for p in (127, 383, 1279, 5119) for s in (1, 2)],
                  moments=[moment_check(p, 4, r) for p in (19, 23, 31) for r in (False, True)],
                  multiplicities=[multiplicity_check(p, 3) for p in (31, 127, 383)],
                  bounds=bounds())
    path = HERE/"bin_lattice.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print({k: sum(r[k] for r in result["records"])
           for k in ("all_records", "correct", "exact", "inner_records", "inner_correct")})
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
