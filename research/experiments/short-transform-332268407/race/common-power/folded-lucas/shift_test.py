"""A square-only jitter test and a conservative sequential screening budget."""

from fractions import Fraction
from itertools import accumulate
import json
import sys
from time import perf_counter

from flint import arb, ctx, fmpz

from all_pairs import negative
from cyclic_sign import distinct_primes
from quantum import HERE, M, SIEVE, lower_bound, model


def shifted_count(bits, length):
    """Count unequal pairs exactly in O(n) steps, including shifts across zero."""
    n = len(bits)
    first = (n+1-length)//2
    sums = [0] + list(accumulate(bits + bits))
    total = 0
    for t, value in enumerate(bits):
        count = sums[t+first+length] - sums[t+first]
        total += length-count if value else count
    if n <= 1279:
        direct = sum(value != bits[(t+s) % n] for t, value in enumerate(bits)
                     for s in range(first, first+length))
        assert total == direct
    return total


def controls(n):
    # The first feature is a known, expensive positive control. All receive only z.
    length = (n+1)//32
    assert length % 2 == 0 and n % 8 == 7
    columns = {name: bytearray() for name in
               ("root", "one_less_squaring", "input", "square", "jacobi", "inverse")}
    modulus = fmpz(n)
    for t in range(n):
        z = t*t % n
        half = pow(z, (n+1)//8, n)
        root = half*half % n
        columns["root"].append(negative(root, n) ^ negative(2*root, n))
        columns["one_less_squaring"].append(negative(half, n) ^ negative(2*half, n))
        columns["input"].append(negative(z, n))
        columns["square"].append(negative(z*z, n))
        columns["jacobi"].append(fmpz(z+1).jacobi(modulus) < 0)
        try:
            inv = pow(z, -1, n)
        except ValueError:
            inv = 0
        columns["inverse"].append(negative(inv, n))
    hits = {name: shifted_count(bits, length) for name, bits in columns.items()}
    original = sum(negative(t, n) == bit for t, bit in enumerate(columns["root"]))
    factors = distinct_primes(n)
    prime = factors == [n]
    if prime:
        target = [negative(t, n) ^ negative(2*t, n) for t in range(n)]
        assert columns["root"] == bytearray(target)
        assert abs(2*original-n) == 1
        assert hits["root"]*20 >= 19*n*length
    else:
        assert len(factors) >= 2
        a = factors[0]
        b = n//a
        assert a*b == n and b % a and b > a
        h = (1-2*b*pow(b, -1, a)) % n
        assert all(max(min(k, n-k), min(k*h % n, -k*h % n))*2 >= a
                   for k in range(1, n))
        assert all(4*hit*a <= 3*n*length*a+n*n for hit in hits.values())
    return dict(n=n, prime=prime, shifts=length, pairs=n*length, root_agrees=original,
                passes=hits)


def exact_walk(rounds, lo, hi, p):
    """Count every outcome path at reduced scale, merging only identical live scores."""
    live = {0: Fraction(1)}
    accepted = rejected = mean = Fraction(0)
    for _ in range(rounds):
        next_live = {}
        for score, mass in live.items():
            mean += mass
            if score+1 >= hi:
                accepted += mass*p
            else:
                next_live[score+1] = next_live.get(score+1, 0)+mass*p
            if score-7 <= -lo:
                rejected += mass*(1-p)
            else:
                next_live[score-7] = next_live.get(score-7, 0)+mass*(1-p)
        live = next_live
    timeout = sum(live.values())
    assert accepted + rejected + timeout == 1
    r = Fraction(6, 5)
    if p <= Fraction(752, 1000):
        assert accepted <= r**-hi
        assert mean <= (lo+6)/(7-8*p)
    if p >= Fraction(95, 100):
        assert rejected <= r**-lo
        assert timeout <= r**hi * (p/r+(1-p)*r**7)**rounds
    return dict(p=str(p), accept_ppm=int(accepted*10**6), timeout_ppm=int(timeout*10**6),
                reject_ppm=int(rejected*10**6), mean_millipairs=int(mean*1000))


def as_ball(f):
    return arb(f.numerator)/f.denominator


def budget():
    source = json.loads((HERE/"stream_signs.json").read_bytes())["result"]["model"]
    density = model()["density_per_quadrillion_lower"]
    assert SIEVE["trial_limit"] == 1 << 27 and M == 332192808
    count, cap = 7_000_000, 125_000_000
    assert count <= SIEVE["survivors"]
    width = M+31
    low, high, rounds = 10, 487, 4096
    delta = Fraction(1, 1 << 159)
    comp = Fraction(752, 1000)
    prime = Fraction(95, 100)-delta
    assert Fraction(385, 512)+delta < comp
    r = Fraction(6, 5)
    assert comp*r + (1-comp)/r**7 < 1
    assert prime/r + (1-prime)*r**7 < Fraction(971, 1000)
    error = count*r**-high
    timeout = r**high * Fraction(971, 1000)**rounds
    assert error < Fraction(1, 1 << 105) and timeout < Fraction(1, 10**12)
    mean = (low+6)/(7-8*comp)
    total_mean = count*mean+rounds
    assert total_mean < cap
    overrun = rounds*count*mean/(cap-total_mean)**2
    hit = 1-(1-arb(density)/10**15)**count
    keep = 1-as_ball(r**-low+timeout)
    success = hit*keep-as_ball(error+overrun)
    assert success > arb("0.53")
    # A degree 2^4,000,000 polynomial of z=t² becomes degree at most 2^4,000,001.
    exponent = 4_000_000
    intervals, symbols = 2_700_000, 160_000_000
    half_bits = (width-1)//2
    assert 2*(1+width) < 1 << 30
    # An interval membership indicator has l1 norm <= 2+ln(n) < 2^29.
    assert 2+width < 1 << 29
    interval_loss = half_bits - (60*intervals + exponent+1)
    symbol_loss = half_bits - (symbols + exponent+2 + symbols.bit_length()+2)
    assert min(interval_loss, symbol_loss) > 90_000
    return dict(candidates=count, round_limit=rounds, reject_at=-low, accept_at=high,
                composite_pass_cap=str(comp), dyadic_upper="385/512", uniform_prime_min="19/20",
                any_false_pass_exponent=-105, prime_timeout_exponent_decimal=-12,
                prime_retention_ppb_floor=lower_bound(keep, 10**9),
                mean_millipairs_ceiling=-lower_bound(-as_ball(mean), 1000),
                pair_cap=cap, overrun_ppb_ceiling=-lower_bound(-as_ball(overrun), 10**9),
                modeled_hit_ppb_floor=lower_bound(hit, 10**9),
                modeled_success_ppb_floor=lower_bound(success, 10**9),
                microseconds_per_pair_floor=source["screening_seconds"]*10**6//cap,
                degree_exponent=exponent, interval_queries=intervals, symbol_queries=symbols,
                interval_error_exponent=-interval_loss, symbol_error_exponent=-symbol_loss)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the initial calculation only")
    ctx.prec = 192
    start = perf_counter()
    inputs = [1279, 5119, 13567, 20479, 21247, 35839, 27263, 60031]
    examples = [controls(n) for n in inputs]
    assert [row["n"] for row in examples if row["prime"]] == inputs[:6]
    walks = [exact_walk(256, 10, 48, Fraction(p, 1000)) for p in (500, 752, 950, 990)]
    result = dict(examples=examples, reduced_walks=walks, budget=budget())
    elapsed = perf_counter()-start
    path = HERE/"shift_test.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result["budget"])
    print(walks)
    print(sum(row["pairs"] for row in examples), "pairs per predictor", round(elapsed, 4), "seconds")
    for row in examples:
        print(row["n"], {name: round(hits/row["pairs"], 5) for name, hits in row["passes"].items()})


if __name__ == "__main__":
    main()
