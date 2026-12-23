"""Bound all possible local-density gains from any subset of the determinant tests."""
import json
import sys

from flint import arb, ctx
from band import BOUND, D, HERE, M, check

PHI = 4*D
MAX_LENGTH = 221*D


def up(x):
    return int(x.ceil().unique_fmpz())


def common_bits(length):
    # For each pair, bound the squared absolute value of its determinant.
    z = arb(2).log()
    entries = 3*length+1
    log_norm = 10 + 4*arb(length+2).log()/z + 4*length*arb(3).log()/z
    return up(log_norm * (entries*(entries-1)//2))


def gain(bits, log2_cut, prime_count):
    # Montgomery-Vaughan Brun-Titchmarsh, partial summation and a bit-budget tail.
    log_b = (arb(BOUND)/M).log()
    log_t = (arb(2)**log2_cut / M).log()
    bulk = 2/log_t + 2*(log_t/log_b).log() - arb(PHI)*prime_count/BOUND
    tail = arb(PHI)*bits / (arb(2)**log2_cut * log2_cut)
    return ((bulk+tail) / (1-arb(PHI)/BOUND)).exp()


def model(gain_bound):
    probability = arb.const_euler().exp()*arb(BOUND).log()/(100_000_000*arb(10).log())
    median = up(-arb(2).log()/(1-probability).log())
    optimistic = up(-arb(2).log()/(1-probability*gain_bound).log())
    return dict(baseline_tests=median, optimistic_minimum_tests=optimistic,
                seconds_per_test_upper_millis=up(arb(365*86400*1000)/optimistic),
                required_squares_per_second=up(arb(332_192_807)*optimistic/(365*86400)))


def report():
    ctx.prec = 192
    verification = json.loads((HERE/"verify.json").read_bytes())
    old = json.loads((HERE.parent/"leading-sparse"/"result.json").read_bytes())["screen"]
    check(3**149 > 27*3**(4*36) and 3**149 <= 27*3**(4*37), "3-adic bound")
    check((149+2*36)*D == MAX_LENGTH and PHI == M//3, "parameter bound")
    check(old["bound"] == 1 << 36 and BOUND == 1 << 46, "sieve bounds")
    count = verification["count"] + old["trial_primes"]
    bits = common_bits(MAX_LENGTH)
    check(bits < 2**86, "size bound")
    upper = gain(bits, 105, count)
    check(upper < 13, "gain bound")
    beyond = gain(2**7000, 7020, count)
    check(beyond < 90_000, "arbitrary integer bound")
    return dict(max_length=MAX_LENGTH, product_log2_upper=bits, primes_through_cutoff=count,
                multiplier_upper_millionths=up(upper*10**6),
                multiplier_from_36_upper_millionths=up(upper*verification["gain_times_billion"][1]/1000),
                arbitrary_2_pow_7000_bits_upper=up(beyond), model=model(upper))


if __name__ == "__main__":
    result = report()
    path = HERE/"ceiling.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == result, "bound changed")
    print(result)
