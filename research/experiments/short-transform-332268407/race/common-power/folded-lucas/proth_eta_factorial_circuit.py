"""Price the explicit scalar schedules in Zhang's two factorial-multiple papers."""

from math import isqrt, lcm, prod

from flint import arb, ctx

from proth_eta_gates import COST, N
from proth_eta_harmonic import LAST, exact_blocks


FIRST = 31
END = LAST+2


def prime_powers(bound, limit):
    """Yield each prime through bound at its maximal power through limit."""
    sieve = bytearray([1])*(bound+1)
    for p in range(2, isqrt(bound)+1):
        if sieve[p]:
            sieve[p*p::p] = bytes((bound-p*p)//p+1)
    for p in range(2, min(limit, bound)+1):
        if sieve[p]:
            power = p
            while power*p <= limit:
                power *= p
            yield power


def successor(b):
    h = arb(2).log()
    a = (2*b+4)*h
    s = (a*a.log()).sqrt()
    upper_log = s+(-s).exp()
    assert s.exp() > 599 and a > upper_log
    length = (a-upper_log)*s.exp()/(h*upper_log)
    inverse_probability = 192000*a**4*(4*s).exp()
    universal = inverse_probability*(b*h+1)
    single = inverse_probability*80*h
    return s.exp(), length, universal, single


def early_scalar(b):
    smooth, lower, _, _ = successor(b)
    bound = int(smooth.ceil().unique_fmpz())
    mass = arb(0)
    count = 0
    for power in prime_powers(bound, 1 << (2*b+4)):
        mass += arb(power).log()
        count += 1
    bits = mass/arb(2).log()
    assert bits > lower
    print("Depth, smooth cutoff, prime count, log2 scalar", b, bound, count, float(bits))
    return bound, count, bits


def main():
    ctx.prec = 160
    blocks = list(exact_blocks(FIRST, LAST))
    a, gap, count = blocks[-1]
    assert a+gap*count == END and END == 166_096_420
    calls = sum(row[2] for row in blocks)
    assert N*calls < 2**46
    h = arb(2).log()
    largest = (2*END+4)*h
    assert (2*FIRST+4)*h > arb(1).exp()
    assert 10**9*largest.log() > largest
    print("First paper minimum ratio cubed", float(10**9*largest.log()/largest))
    for limit in range(2, 201):
        assert prod(prime_powers(limit+3, limit)) == lcm(*range(1, limit+1))

    # Bertrand's postulate supplies a prime in (2^1399,2^1400).
    x_log_lower = 2797*h
    assert h+4*(x_log_lower*x_log_lower.log()).sqrt() > 700*h
    assert (END*h+2)/(80*h) < 2_076_206
    old_bound, old_count, old = early_scalar(31)
    bound, count, new = early_scalar(34)
    assert (old_bound, old_count, bound, count) == (554032, 45630, 1166292, 90502)
    assert new.ceil().unique_fmpz() == 5_460_844
    assert (new-old).ceil().unique_fmpz() == 2_914_873
    print("90 ms in ns per group addition, seconds at one projected gate per addition",
          90_000_000/5_460_844, float(5_460_844*COST))

    print("Depth, floor log2 of smooth cutoff before rounding, scalar length bound,",
          "universal and single-factor sample formulas before rounding")
    for b in (34, 48, 196, 1400, 10_037_461, 67_108_864, LAST, END):
        values = successor(b)
        print(b, *(int((v.log()/h).floor().unique_fmpz()) for v in values))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
