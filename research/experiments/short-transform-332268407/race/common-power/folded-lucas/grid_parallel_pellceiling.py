"""Enclose conditional trial-division gains for the fixed ternary grid."""

from math import prod

from flint import arb, ctx

from grid_strip_holdout import small_primes

S = 332_192_932
X = 1 << 18
Y = 1 << 33
YEAR = 365 * 86_400
EXTRA = 1 << 73


def reciprocal_bound(modulus, cutoff):
    """Upper bound per class before subtracting the exact lower endpoint π(X)/X."""
    a = (arb(X) / modulus).log()
    b = (arb(Y) / modulus).log()
    early = (1 / b + (b / a).log()) / 2
    y, z = arb(Y).log(), arb(cutoff).log()
    error = (1 / y - 1 / z + 1 / y**2 + 1 / z**2) / 840
    return early + (z / y).log() / 4 + error


def lift(primes, modulus, cutoff, extra):
    """Each residue class is weighted by its maximum number of forbidden units."""
    classes = {1: 4} if modulus == 8 else {1: 4, 7: 2}
    lower = sum(classes.get(p % modulus, 0) for p in primes)
    assert lower == {8: 22_876, 12: 34_348}[modulus]
    log_gain = sum(classes.values()) * reciprocal_bound(modulus, cutoff) - arb(lower) / X
    return (log_gain + arb(21) / X + arb(4 * extra) / (cutoff - 5)).exp()


def main():
    ctx.prec = 160
    assert S % 4 == 0 and X > 105 and Y > 8_000_000_000
    primes = tuple(small_primes(X))
    boost = prod(arb(p) / (p - 1) for p in primes)
    assert len(primes) == 23_000
    assert arb("22.22433000990") < boost < arb("22.22433000991")
    initial = boost / (S * arb(2).log())
    print("Uniform screen multiplier and per-label upper bound", boost, initial)

    # 27.401922131 seconds for 4096 Mersenne steps, then a separate write-only scenario.
    timed = YEAR * 4096 * 10**9 // (S * 27_401_922_131)
    writes = YEAR * 8 * 320 * 10**9 // S**2
    assert (timed, writes) == (14, 731)
    assert 260 * 10**12 * YEAR < EXTRA
    print("Test budgets", timed, writes)
    print("Ordinary 80-bit approximation per test", arb.const_euler().exp() * 80 / S)

    for bits, extra in ((80, EXTRA), (256, 0)):
        quartic, odd = (lift(primes, m, 1 << bits, extra) for m in (8, 12))
        assert quartic < odd
        rate = initial * odd
        assert 0 < rate < 1
        minimum = int((1 / (2 * rate)).ceil().unique_fmpz())
        print("Cutoff bits, quartic and odd gain bounds", bits, quartic, odd)
        print("Per-label bound and minimum tests for 50%", rate, minimum)
        print("Percent upper bounds for the two budgets", 100 * timed * rate, 100 * writes * rate)
        if bits == 80:
            assert minimum == 154_008 and odd < arb("33.637")
            assert 100 * timed * rate < arb("0.004546")
            assert 100 * writes * rate < arb("0.23733")
        else:
            assert minimum == 27_756 and odd < arb("186.641")
            assert 100 * timed * rate < arb("0.02523")
            assert 100 * writes * rate < arb("1.31685")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
