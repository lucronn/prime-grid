"""Short-period divisors of the Eisenstein grid beyond the saved screen."""
from hashlib import sha256
from math import exp, expm1, log, log1p, prod
from time import process_time

from flint import ctx, fmpz

import grid_eisenstein_bias as bias
import grid_eisenstein_slice as grid

CUTOFF = max(bias.COUNTS)
TRIAL_LIMIT = 119_999
PERIOD = grid.WIDTH-1
DIGESTS = {
    8192: "afbfdbf958bfcc50da91bf0dcaa6228edf6fbfd0a64891c9fc71360876988038",
    PERIOD: "3c8098ee269f5f3aa686b79215aff58ba9707335e9d716c26e2d643ad3197106",
}


def direct_scan():
    """Check the first 1,024 powers for each trial prime in the chosen range."""
    strikes = []
    for q in grid.prime_range(CUTOFF+1, TRIAL_LIMIT):
        if q % 3 == 2:
            continue
        value, target, c = 1, (q-1)//3, None
        for h in range(1, 1025):
            value = value*4 % q
            if value == target:
                c = h
            if value == 1:
                if c is not None:
                    strikes.append((h, q, c))
                break
    return sorted(strikes)


def common_divisors():
    """Enumerate all transferable strike classes with period at most PERIOD."""
    a, b = fmpz(1), fmpz(1)
    strikes = []
    largest = 0
    for h in range(1, PERIOD+1):
        a *= 4
        b *= -3
        common = (a-1).gcd(b-1)
        largest = max(largest, common.bit_length())
        if common <= CUTOFF:
            continue
        factors = common.factor()
        assert prod(q**e for q, e in factors) == common
        assert all(q.is_prime() for q, _ in factors)
        for divisor, _ in factors:
            q = int(divisor)
            if q <= CUTOFF or (q-1) % h:
                continue
            value, c = 1, None
            for j in range(1, h+1):
                value = 4*value % q
                if (3*value+1) % q == 0:
                    c = j
                if value == 1:
                    break
            if j == h:
                assert value == 1 and c is not None
                strikes.append((h, q, c))
    assert len({q for _, q, _ in strikes}) == len(strikes)
    print("Classes, largest q, maximum gcd bits", len(strikes),
          max(q for _, q, _ in strikes), largest)
    return sorted(strikes)


def pattern(h):
    copies = (grid.WIDTH+h-1)//h
    return ((1 << (copies*h))-1)//((1 << h)-1)


def screen(rows, strikes, show=False):
    """Apply exact strike masks, additionally checking each row by direct powers."""
    entries = list(rows)
    for h, q, c in strikes:
        assert q < grid.P
        repeat = pattern(h)
        raw = new = 0
        for i, (p, bits) in enumerate(entries):
            first = (p*c-1) % h
            assert (1+pow(4, first+1, q)*pow(3, p, q)) % q == 0
            mask = repeat << first
            if show:
                raw += (rows[i][1] & mask).bit_count()
                new += (bits & mask).bit_count()
            entries[i] = (p, bits & ~mask)
        if show:
            print("h, q, c, struck, new", h, q, c, raw, new)
    return entries


def model(remaining, strikes):
    """Measure sensitivity if these deliberately selected primes were generic."""
    correction = prod(1-1/q for _, q, _ in strikes)
    reference = bias.COUNTS[CUTOFF]*correction
    survival = correction*prod(1-1/q for q in grid.prime_range(2, CUTOFF))
    low = 1/((grid.LAST*log(3)+grid.WIDTH*log(4)+log(2))*survival)
    high = 1/((grid.P*log(3)+log(4))*survival)
    v = low/(1-low)
    one_two = exp(remaining*log1p(-high))*(remaining*v+remaining*(remaining-1)//2*v*v)
    print("Survivors, generic baseline, ratio", remaining, reference, remaining/reference)
    print("Illustrative P(any) endpoints, P(1 or 2) lower expression",
          -expm1(remaining*log1p(-low)), -expm1(remaining*log1p(-high)), one_two)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the divisor checks")
    ctx.threads = 1
    start = process_time()
    first = direct_scan()
    assert first == [(600, 55201, 358), (685, 119191, 74), (778, 51349, 403)]
    all_strikes = common_divisors()
    assert len(all_strikes) == 591 and max(q for _, q, _ in all_strikes) == 40_627_777
    assert [s for s in all_strikes if s[0] <= 1024 and s[1] <= TRIAL_LIMIT] == first
    original = list(bias.rows())
    redundant = 0
    for h, _, c in all_strikes:
        repeat = pattern(h)
        if not any(bits & (repeat << ((p*c-1) % h)) for p, bits in original):
            redundant += 1
    print("Classes fully covered by the initial sieve", redundant)
    assert redundant == 138
    selected = screen(original, first, show=True)
    count = sum(bits.bit_count() for _, bits in selected)
    assert count == 12_492_743
    model(count, first)
    extra = [s for s in all_strikes if s not in first]
    stages = ((1024, 12_450_506), (4096, 12_275_113), (8192, 11_957_694), (PERIOD, 11_554_713))
    for limit, expected in stages:
        group = [s for s in extra if s[0] <= limit]
        selected = screen(selected, group)
        extra = [s for s in extra if s[0] > limit]
        count = sum(bits.bit_count() for _, bits in selected)
        assert count == expected
        print("Period cap, added classes, remaining", limit, len(group), count)
        if limit in DIGESTS:
            packed = b"".join(bits.to_bytes(bias.ROW_BYTES, "little") for _, bits in selected)
            assert sha256(packed).hexdigest() == DIGESTS[limit]
            print("Verified remaining mask", DIGESTS[limit])
    assert not extra
    model(count, all_strikes)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    main()
