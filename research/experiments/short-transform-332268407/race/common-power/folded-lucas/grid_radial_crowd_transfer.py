"""Test the shared-span mirrors beyond the viewer and check the actual Proth mask."""
from bisect import bisect_right
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from math import gcd, lcm
from pathlib import Path
from struct import iter_unpack, pack

from flint import ctx, fmpz

from grid_radial_box_model import COUNT, EXPONENT, STOP, ELIGIBLE as BEFORE, remaining_mask as previous
from grid_radial_common import WHEEL
from grid_radial_crowd import SEED
from grid_strip_holdout import small_primes
from proth_eta_artin import clear

PAIR_FILE = Path(__file__).with_suffix(".pairs")
HIGH = 8*STOP
LARGER = lcm(*range(1, 101))
ELIGIBLE = 4_788_525
EXAMPLE = (55_775_744, 22_527_113_071)
PAIR_HASH = "9e46817e61f6480a7a0f865bda7e12e6a8de13410b94867df0f821a296e95a05"
MASK_HASH = "346a2e4fd5b45c663e603dd1f5e0cfb751a995f23d972455bc4e5daaeb92aa1a"


def distances(span, high):
    """Meet in the middle instead of walking the entire divisor lattice."""
    left, right = [1], [1]
    for p, e in fmpz(span).factor():
        side = left if len(left) < len(right) else right
        powers = [int(p)**j for j in range(e+1)]
        side[:] = [a*b for a in side for b in powers if a*b < high]
    right.sort()
    ds = []
    for a in left:
        lo = bisect_right(right, (STOP-1)//a)
        hi = bisect_right(right, (high-1)//a)
        ds.extend(a*b for b in right[lo:hi])
    ds.sort()
    assert all(x < y for x, y in zip(ds, ds[1:]))
    assert span % SEED == 0
    return ds


def compare(values):
    both = [(d, WHEEL//d) for d in values if d%2 == 0 and (WHEEL//d)%2 == 0]
    rows = [(d+1, fmpz(d+1).is_prime(), fmpz(e+1).is_prime()) for d, e in both]
    print("Distances, two odd labels", len(values), len(rows))
    for bound in (2, 31, 251, 4096):
        wheel = int(fmpz.primorial_ui(bound))
        passed = [row for row in rows if gcd(row[0], wheel) == 1]
        # Using the other pixel as a predictor after requiring the target to survive.
        targets = sum(a for _, a, _ in passed)
        picks = sum(b for _, _, b in passed)
        hits = sum(a*b for _, a, b in passed)
        assert targets == sum(a for _, a, _ in rows)
        print("Limit, survivors, primes, partners, pairs, relative rate", bound, len(passed),
              targets, picks, hits, round(hits*len(passed)/(targets*picks), 6))
    return len(both), len(passed), targets, picks, hits


def matches(span, distances, mask):
    """Extract a divisor without constructing the hundred-million-digit label."""
    count = 0
    strikes = 0
    paired = []
    result = []
    for d in distances:
        q = d+1
        if not fmpz(q).is_prime():
            continue
        count += 1
        h = q-pow(2, -EXPONENT, q)
        if h >= 3*COUNT or h%3 != 2:
            continue
        strikes += 1
        t = h//3
        if mask[t//8] & (1 << (t%8)):
            result.append((t, q))
            if fmpz(1+span//d).is_prime():
                paired.append((t, q, 1+span//d))
    print("All primes, strikes, new factors, matched", count, strikes, len(result), paired)
    return result


def prior():
    with redirect_stdout(StringIO()):
        return previous()


def verify(mask, data):
    if sha256(data).hexdigest() != PAIR_HASH:
        raise ValueError("Unexpected list of shared-span divisors")
    rows = list(iter_unpack("<IQ", data))
    last = STOP
    for t, q in rows:
        assert last < q <= 2*STOP and LARGER%(q-1) == 0 and fmpz(q).is_prime()
        assert t < COUNT and mask[t//8] & (1 << (t%8))
        assert (1+(2+3*t)*pow(2, EXPONENT, q))%q == 0
        last = q
    after = clear(mask, rows)
    count = int.from_bytes(after, "little").bit_count()
    print("Rows", rows[:6], "Remaining", count)
    print("Pair and mask hashes", sha256(data).hexdigest(), sha256(after).hexdigest())
    if sha256(after).hexdigest() != MASK_HASH:
        raise ValueError("Unexpected mask after shared-span divisors")
    assert count == BEFORE-len(set(t for t, _ in rows)) == ELIGIBLE
    return after


def remaining_mask():
    return verify(prior(), PAIR_FILE.read_bytes())


def paired_certificate():
    """Certify both primes by an order of n-1, then divide the full-size integer."""
    t, q = EXAMPLE
    partner = 1+LARGER//(q-1)
    assert (q-1)*(partner-1) == LARGER
    for n in (q, partner):
        assert pow(11, n-1, n) == 1
        rest = n-1
        for p in small_primes(100):
            if rest%p:
                continue
            assert gcd(pow(11, (n-1)//p, n)-1, n) == 1
            while rest%p == 0:
                rest //= p
        assert rest == 1
    value = 1+(fmpz(2+3*t) << EXPONENT)
    assert value.bit_length() == 332_192_835 and value%q == 0
    residue = pow(2, EXPONENT, q)
    assert residue == 4_046_542_084 and 1+(2+3*t)*residue == 30_056_967*q
    print("Certified matched primes", q, partner, "Proth multiplier", 2+3*t)


def main():
    ds = distances(WHEEL, HIGH)
    totals = [compare([d for d in ds if STOP*2**i < d+1 <= STOP*2**(i+1)])
              for i in range(3)]
    assert tuple(map(sum, zip(*totals))) == (339461, 84710, 50571, 10055, 5987)
    mask = prior()
    assert not matches(WHEEL, ds, mask)
    extended = distances(LARGER, 2*STOP)
    assert LARGER%WHEEL == 0
    print("Extended span and distances", LARGER, len(extended))
    results = matches(LARGER, extended, mask)
    assert EXAMPLE in results
    paired_certificate()
    data = b"".join(pack("<IQ", t, q) for t, q in results)
    verify(mask, data)
    if PAIR_FILE.exists():
        assert PAIR_FILE.read_bytes() == data
    else:
        PAIR_FILE.write_bytes(data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    main()
