"""Exact column gcd and an exhaustive sieve of short recurring periods."""
from math import prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import gcd, mpz, powmod

from grid_affine_word_orbits import screened
from grid_affine_word_shifts import COUNT, EXTENDED, SIZE, STEP


def column_gcd(rows):
    by_odd = {b//(b & -b): b for b in rows}
    numerator = (493, 31, 31, 31, 1001, 1015, 1015)
    denominator = (7, 7, 899, 899, 899, 455, 935)
    assert prod(by_odd[u] for u in numerator) == 2*prod(by_odd[u] for u in denominator)
    assert 899 == 29*31 and 1015 == 7*5*29
    common = gcd((mpz(1) << SIZE)-1, mpz(5)**SIZE-1)
    bound = [int(common)]
    for left, right in ((29, 1), (31, 7), (935, 7)):
        common = gcd(common, powmod(left, SIZE, common)-powmod(right, SIZE, common))
        bound.append(int(common))
    assert common == 3*257*65537
    for p in (3, 257, 65537):
        assert fmpz(p).is_prime()
        assert all(pow(b, SIZE, p) == 1 for b in rows)
        assert pow(2, STEP, p) == (p-1 if p == 65537 else 1)
    print("Successive bounds on the column gcd", bound)
    print("Exact common divisors for even and odd columns", 1, 65537)


def recurring(rows, limit):
    """Find every prime above the cutoff occurring with k-period at most 2*limit."""
    cyclotomic = {}
    classes = {}
    for t in range(1, limit+1):
        value = (mpz(1) << (2*STEP*t))-1
        for d in range(1, t):
            if t % d == 0:
                value, rem = divmod(value, cyclotomic[d])
                assert rem == 0
        cyclotomic[t] = value
        for b in rows:
            u = b//(b & -b)
            candidate = gcd(value, powmod(u, SIZE*t, value)-(-1)**t)
            if candidate <= EXTENDED:
                continue
            residue = powmod(b, SIZE, candidate)
            for j in range(1, t+1):
                residue = (residue << (2*STEP)) % candidate
                p = int(gcd(residue+1, candidate))
                if p <= EXTENDED:
                    continue
                if not fmpz(p).is_prime():
                    # Any prime cofactor of an even-column label exceeds 384.
                    assert p < 385*EXTENDED
                    continue
                assert pow(2, 2*STEP*t, p) == 1
                assert all(pow(2, 2*STEP*i, p) != 1 for i in range(1, t))
                classes.setdefault(p, []).append((b, 2*j, 2*t))
    return classes


def count(rows, flags, classes):
    """Check the classes directly and apply them to the original survivor mask."""
    assert int(flags.sum()) == 8_924_558
    print("Prime, k-period, rows, raw hits, additional removals, first live cell")
    for p, patterns in sorted(classes.items()):
        period = patterns[0][2]
        direct = []
        for b in rows:
            coefficient = pow(b, SIZE, p)
            for k in range(2, period+1, 2):
                if (1+coefficient*pow(2, STEP*k, p)) % p == 0:
                    direct.append((b, k, period))
        assert direct == patterns
        raw = removed = 0
        first = None
        for b, k, stride in patterns:
            active = flags[rows.index(b), k-1::stride]
            hits = int(active.sum())
            raw += len(active)
            removed += hits
            if hits and first is None:
                first = (b, k+int(active.argmax())*stride)
            if (b, p) == (917504, 12451841):
                assert (k, len(active), hits, first) == (176, 863, 496, (917504, 1392))
            active[:] = False
        print(p, period, len(patterns), raw, removed, first)
    assert int(flags.sum()) == 8_915_319
    assert (1+pow(1009664, SIZE, 769)*pow(2, STEP*84, 769)) % 769 == 0
    assert pow(2, STEP*408, 769) == 1
    print("Columns and surviving cells", COUNT, int(flags.sum()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 192
    bases, original = screened()
    column_gcd(bases)
    start = process_time()
    found = recurring(bases, 304)
    print("Period sieve CPU seconds", round(process_time()-start, 4))
    count(bases, original, found)
