"""Exact checks of the CRT shift bound and missing-bit sign rules on small grids."""

from fractions import Fraction
from itertools import accumulate, combinations
import json
import sys
from time import perf_counter

from shift_test import HERE, M, SIEVE, negative, shifted_count


def window(values, start, length):
    n = len(values)
    totals = [0] + list(accumulate(values + values))
    return [totals[i+length]-totals[i] for i in ((t+start) % n for t in range(n))]


def check_smoothing(a, b, length, bits, explicit=False):
    """Compute n times the conditional mean by two sliding sums and directly."""
    n = a*b
    assert len(bits) == n and length % 2 == 0
    signs = [1-2*bit for bit in bits]
    smooth = window(window(signs, -(a//2), a), -(b//2), b)
    if explicit:
        half = (n+1)//2
        for x in range(n):
            total = 0
            for y in range(n):
                q = (x+y)*half % n
                r = (x-y)*half % n
                i = (q+b//2)//b
                j = (r+a//2)//a
                assert signs[(i*b+j*a) % n] == signs[(i*b-j*a) % n]
                total += signs[(i*b+j*a) % n]
            assert total == smooth[x]

    near = window(smooth, (n+1-length)//2, length)
    scale = n**3*length
    product = sum(x*y for x, y in zip(smooth, near))
    norm = length*sum(x*x for x in smooth)
    assert -2*product <= norm-product
    assert 3*(norm-product) <= 2*scale
    smoothed = Fraction(scale-product, 2*scale)
    hits = shifted_count(bits, length)
    raw = Fraction(hits, n*length)
    allowance = Fraction(a+b, 3*length)
    assert abs(raw-smoothed) <= allowance
    assert raw <= Fraction(2, 3)+allowance
    return dict(n=n, pairs=n*length, hits=hits, smoothed=str(smoothed))


def small_orbits():
    n = 15
    keys = sorted({t*t % n for t in range(n)})
    for table in range(1 << len(keys)):
        sign = {key: (table >> j) & 1 for j, key in enumerate(keys)}
        bits = bytearray(sign[t*t % n] for t in range(n))
        for length in range(2, n, 2):
            check_smoothing(3, 5, length, bits, explicit=True)
    return (1 << len(keys))*(n//2)


def crt_example(a, b):
    """A sharpness control using a known semiprime split."""
    n = a*b
    length = (n+1)//32
    inv_b = pow(b, -1, a)
    inv_a = pow(a, -1, b)
    bits = bytearray()
    labels = {}
    for t in range(n):
        bit = negative(t*inv_b, a) ^ negative(t*inv_a, b)
        assert labels.setdefault(t*t % n, bit) == bit
        bits.append(bit)
    sample = check_smoothing(a, b, length, bits)
    correlation = 0
    start = (n+1-length)//2
    for s in range(start, start+length):
        i, j = s*inv_b % a, s*inv_a % b
        correlation += (a-4*min(i, a-i))*(b-4*min(j, b-j))
    assert n*length-2*sample["hits"] == correlation
    return sample


def vote(t, p):
    """Integer version of sign(v)+v with v = 1-4*distance to zero."""
    v = p-4*min(t, p-t)
    return v+p if v > 0 else v-p


def missing_inputs(sample):
    p = sample["n"]
    length = sample["shifts"]
    height = ((p+1) & -(p+1)).bit_length()-1
    squares = [t*t % p for t in range(p)]
    score = [0]*p
    for z in range(p):
        r = pow(z, (p+1)//4, p)
        if r*r % p == z:
            score[z] = vote(r, p)
    assert all(score[z] == vote(t, p) for t, z in enumerate(squares))
    row = dict(p=p, pairs=p*length)
    for s in (1, 2):
        counts = []
        for positions in combinations(range(height), s):
            mask = sum(1 << j for j in positions)
            # Square-only implementation. Zero scores correspond to nonsquares.
            totals = [0]*p
            for z, value in enumerate(score):
                totals[z & ~mask] += value
            # Independent preimage enumeration, using one root per square.
            direct = [0]*p
            for t in range((p+1)//2):
                direct[squares[t] & ~mask] += vote(t, p)
            assert totals == direct
            bits = bytearray(totals[z & ~mask] < 0 for z in squares)
            counts.append(shifted_count(bits, length))
        row[f"omit_{s}"] = dict(masks=len(counts), first=counts[0], minimum=min(counts),
                                maximum=max(counts), total=sum(counts))
    return row


def check_constants():
    assert M == 332192808 and SIEVE["trial_limit"] == 1 << 27
    width = M+31
    assert width+2 < 1 << 29
    assert (width-1)//2 > 160_000_000 + 4*100 + 6*29 + 64
    composite = Fraction(2, 3) + Fraction(1, 384) + Fraction(1, 1 << 100)
    assert composite < Fraction(67, 100)
    result = {}
    for count, coefficients in ((2, (1, 1)), (4, (21, 27, 3, -2))):
        denominator = 2 if count == 2 else 64
        norm = sum(Fraction(x*y, (i+j+1)*denominator**2)
                   for i, x in enumerate(coefficients) for j, y in enumerate(coefficients))
        cap = Fraction(4, 3*count)*(1-Fraction(1, 2**(3*count//2)))
        assert norm <= cap
        assert norm == (Fraction(7, 12) if count == 2 else Fraction(90389, 286720))
        result[count] = dict(profile_norm_squared=str(norm), nominal_pass=str((1+norm)/2),
                             limiting_ceiling=str((1+cap)/2))
    assert Fraction(19, 24)-Fraction(1, 1 << 19) > Fraction(7916, 10000)
    assert Fraction(85, 128)+Fraction(1, 1 << 70) < Fraction(2, 3)
    return {str(count): entry for count, entry in result.items()}


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first calculation only")
    start = perf_counter()
    examples = json.loads((HERE/"shift_test.json").read_bytes())["result"]["examples"]
    result = dict(constants=check_constants(), all_tables_and_windows=small_orbits(),
                  composites=[crt_example(137, 199), crt_example(173, 347)],
                  primes=[missing_inputs(sample) for sample in examples if sample["prime"]])
    elapsed = perf_counter()-start
    path = HERE/"erased_bits.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(dict(result=result, seconds=elapsed), out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes())["result"] == result
    print(result["constants"], result["all_tables_and_windows"], result["composites"])
    for key in ("omit_1", "omit_2"):
        rows = result["primes"]
        print(key, sum(row[key]["masks"] for row in rows),
              sum(row["pairs"]*row[key]["masks"] for row in rows),
              min(row[key]["minimum"]/row["pairs"] for row in rows),
              max(row[key]["maximum"]/row["pairs"] for row in rows))
    print(round(elapsed, 4), "seconds")


if __name__ == "__main__":
    main()
