"""Verify folded square counts, their parity decoder, and the spectral gap."""
from collections import Counter
import csv
from functools import reduce
import json
from math import prod
from operator import xor
from pathlib import Path
import sys

from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
RACE = HERE.parents[1]


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def factors(n):
    return [(int(q), int(e)) for q,e in fmpz(n).factor()]


def fold(n):
    # T(0) also includes the contribution from i=0.
    tally = [1] + [0]*(n-1)
    square = 0
    for i in range(1, n//2+1):
        square = (square+2*i-1) % n
        tally[square] += 1
        tally[-square] += 1
    return tally


def divisors(fac):
    values = [1]
    for q,e in fac:
        values = [d*q**j for d in values for j in range(e+1)]
    return values


def ramanujan(d, shift, fac):
    # Product of the prime-power Ramanujan sums, entirely in integers.
    value = 1
    for q,_ in fac:
        power = 1
        while d % q == 0:
            d //= q
            power *= q
        if power > 1:
            value *= power*(shift % power == 0) - power//q*(shift % (power//q) == 0)
    return value


def all_odd():
    counts = Counter()
    for n in range(3,2050,2):
        fac = factors(n)
        tally = fold(n)
        check(sum(tally) == n, "mass")
        check(tally[0] == prod(q**(e//2) for q,e in fac), "zero roots")
        powers = [q**a for q,e in fac if q % 4 == 3 for a in range(1,e+1)]
        expect = bytearray(n)
        for power in powers:
            for j in range(n//power, n, n//power):
                expect[j] ^= 1
        check(bytes(x % 2 for x in tally[1:]) == expect[1:], "coefficient identity")
        counts["coefficients"] += n-1
        counts["moduli"] += 1
        counts["repeated_factor_moduli"] += int(any(e > 1 for q,e in fac))
        prefix = 0
        for b in range(1, n//2+1):
            counts["intervals"] += 1
            prefix += tally[b]
            check(prefix % 2 == sum(b // (n//d) for d in powers) % 2, "band count")
        if n % 4 == 3:
            check(bool(tally[1] & 1) == (len(fac)==1), "prime-power bit")
            check((all(x == 1 for x in tally)) == bool(fmpz(n).is_prime()), "flatness")
        periods = [d for d in divisors(fac) if d > 1 and d % 4 == 1]
        centered = [x-1 for x in tally]
        for shift in {0,1,2,n//2,n//3,*(q for q,e in fac if q < n)}:
            actual = sum(v*centered[(i+shift) % n] for i,v in enumerate(centered))
            predicted = sum((n//d)*ramanujan(d,shift,fac) for d in periods)
            check(actual == predicted, "autocorrelation")
            counts["correlations"] += 1
    return dict(counts)


def direct_mask(n):
    # Independent of the histogram. A point of distance d contributes at
    # precisely the levels 1,...,floor(log2(n/d)). Exclude zero at every level.
    mask = 0
    for i in range(1,n//2+1):
        residue = i*i % n
        distance = min(residue,n-residue)
        if distance:
            mask ^= (1 << (n//distance).bit_length())-2
    return mask


def mersenne():
    results = []
    for p in range(2,21):
        n = (1 << p)-1
        fac = factors(n)
        mask = direct_mask(n)
        encoded = reduce(xor, (q**a for q,e in fac if q%4 == 3
                               for a in range(1,e+1)),0)
        check(encoded & 1 == 1 and mask+1 == encoded, "prime-power XOR")
        if fmpz(p).is_prime():
            check((mask >= 1 << (p-1)) == bool(fmpz(n).is_prime()), "Mersenne prime bit")
        if len(fac) == 2 and all(e == 1 for q,e in fac):
            check(mask+1 == next(q for q,e in fac if q%4 == 3), "semiprime decoding")
        results.append(dict(p=p, decoded=mask+1, factors=[list(row) for row in fac]))
    return results


def semiprimes():
    rows = 0
    samples = 0
    for q in (7,23,31,47,71):
        for r in (17,41,73,89,97,113,137):
            n = q*r
            tally = fold(n)
            for a,x in enumerate(tally):
                check(x == 1+int(fmpz(a).jacobi(r)), "Legendre sequence")
            check(sum((x-1)**2 for x in tally) == n-q, "variance")
            check(direct_mask(n)+1 == q, "folded cofactor")
            rows += 1
            samples += n
    return dict(moduli=rows, coefficients=samples)


def scale():
    ctx.prec = 192
    report = json.loads((RACE/"broad-screen/ranking.json").read_bytes())
    targets = []
    for row in (report["current"],report["leaders"][0]):
        p = row["p"]
        depth = row["bits"]
        check(fmpz(p).is_prime() and 2*p+1 > 2**29, "exponent bound")
        # A union bound for one uniform evaluation of J on the multiplicative group.
        max_factors = p // depth
        bound = arb(max_factors) / (arb(2)**depth)
        safe_exponent = depth-(max_factors-1).bit_length()
        check(bound < arb(2)**(-safe_exponent), "probability rounding")
        unrestricted = arb(1)/(2*p+1)+(1+arb(p).log())/(8*p)
        targets.append(dict(p=p, digits=row["digits"], guaranteed_top_bits=(2*p+1).bit_length()-1,
                            reported_trial_bits=depth, conditional_top_bits=depth,
                            max_distinct_factors_after_trial=max_factors,
                            conditional_probability_below_two_to_minus=safe_exponent,
                            unconditional_probability_below_ppb=int((unrestricted*10**9).ceil().unique_fmpz())))
    archive = RACE/"cofactor"
    classes = Counter()
    examples = {}
    exponents = set()
    for path in sorted(archive.glob("M*.csv")):
        with path.open() as stream:
            for row in csv.DictReader(stream):
                p = int(row["Exponent"])
                q = int(row["Factor"])
                check(fmpz(p).is_prime() and fmpz(q).is_prime(), "archive prime inputs")
                check(pow(2,p,q)==1 and (q-1) % (2*p)==0, "archive divisibility")
                check(q % 8 in (1,7) and q.bit_length() < p-1, "factor class")
                # The real part survives exactly when the cofactor is 1 mod 4.
                cofactor_mod4 = (3*q) % 4
                active = cofactor_mod4 == 1
                check(active == (q%8==7), "wrong harmonic class")
                kind = "visible" if active else "zero_real_part"
                classes[kind] += 1
                examples.setdefault(kind,dict(p=p,q=q))
                exponents.add(p)
    return dict(targets=targets, archive=dict(inputs=len(exponents),counts=dict(classes),
                                               examples=examples))


if __name__ == "__main__":
    output = dict(odd=all_odd(), mersenne=mersenne(), semiprimes=semiprimes(), scale=scale())
    path = HERE/"result.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(output,stream,indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes())==output, "different replay")
    print(output["odd"],output["semiprimes"],output["scale"])
