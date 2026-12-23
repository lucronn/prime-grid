"""Geometric conjugation of the quotient triples. All arithmetic uses small moduli."""
from hashlib import sha256
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from period import check

HERE = Path(__file__).resolve().parent


def mul(left, right, m):
    a, b, h, t = left
    e, f, u, v = right
    return tuple(z % m for z in (a*e+b*u, a*f+b*v, h*e+t*u, h*f+t*v))


def prefix(x, c, length, m):
    """Integer part followed by length triples, reduced modulo m."""
    h = (4*x-3, 2*c, 2*x*pow(c, -1, m), 1)
    power = (1, 0, 0, 1)
    for bit in bin(length)[2:]:
        power = mul(power, power, m)
        if bit == "1":
            power = mul(power, h, m)
    initial = (2*(x-1)*pow(c, -1, m), 1, 1, 0)
    return mul(mul(initial, power, m), (pow(3, -length, m), 0, 0, 1), m)


def prefix_gcd(length, residue):
    """All four entry gcds with N. residue(m) returns X modulo m."""
    check(length > 0, "empty prefix")
    bounds = [length**2+3*length+3, 4*length**2+6*length+3, length]
    values = []
    for i, r in enumerate(bounds):
        x = residue(r)
        forms = ((length+1)*x+1, (2*length+2)*x-2*length-1, length)
        values.append(gcd(r, x*x-x+1, forms[i]))
    return [values[0], values[1], values[1], values[2]]


def compare_prefixes():
    total = 0
    for c in (1, 2):
        for u in (1, 2, 5, 7, 13, 29, 125, 175):
            for length in range(1, 13):
                x = c*c*u*3**length
                n = x*x-x+1
                a, b, h, t = 1, 0, 0, 1
                p, q = x-1, c
                for _ in range(1+3*length):
                    digit = (isqrt(n)+p)//q
                    a, b, h, t = a*digit+b, a, h*digit+t, h
                    p = digit*q-p
                    q, rem = divmod(n-p*p, q)
                    check(rem == 0, "partial quotient")
                check((p, q) == (x-1, c*u), "endpoint")
                matrix = (a, b, h, t)
                for modulus in (n, n*n, 1_000_000_007):
                    computed = prefix(x, c, length, modulus)
                    check(computed == tuple(v % modulus for v in matrix), "matrix")
                check(prefix_gcd(length, lambda m: x % m) ==
                      [gcd(v, n) for v in matrix], "entry gcd")
                total += 1
    return total


def original_family():
    sample = json.loads((HERE.parent/"leading-sparse"/"result.json").read_bytes())["screen"]
    rejected = {w for w, _ in sample["eliminated_with_divisor"]}
    d, t = sample["D"], sample["t"]
    positions = []
    first = None
    for w in range(sample["w_first"], sample["w_last"]+1, sample["w_step"]):
        if w in rejected:
            continue
        v = w
        length = t*d
        while v % 3 == 0:
            length += 2*d
            v //= 3

        def residue(m):
            return pow(3, length, m)*pow(v, 2*d, m) % m

        values = prefix_gcd(length, residue)
        # Replay all entries by the full matrix modulo the product of the bounds.
        m = length*(length**2+3*length+3)*(4*length**2+6*length+3)
        while m % 3 == 0:
            m //= 3
        x = pow(3**t*w*w, d, m)
        n = (x*x-x+1) % m
        results = [gcd(z, m, n) for z in prefix(x, 1, length, m)]
        check(results == values, "original family gcd")
        if first is None:
            first = dict(w=w, length=length, terms=1+3*length,
                         matrix_mod_billion_seven=list(prefix(residue(1_000_000_007),
                                                             1, length, 1_000_000_007)))
        positions.append((w, values))
    check(len(positions) == sample["survivors"], "missing original candidate")
    hits = [[w, row] for w, row in positions if max(row) > 1]
    return dict(inputs=len(positions), first=first, hits=hits)


def verify_sample():
    report = json.loads((HERE/"screen.json").read_bytes())
    start, step = report["start"], report["stride"]
    count = report["count"]
    # Directly evaluate N in each field. Iterate Y, not the cubic equation.
    flags = bytearray([1])*(report["bound"]+1)
    for p in range(2, isqrt(report["bound"])+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(report["bound"]-p*p)//p)
    trial = [0]*count
    for p in range(13, report["bound"]+1, 12):
        if not flags[p]:
            continue
        y = 2*pow(3, start, p) % p
        jump = pow(3, step, p)
        for i in range(count):
            if not trial[i]:
                x = y*y % p
                if (x*x-x+1) % p == 0:
                    trial[i] = p
            y = y*jump % p

    digest = sha256()
    extra = 0
    for i, factor in enumerate(trial):
        k = start + step*i
        length = 2*k
        entry_gcd = prefix_gcd(length, lambda m: 4*pow(9, k, m) % m)
        # Verify the order obstruction by conjugated matrices at its small bound.
        modulus = 16*k*k+12*k+3
        while modulus % 3 == 0:
            modulus //= 3
        x = 4*pow(9, k, modulus) % modulus
        g = gcd(modulus, x*x-x+1, prefix(x, 2, length, modulus)[2])
        check(g == entry_gcd[2], "order gcd")
        extra += max(entry_gcd) > 1 and factor == 0
        for value in (factor, g):
            digest.update(value.to_bytes(8, "little"))
    check(digest.hexdigest() == report["factor_pair_sha256"], "independent replay")
    example = report["example"]
    k, q = example["k"], example["factor"]
    check(trial[(k-start)//step] == 0, "screened out")
    check(all(q % j for j in range(2, isqrt(q)+1)), "divisor is composite")
    y = 2*pow(3, k, q*q)
    check((y**4-y**2+1) % (q*q) == example["n_mod_factor_squared"], "factor check")
    check(list(prefix(y*y % q, 2, 2*k, q)) == example["matrix_mod_factor"], "matrix check")
    return dict(count=count, additional_eliminations=extra, sha256=digest.hexdigest())


if __name__ == "__main__":
    results = dict(small=compare_prefixes(), original=original_family(), sample=verify_sample())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(results, stream, indent=2)
            stream.write("\n")
    check(results == json.loads(path.read_bytes()), "record changed")
    print(results)
