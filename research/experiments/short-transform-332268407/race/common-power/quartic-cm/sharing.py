"""Bound dense joint modular storage and check the divisor charged for each collision."""
import json
from math import gcd
from pathlib import Path
import sys

from flint import arb, ctx, fmpz_poly
from criterion import BASE, K, LENGTH, parameter, require
from screen import BOUND, forbidden, primes


def charge(h):
    x = 390*h
    return (x**4+8*x*x+64)*(x*x+6)*(x*x-2)


def check_differences():
    # An exact integer polynomial identity, interpolated by 17 values.
    x = fmpz_poly([0, 1])
    f = x**4 + 2*x**2 + 4
    for h in range(17):
        t = 390*h
        y = x + t
        resultant = f.resultant(y**4 + 2*y**2 + 4)
        require(resultant == t**4 * charge(h) * (t*t+6) * (t*t-2), "resultant")
    pairs = 0
    lifts = 0
    for p in primes(2000):
        roots = forbidden(p)
        if not roots:
            continue
        d = pow(2, K, p**3)
        modulus = p
        for level in range(1, 4):
            require(len(set(roots)) == 4, "repeated lift")
            for i, a in enumerate(roots):
                for b in roots[:i]:
                    require(charge(a-b) % modulus == 0, "missing collision")
                    pairs += 1
            if level == 3:
                break
            lifted = []
            for j in roots:
                c = 1+parameter(j)*d
                value = c**4+2*c*c*d*d+4*d**4
                derivative = 390*d * (4*c**3+4*c*d*d)
                require(value % modulus == 0, "bad lift")
                step = -(value//modulus)*pow(derivative, -1, p) % p
                next_j = j+step*modulus
                c = 1+parameter(next_j)*d
                require((c**4+2*c*c*d*d+4*d**4) % (modulus*p) == 0, "Hensel")
                lifted.append(next_j)
                lifts += 1
            roots = lifted
            modulus *= p
    return dict(pair_checks=pairs, hensel_lifts=lifts)


def exact_growth():
    x, z = BASE
    heights = []
    for _ in range(7):
        a, b = x*(x**3-8*z**3), 4*z*(x**3+z**3)
        g = gcd(a, b)
        require(36 % g == 0 and 2*max(abs(a), abs(b)) >= max(abs(x), abs(z))**4,
                "height inequality")
        x, z = a//g, b//g
        heights.append(max(abs(x), abs(z)).bit_length())
    return heights


def bounds():
    ctx.prec = 128
    record = json.loads(Path(__file__).with_name("screen.json").read_bytes())
    verify = json.loads(Path(__file__).with_name("verify_sieve.json").read_bytes())
    require(record["sha256"] == verify["survivor_byte_sha256"], "independent mask")
    for name in ("k", "length", "survivors", "progressions", "first", "last"):
        require(record[name] == verify[name], "independent sieve")
    require(K == record["k"] and LENGTH == record["length"] and
            BOUND == record["cutoff"] == verify["bound"], "wrong parameters")
    m = min(record["model"]["median_tests_range"])
    require(m <= record["survivors"], "short sample")
    low = (record["digits"][0]-1)*arb(10).log()/arb(2).log()
    bit_floor = int(low.floor().unique_fmpz())
    require(low > bit_floor and arb(LENGTH//BOUND).log() < 5 and
            LENGTH == 128*BOUND == 2**27, "small power bound")
    small = 4*27*LENGTH*(5+1)
    require(charge(LENGTH-1) < 2**288, "large power bound")
    large = 3*288*(LENGTH-1)
    bits = m*bit_floor - small - large
    require((small+large)*10000 < m*bit_floor, "overlap fraction")
    return dict(sample=m, log2_lower_each=bit_floor, small_loss_bound_bits=small,
                large_loss_bound_bits=large, lcm_log2_lower=bits,
                dense_bytes_lower=bits//8, max_fractional_loss=0.0001)


if __name__ == "__main__":
    report = dict(verification=check_differences(), heights_bits=exact_growth(), bounds=bounds())
    path = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    require(report == json.loads(path.read_bytes()), "bound record changed")
    print(report)
