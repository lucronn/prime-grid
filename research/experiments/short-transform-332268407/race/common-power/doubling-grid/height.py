"""Bound candidate size as a function of the forced order, for any rational seed."""
from math import gcd
import json
import sys
from flint import arb, ctx

from scan import HERE, candidate, check


def step(x, z):
    a = x*(x**3-8*z**3)
    b = 4*z*(x**3+z**3)
    common = gcd(a,b)
    check(36 % common == 0, "content")
    check(2*max(abs(a),abs(b)) >= max(abs(x),abs(z))**4, "archimedean bound")
    x, z = a//common, b//common
    if z < 0:
        return -x, -z
    return x, z


def controls():
    ctx.prec = 128
    log2 = arb(2).log()
    places = log2 / arb(10).log()
    short = []
    long = []
    ignored = []
    bit_min = None
    for a in range(-15,16):
        for b in range(1,16):
            if gcd(a,b) != 1:
                continue
            x, z = a, b
            for _ in range(2):
                x, z = step(x,z)
            if (x,z) in ((1,0),(0,1)):
                ignored.append([a,b])
                continue
            bits = max(abs(x),abs(z)).bit_length()
            bit_min = bits if bit_min is None else min(bits,bit_min)
            check(bits >= 13, "lower height at 2")
            for _ in range(3):
                x, z = step(x,z)
            h = arb(max(abs(x),abs(z))).log()/log2
            # Propagate from H_5 to H_13. Allow two bits for even-seed normalization.
            low = (4**9 * (h-arb(7)/3) - 3)*places
            high = (4**9 * (h+arb(4)/3) + 6)*places
            if high < 99_999_999:
                short.append([a,b])
            else:
                check(low > 125_000_000, "possible depth 13 seed")
                long.append(low)
    check(ignored == [[-1,1],[0,1],[2,1]], "exceptional seeds")
    check((4**14*(4-arb(7)/3)-3)*places > 125_000_000, "large seed at depth 13")
    check((4**13*(12-arb(7)/3)-3)*places > 125_000_000, "all seeds at depth 14")
    example = candidate(arb(31),12)
    digits = int((example.log()/arb(10).log()).floor().unique_fmpz())+1
    check(100_000_000 <= digits <= 125_000_000, "sharp example")
    return dict(exceptional=ignored, minimum_bits_step_two=bit_min,
                below_at_13=short, above_at_13=len(long),
                lower_digits_above=int(min(long).floor().unique_fmpz())+1,
                largest_order_near_target=2**14,
                example=dict(seed=31,depth=12,digits=digits))


if __name__ == "__main__":
    report = controls()
    path = HERE/"height.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(report == json.loads(path.read_bytes()), "height report changed")
    print(report)
