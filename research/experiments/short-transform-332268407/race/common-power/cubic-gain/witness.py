"""Locate collision witnesses from certified divisors, then replay without those divisors."""
import json
import sys

from flint import ctx, fmpz

from band import D, HERE, check


def prefix_length(w):
    length = 149*D
    while w % 3 == 0:
        w //= 3
        length += 2*D
    return length


def locate(w, q):
    x = pow(3**149*w*w, D, q)
    shift = x*pow(2, -1, q) % q
    lam = (2*x-1) % q
    length = prefix_length(w)
    power = 1
    for i in range(length):
        denom = (1+(2*power-1)*lam) % q
        if denom:
            other = (i-pow(denom, -1, q)) % q
            if other < length:
                return i, other, 2
            j = (other+shift) % q
            if j <= length:
                return i, j, 0
        power = 3*power % q
    raise ArithmeticError("no collision for this factor")


def replay(w, i, j, phase):
    # The determinant, up to powers of 2, is a+b*lambda with lambda^2=-3 mod N.
    # Reduce the entire question to the norm before building X.
    r = i-j
    power = 2*fmpz(3)**i-1
    if phase == 2:
        a, b = r-1, r*power
    else:
        a, b = 4*r-3-3*power, (4*r+1)*power+1
    norm = a*a+3*b*b
    check(norm > 0, "zero determinant norm")
    x = pow(fmpz(3**149*w*w), D, norm)
    residue = (x*x-x+1) % norm
    divisor = norm.gcd(residue).gcd((a+b*(2*x-1)) % norm)
    return int(divisor), norm.bit_length()


def scan():
    ctx.threads = 1
    source = json.loads((HERE/"band.json").read_bytes())
    rows = []
    for hit in source["factors"]:
        w, q = hit["w"], hit["q"]
        i, j, phase = locate(w, q)
        factor, bits = replay(w, i, j, phase)
        check(factor % q == 0 and 1 < factor and bits < 332_192_809, "failed recovery")
        rows.append(dict(w=w, i=i, j=j, phase=phase, norm_bits=bits, gcd=factor))
    return rows


if __name__ == "__main__":
    report = scan()
    path = HERE / "witness.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    check(json.loads(path.read_bytes()) == report, "witness record changed")
    print(len(report), "hits", max(row["norm_bits"] for row in report), "maximum norm bits")
    print(report[:2], report[-1:])
