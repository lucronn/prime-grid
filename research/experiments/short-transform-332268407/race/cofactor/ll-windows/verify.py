"""Check the hypotheses, bounds and small LL controls in README.md, offline."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import ll_radicals
from cofactor_screen import require


def parameters(p, f, c24):
    """Recover the power of two in C-s and the two signed trace exponents."""
    s = 1 if c24 == 23 else -1
    require(c24 in (7, 17, 23) and f > 1 and f % 2, "wrong class or multiplier")
    delta = f*s + 1
    m = abs(delta) & -abs(delta)
    # f(C-s) = 2^p - delta.  Thus v2(C-s) = v2(delta) if m < 2^p.
    require(m.bit_length() <= p, "cannot determine 2-part")
    require(abs(delta)//m > 1, "two endpoint orders may coincide")
    return s, m, m*delta


def archive():
    cases = ll_radicals.archive_cases()
    require(cases == json.loads((HERE.parent/"ll_radicals.json").read_bytes())["remaining_ll"],
            "prior archive disagrees")
    require(len(cases) == 16, "changed inventory")
    rows = []
    for case in cases:
        p = case["p"]
        f = int(case["f"])
        c24 = case["c_mod_24"]
        s, m, late = parameters(p, f, c24)
        require(pow(2,p,24*f) == 1 + f*c24, "cofactor class changed")
        require(gcd((pow(2,p,f*f)-1)//f, f) == 1, "factor repeated")
        lower = p - 1 - f.bit_length()
        require(20 + 7*p < 10*(1 << 28), "Fourier factor too large")
        rows.append(dict(p=p, f=str(f), c24=c24, s=s, m=m, late=str(late), lower=lower))
    return rows


def bounds(rows):
    lower = min(row["lower"] for row in rows)
    max_order_bits = max(max(4*row["m"], abs(int(row["late"]))).bit_length() for row in rows)
    require(max_order_bits == 160, "recheck common exponent limit")
    # Initial block of a states and a final block of b straddling the LL
    # endpoint, k=a+b. Each pole order is below 2^(max_order_bits + k - 1).
    # Main term >= C / 2^(65k+1), error < sqrt(C) * 2^(29k+max_order_bits).
    count = (lower - 1 - 2*(max_order_bits+1))//188
    require(64 < count and max_order_bits+count-1 < lower, "pole order could reach C")
    require(2*(94*count+max_order_bits+1) < lower, "insufficient margin")
    require(2*(94*(count+1)+max_order_bits+1) >= lower, "count not maximal for bound")
    # A variable-width seed, the LL word and its successor. Largest
    # exponent < 2^(max_order_bits+1), hence error < 2^246 sqrt(C).
    error_bits = max_order_bits + 2 + 3*28
    seed_bits = (lower-1)//2 - error_bits - (2*64 + 4)
    require(2*(seed_bits+132+error_bits) < lower and 64 < seed_bits < lower,
            "bad seed width")
    return dict(lower_log2_C=lower, max_order_bits=max_order_bits, windows_64=count,
                seed_bits_with_two_final_words=seed_bits)


def multiply(a, b, c):
    """(x,y) denotes x + y*u in F_c[u]/(u^2-3)."""
    x, y = a
    r, t = b
    return (x*r + 3*y*t) % c, (x*t + y*r) % c


def power(point, exponent, c):
    if exponent < 0:
        point = (point[0], -point[1] % c)  # inverse on the norm-one conic
        exponent = -exponent
    result = (1, 0)
    while exponent:
        if exponent & 1:
            result = multiply(result, point, c)
        point = multiply(point, point, c)
        exponent //= 2
    return result


def torus(c):
    """All points on x^2-3y^2=1, including the missing point at infinity."""
    yield (c-1, 0)
    for v in range(c):
        denominator = (1-3*v*v) % c
        if denominator:
            inv = pow(denominator, -1, c)
            yield ((1+3*v*v)*inv % c, 2*v*inv % c)


def control(p, c):
    """Compare predicted traces against the full LL recurrence modulo M."""
    modulus = (1 << p) - 1
    f, rem = divmod(modulus, c)
    require(not rem and gcd(c, f) == 1 and f > 4 and ll_radicals.prime(c), "control input")
    s, m, late = parameters(p, f, c % 24)
    size = c-s
    require(m == (size & -size) and pow(3,(c-1)//2,c) == s % c, "wrong torus")
    points = list(torus(c))
    require(len(points) == len(set(points)) == size, "incomplete conic")
    # Two initial and three final states, with one predecessor of the endpoint.
    indices = [0, 1, p-3, p-2, p-1]
    orders = [8*m, 16*m, late, 2*late, 4*late]
    require(len(set(map(abs, orders))) == len(orders), "colliding exponents")
    for step, order in zip(indices, orders):
        require((8*m*pow(2,step,size)-order) % size == 0, "incorrect order reduction")
    coefficients = [power((2,1), pow(2,i,size), c) for i in indices]
    seeds = {}
    inverse = pow(f, -1, c)
    for t in points:
        require((t[0]**2-3*t[1]**2) % c == 1, "not on conic")
        traces = []
        for coefficient, exponent in zip(coefficients, orders):
            z = multiply(coefficient, power(t,exponent,c), c)
            traces.append(2*z[0] % c)
        seed = 4 + f*((traces[0]-4)*inverse % c)
        if seed not in seeds:
            value = seed
            fixed = 4
            observations = []
            for step in range(p):
                require((value-fixed) % f == 0, "factor trajectory changed")
                if step in indices:
                    observations.append(value)
                value = (value*value-2) % modulus
                fixed = (fixed*fixed-2) % modulus
            seeds[seed] = observations
        require(traces == [x % c for x in seeds[seed]], "whole-number LL mismatch")
    patterns = Counter(tuple(x & 1 for x in row) for row in seeds.values())
    require(4 in seeds and len(patterns) == 32, "missing seed or bit pattern")
    return dict(p=p, C=c, c24=c%24, points=len(points), distinct_seeds=len(seeds),
                patterns=len(patterns), min_seeds_per_pattern=min(patterns.values()))


def verify():
    rows = archive()
    controls = [control(29,1103), control(179,1433), control(233,1399)]
    require({row["c24"] for row in controls} == {7, 17, 23}, "missing control class")
    return dict(archive_sha256=sha256((HERE.parent/"ll-factored.csv").read_bytes()).hexdigest(),
                bound=bounds(rows), controls=controls, archive=rows)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"]), "usage: verify.py [--record]")
    result = verify()
    path = HERE/"result.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    require(result == json.loads(path.read_bytes()), "saved result differs")
    print(result["bound"], result["controls"])
