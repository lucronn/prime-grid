"""Build two independently parameterized whole-square paths on TF17 survivors."""

from argparse import ArgumentParser
from decimal import Decimal as D
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import nmod_mat

from prime_norm_window_wheel_quarticnegfields import JOINT_ORDER, catalog, endpoints
from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quarticwide import bounds_for, m, q


HERE = Path(__file__).resolve().parent
PROJECT = HERE/"prime_norm_window_wheel_quarticproject.cpp"
DRIVER = Path(__file__).with_suffix(".cpp")
FLAGS = ["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror"]
R = 1 << 18


def pick(v, t, length, primes):
    lo, hi = endpoints(v, t, length)
    for a in (range(lo, hi+1, 2) if v == 1 else range(hi, lo-1, -2)):
        for prime in primes:
            x = pow(2, a, prime)
            if (x**4+t*x**3+v*x*x+1) % prime == 0:
                break
        else:
            assert q.high_sign(v, a % 2) == t
            digits = [int(D(2).log10()*(4*a+delta))+1 for delta in (-1, 1)]
            assert min(digits) >= 100_000_000
            print("v, t, a, decimal digit bounds", v, t, a, digits)
            return a
    raise AssertionError("no TF17 survivor")


def constants(a, t, v, character, prime, values):
    roots = [x*t % prime for x in values]
    p = prime
    assert len(set(roots)) == 4 and (p+1) % JOINT_ORDER == 0
    generator = q.exact_root(p, JOINT_ORDER, (2, 3))
    rho = q.old.power(generator, JOINT_ORDER//(4*R), p)
    if q.old.power(rho, R, p) != (0, 1):
        rho = rho[0], -rho[1] % p
    assert q.old.power(rho, R, p) == (0, 1)
    assert q.old.power(rho, p+1, p) == (1, 0)
    bases = []
    for x in roots:
        assert (x**4+t*x**3+v*x*x+1) % p == 0
        y = x*pow(2, -a, p) % p
        assert pow(y, (p-1)//2, p) == character % p
        g = pow(character*y, pow(6*R, -1, (p-1)//2), p)
        assert pow(g, 6*R, p) == character*y % p
        bases.append(g)
    matrix = nmod_mat([[pow(x, j, p) for j in range(4)] for x in roots], p)
    inverse = matrix.inv()
    identity = nmod_mat([[int(i == j) for j in range(4)] for i in range(4)], p)
    assert inverse*matrix == identity

    def words(values):
        return "{"+", ".join(f"{int(x)}ULL" for x in values)+"}"

    rows = ",\n".join(words(row) for row in inverse.tolist())
    return f"""constexpr Word exponent = {a};
constexpr Word p = {p}ULL;
constexpr Pair raw_rho{words(rho)};
constexpr Word roots[4] = {words(roots)};
constexpr Word bases[4] = {words(bases)};
constexpr Word interpolation[4][4] = {{
{rows}
}};
constexpr Word raw_root = roots[0];
constexpr Word raw_multiplier = bases[0];
"""


def build_fields(folder, a, t, v, fields, flags):
    objects = []
    for sign, name in ((-1, "negative"), (1, "positive")):
        pair = fields[v, -sign*t]
        load = m.range_test(prod(p for p, _ in pair), a, bounds_for(v, q.IDENTITY), 6)
        assert load < 1
        print(name, "primes", [p for p, _ in pair], "load", round(load, 9))
        for i, (p, roots) in enumerate(pair):
            label = name+str(i)
            temporary = folder/(label+".hpp")
            temporary.write_text(constants(a, t, v, sign, p, roots))
            target = folder/(label+".o")
            options = ['-DQUARTIC_MONTGOMERY', '-DQUARTIC_FIELD='+label,
                       '-DQUARTIC_FIXTURE="'+str(temporary)+'"']
            if sign == 1:
                options.append("-DQUARTIC_POSITIVE")
            run([*flags, *options, "-c", PROJECT, "-o", target], check=True)
            objects.append(target)
    return objects


def experiment(folder, chain=False):
    panel = widths()
    primes = q.primes_to(1 << 17)
    rows = ((-5, 1), (-235, -1)) if chain else ((1, -1), (239, 1))
    fields = catalog(JOINT_ORDER, tuple(v for v, _ in rows))
    flags = [*FLAGS, "-DQUARTIC_RESIDENT"] if chain else FLAGS
    gmp = Path("/opt/homebrew/opt/gmp")
    obj = folder/"driver.o"
    run([*flags, "-I", gmp/"include", "-c", DRIVER, "-o", obj], check=True)
    for v, t in rows:
        a = pick(v, t, panel[v], primes)
        objects = build_fields(folder, a, t, v, fields, flags)
        program = folder/"full"
        run(["clang++", obj, *objects, "-L", gmp/"lib", "-lgmp", "-o", program], check=True)
        run([program, str(a), str(t), str(v)], check=True, timeout=60)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--chain", action="store_true", help="reuse plans and feed each result forward")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="quartic-full-") as directory:
        experiment(Path(directory), args.chain)
