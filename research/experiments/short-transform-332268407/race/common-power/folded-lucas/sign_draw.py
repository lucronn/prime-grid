"""Audit the four blinded labels against direct modular arithmetic on short inputs."""

from hashlib import sha256
import json
from pathlib import Path
from random import Random
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import ctx, fmpz


HERE = Path(__file__).resolve().parent
SOURCE = HERE/"sign_draw.cpp"
KEYS = (1_073_741_825, 1_073_741_843, 1_476_395_009, 1_879_048_187, 2**31-1)
LIMIT = 2**128-1


def short_symbol(x, m, k):
    """Jacobi(x, k*2^m-1) using only the odd part of the small signed x."""
    if not x:
        return 0
    odd = abs(x)
    odd //= odd & -odd
    sign = -1 if x < 0 else 1
    if odd == 1:
        return sign
    if odd % 4 == 3:
        sign = -sign
    residue = (k*pow(2, m, odd)-1) % odd
    return sign*int(fmpz(residue).jacobi(fmpz(odd)))


def direct(m, seeds, k, a, d, other_d):
    first, second, mask, randomizer = seeds
    n = (k << m)-1
    t = k**2*first % n
    u = k*second % n
    w = k**2*randomizer % n
    v = k*mask % n
    other_t = a*w*w*t % n
    return u*(t*t+d) % n, u*t % n, v*(other_t*other_t+other_d) % n, v*other_t % n


def controls(m, rng):
    limit = 1 << (2*m+222)
    radix = 1 << m
    n = KEYS[1]*radix-1
    boundary = [
        (0, 0, 0, 0),
        (1, 1, 1, 1),
        (limit-1, limit-1, limit-1, limit-1),
        (n, n+1, n-1, n),
        (n*n-1, radix-1, radix**2-1, limit-radix),
    ]
    if m > 32768:
        boundary = boundary[2:3]
    sets = boundary+[tuple(rng.randrange(limit) for _ in range(4)) for _ in range(2)]
    for seeds in sets:
        parameters = [(KEYS[1], 0, 0, 0), (KEYS[0], -1, -1, 1),
                      (KEYS[2], 2, 3, -5), (KEYS[3], -LIMIT, LIMIT, -LIMIT),
                      (KEYS[4], LIMIT, -LIMIT, LIMIT)]
        for k in KEYS:
            parameters.append((k, *(rng.randint(-LIMIT, LIMIT) for _ in range(3))))
        yield seeds, parameters


def compile_engine(path):
    command = ["c++", "-O3", "-std=c++17", "-Wall", "-Wextra"]
    prefix = Path("/opt/homebrew/opt/gmp")
    if prefix.is_dir():
        command.extend(["-isystem", prefix/"include", "-L"+str(prefix/"lib")])
    subprocess.run([*command, SOURCE, "-lgmpxx", "-lgmp", "-o", path], check=True)


def compare(path):
    rng = Random(932601)
    digest = sha256()
    widths = (2048, 2050, 2088, 2104, 2110, 4096, 8200, 32768, 65576)
    groups = cases = symbols = 0
    for m in widths:
        request = []
        expected = []
        for seeds, parameters in controls(m, rng):
            request.append(f"{m} {len(parameters)}")
            request.append(" ".join(format(x, "x") for x in seeds))
            groups += 1
            for k, a, d, other_d in parameters:
                request.append(f"{k} {a:x} {d:x} {other_d:x}")
                expected.append(direct(m, seeds, k, a, d, other_d))
                modulus = fmpz((k << m)-1)
                for x in (a, d, other_d):
                    assert short_symbol(x, m, k) == fmpz(x).jacobi(modulus)
                    symbols += 1
        response = subprocess.run([path], input="\n".join(request)+"\n", text=True,
                                  stdout=subprocess.PIPE, check=True).stdout
        for row, reference in zip(response.splitlines(), expected, strict=True):
            assert tuple(int(x, 16) for x in row.split()) == reference
            cases += 1
        digest.update(response.encode())
    return dict(widths=list(widths), batches=groups, candidate_cases=cases,
                canonical_labels=4*cases, jacobi_checks=symbols,
                output_sha256=digest.hexdigest())


def target():
    m = json.loads((HERE/"sieve.json").read_bytes())["m"]
    assert m == 332_192_808 and m % 64 == 40
    degrees = [1, 3, 5, 1, 7, 13]
    for d in degrees:
        assert 31*d+1 < 222*(d+1)//2
    assert 14*222//2 == 1554
    assert 1554+1+256+1 == 1812 < 2048
    assert 14*m > 2**32
    return dict(m=m, seed_bits=2*m+222, shared_products=6, degrees=degrees,
                horner_passes=sum(degrees), scalar_limb_widths=2+2+4+2,
                table_bytes=sum(d+1 for d in degrees)*8*((m+63)//64))


def local_controls():
    """Allow every mask, including zero, in the local label involution."""
    count = 0
    for q in (3, 5):
        for exponent in (1, 3):
            modulus = q**exponent
            for d in (1, 2, -1, -2):
                inverse = pow(d, -1, modulus)
                for t in range(modulus):
                    if t % q == 0:
                        continue
                    twin = d*pow(t, -1, modulus) % modulus
                    assert pow(twin*t, (q-1)//2, q) == pow(d, (q-1)//2, q)
                    for u in range(modulus):
                        mask = u*t*t*inverse % modulus
                        assert (t*u-twin*mask) % modulus == 0
                        assert (u*(t*t+d)-mask*(twin*twin+d)) % modulus == 0
                        assert mask*twin*twin*inverse % modulus == u
                        count += 1
    return count


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for first run only")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        executable = Path(folder)/"draw"
        compile_engine(executable)
        start = perf_counter()
        result = dict(controls=compare(executable), target=target(),
                      local_involutions=local_controls())
        elapsed = perf_counter()-start
    output = HERE/"sign_draw.json"
    if sys.argv[1:]:
        with output.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert json.loads(output.read_bytes()) == result
    print(result)
    print(f"Replay excluding compilation: {elapsed:.3f} s")


if __name__ == "__main__":
    main()
