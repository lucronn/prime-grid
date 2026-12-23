"""Sieve the base-two norm grid by the slopes of divisibility lines."""
from hashlib import sha256
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import monotonic

import numpy as np
from flint import fmpz, ctx

from grid_eisenstein_monomial import B, M, parameters
from grid_eisenstein_slice import prime_range


def divisors(split, first, cutoff, residues):
    lines = [str(len(split)), " ".join(map(str, split))]
    z_values = np.zeros(cutoff-first+1, dtype=np.uint64)
    for q, z in residues:
        assert first <= q <= cutoff and q % 3 == 1 and 0 < z < q
        z_values[q-first] = z
        h = int(fmpz(-3).sqrtmod(q))
        slope = h*(2*z+1)*pow(3, -1, q) % q
        assert (3*slope**2+(2*z+1)**2) % q == 0
        if slope:
            lines.append(f"{q} {slope}")
    print("Lines", len(lines)-2)
    return ("\n".join(lines)+"\n").encode(), z_values


def sieve(split, first, cutoff, residues):
    lines, z_values = divisors(split, first, cutoff, residues)
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"slopes"
        src = Path(__file__).with_suffix(".cpp")
        run(["clang++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(src), "-o", binary], check=True)
        result = run([binary], input=lines, stdout=PIPE, check=True)
    records = np.frombuffer(result.stdout, dtype=np.uint32).reshape(-1, 3)
    a, b, q = records.astype(np.uint64).T
    assert ((q >= first) & (q <= cutoff)).all()
    z = z_values[q-first]
    d = (a*a+3*b*b)//4
    assert ((a & b & 1) == 1).all() and (d <= B**2).all()
    assert (z != 0).all() and (d % q != 0).all()
    assert ((d + (z*(z+1) % q)*(a*a % q)) % q == 0).all()
    print("Verified divisibilities", len(a))
    return records


def summarize(records, limit, expected):
    a, b, q = records.T
    selected = q <= limit
    coords = np.unique((a[selected].astype(np.uint64) << 32) + b[selected])
    x, y = coords >> 32, coords & 0xffffffff
    digest = sha256(coords.astype("<u8", copy=False).tobytes()).hexdigest()
    assert digest == expected
    print("Cutoff, distinct exclusions, remaining", limit, len(coords), 21_235_644-len(coords))
    print("Sums a, b, a²+b²", x.sum(), y.sum(), (x*x+y*y).sum())
    print("Excluded grid positions", digest)
    return coords


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    ctx.threads = 1
    from grid_eisenstein_angles import DIGEST
    start = monotonic()
    split, a = parameters()
    a = fmpz(a)
    first, cutoff = 2*B+1, 4*B
    residues = ((q, pow(3, M, q)*int(a % q)**2 % q)
                for q in prime_range(first, cutoff) if q % 3 == 1)
    records = sieve(split, first, cutoff, residues)
    coords = summarize(records, cutoff, DIGEST)
    assert len(records) == 1_207_265 and len(coords) == 1_173_744
    print("Seconds including compilation", monotonic()-start)


if __name__ == "__main__":
    main()
