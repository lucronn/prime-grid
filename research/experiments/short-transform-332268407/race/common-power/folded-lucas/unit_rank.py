"""Exact rank checks for binary matrices of unit and shifted Jacobi parities."""

from collections import Counter
import json
from math import gcd, prod
from pathlib import Path
import sys

from flint import fmpz


HERE = Path(__file__).resolve().parent


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()-1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def unit_row(n, prefix, width):
    return sum(1 << j for j in range(width) if gcd(n, prefix*width+j) == 1)


def verify_cut(n, primes, width):
    q, r = primes[-2:]
    d = prod(primes[:-2])
    start = pow(width, -1, d) if d > 1 else 0
    prefixes = [start + d*t for t in range(q+r)]
    assert (prefixes[-1]+1)*width <= n
    words = [unit_row(n, i, width) for i in prefixes]
    # When smaller factors occur, use just the columns they miss.
    allowed = sum(1 << j for j in range(width) if gcd(j+1, d) == 1)
    assert all(row & ~allowed == 0 for row in words)
    assert binary_rank(words) == allowed.bit_count()
    assert binary_rank([row ^ allowed for row in words]) == allowed.bit_count()
    assert words.count(allowed) >= 2*q - 4*allowed.bit_count()
    assert allowed.bit_count() >= width - sum(width//s for s in primes[:-2])

    # Group the three consecutive unit flags at offsets 0,1,2.
    centers = sum(1 << j for j in range(1, width-1, 3))

    def triples(row):
        return (row << 1) & row & (row >> 1) & centers

    mask = triples(allowed)
    shifted = [triples(row) for row in words]
    assert binary_rank(shifted) == mask.bit_count()
    assert binary_rank([row ^ mask for row in shifted]) == mask.bit_count()
    if width*2 <= primes[0]:
        assert allowed.bit_count() == width and mask.bit_count() == width//3
    return mask.bit_count()


def jacobi_tests():
    terms = 0
    for n in range(7, 260, 2):
        for x in range(n):
            sign = (int(fmpz(x-1).jacobi(n))**2 * int(fmpz(x).jacobi(n))
                    * int(fmpz(x+1).jacobi(n)))
            assert sign % 2 == (gcd((x-1)*x*(x+1), n) == 1)
            terms += 1
    return terms


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for initial calculation")
    counts = Counter()
    for n in range(15, 4096, 2):
        factors = fmpz(n).factor()
        primes = sorted(int(p) for p, e in factors)
        if len(primes) < 2:
            continue
        counts["composites"] += 1
        counts["repeated"] += any(e > 1 for p, e in factors)
        width = 1
        while 2*width <= primes[-2]:
            triples = verify_cut(n, primes, width)
            counts["cuts"] += 1
            counts["nonempty_triple_cuts"] += triples > 0
            counts["beyond_smallest_factor"] += width > primes[0]
            width *= 2
    ranking = json.loads((HERE.parents[1] / "broad-screen/ranking.json").read_bytes())
    lead = ranking["leaders"][0]
    assert lead["bits"] == 84 and lead["p"] == 337223773
    result = dict(controls=dict(counts), jacobi_terms=jacobi_tests(),
                  mersenne=dict(bits=84, unit_width=2**83, triple_width=2**83//3),
                  riesel=dict(bits=27, unit_width=2**26, triple_width=2**26//3))
    file = HERE / "unit_rank.json"
    if sys.argv[1:]:
        with file.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    assert result == json.loads(file.read_bytes())
    print(result)


if __name__ == "__main__":
    main()
