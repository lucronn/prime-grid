"""Check dyadic groups of path totals and compare with the saved prime screen."""
from collections import Counter
from hashlib import sha256
import json
from math import comb, isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from run import HERE, M, WIDTH, compile_cpp, get_masks, require
from edges import low_bit, primes
from merged import matrix_rows
from test import original_coordinates


def short_norm(n, limit):
    total = 0
    for x in range(1, isqrt(max(0, n))+1, 2):
        y = isqrt(n-x*x)
        if y and y%2 == 0 and (y & -y) <= (1 << limit) and x*x+y*y == n:
            total ^= 1
    return total


def controls():
    rows = matrix_rows(9)
    counts = Counter()
    for m in range(5, 10):
        stop = 1 << (11-m)
        for limit in (1, 2, 5):
            # Sum the actual merged coefficients, then convert to q.
            columns = [0]*stop
            for r, row in enumerate(rows):
                v = (r ^ (r >> 1)) >> (m-2)
                for u in range(1, stop, 2):
                    for a in range(1, limit+1):
                        double_n = (u << (m-1)) - (1 << (2*a-1)) + r
                        if double_n >= 0 and double_n%2 == 0:
                            columns[v] ^= ((row >> (double_n//2)) & 1) << u
            tail = 0
            outputs = {}
            for v in reversed(range(stop)):
                tail ^= columns[v]
                outputs[v] = original_coordinates(tail, stop//2)
            for u in range(1, stop, 2):
                for s in range(u.bit_length()):
                    b, low = divmod(u, 1 << s)
                    h = 2*b.bit_count()+1
                    expected = 0
                    for j in range(h+1):
                        if j & h == j:
                            expected ^= short_norm((low << m)+h-2*j, limit)
                    actual = (outputs[b << s] >> (u//2)) & 1
                    require(actual == expected, "incorrect dyadic group")
                    counts["blocks"] += 1
                    counts["ones"] += actual
    return dict(counts)


def prefix(work):
    record = json.loads((HERE/"prefix.json").read_bytes())["rows"][-1]
    kernel = (HERE/"prefix.bits").read_bytes()
    require(sha256(kernel).hexdigest() == record["kernel_sha256"], "wrong kernel")
    exe = work/"zeta"
    compile_cpp(HERE/"prime_zeta.cpp", exe)
    bits = subprocess.check_output([str(exe)], input=kernel)
    require(sha256(bits).hexdigest() == record["corrected_sha256"], "prefix replay")
    return int.from_bytes(bits, "little")


def diagonal():
    # Build the truth table for u=2j+1 by adding one binary digit at a time.
    values = [low_bit(1+i) for i in range(WIDTH+1)]
    weight = sum(comb(WIDTH, i)*v for i, v in enumerate(values))
    for k in range(WIDTH):
        values = [a | (b << (1 << k)) for a, b in zip(values, values[1:])]
    require(values[0].bit_count() == weight, "diagonal weight")
    return values[0]


def negative_offset(width):
    # B*(2j+1)-3 is 5 mod 8. Any prime dividing it just once must be
    # 5 mod 8 for a hit. Restore the previous flag on all multiples of p^2.
    excluded = np.zeros(1 << width, dtype=np.bool_)
    for p in primes(65536):
        if p == 2 or p%8 == 5:
            continue
        square = p*p
        root = ((3*pow(2, -M, square)-1)*pow(2, -1, square)) % square
        require((pow(2, M, square)*(2*root+1)-3) % square == 0, "offset lift")
        previous = excluded[root::square].copy()
        excluded[root%p::p] = True
        excluded[root::square] = previous
    return int.from_bytes(np.packbits(excluded, bitorder="little").tobytes(), "little")


def full():
    with TemporaryDirectory(dir=HERE) as directory:
        work = Path(directory)
        bits = prefix(work)
        possible, _ = get_masks(work)
    zero = ((1 << (1 << WIDTH))-1) ^ possible
    require((bits & zero).bit_count() == 58304882, "baseline mismatch")
    top = diagonal()
    corrected = bits ^ top

    # Pair 2^26+l with 2^27+l. At each s<=26 the two block contributions
    # agree. At s=27 only the latter has a positive block to add.
    quarter = 1 << (WIDTH-2)
    mask = (1 << quarter)-1
    pairs = (zero >> quarter) & (zero >> (2*quarter)) & mask
    unequal = pairs & ((bits >> quarter) ^ (bits >> (2*quarter)))
    require(unequal & ((top >> quarter) ^ (top >> (2*quarter))) == 0, "diagonal pair")
    half = 2*quarter
    both = zero & negative_offset(WIDTH-1)
    square_bytes = bytearray(half//8)
    for x in range(1, isqrt((1 << WIDTH)-1)+1, 2):
        j = x*x//2
        square_bytes[j//8] |= 1 << (j%8)
    squares = int.from_bytes(square_bytes, "little")
    known_zeros = both & (zero >> half)
    mismatches = known_zeros & ((bits >> half) ^ squares)
    robust = unequal & both & ~squares
    require(robust != 0, "no pair witness")
    ell = 2*(robust & -robust).bit_length()-1
    return dict(diagonal_ones=top.bit_count(),
                prefix_plus_diagonal_ones=corrected.bit_count(),
                prefix_plus_diagonal_on_proven_zeros=(corrected & zero).bit_count(),
                prefix_plus_diagonal_sha256=sha256(corrected.to_bytes(1 << (WIDTH-3), "little")).hexdigest(),
                paired_zeros=pairs.bit_count(), unequal_pairs=unequal.bit_count(),
                largest_block_known=both.bit_count(),
                largest_block_known_on_proven_zeros=known_zeros.bit_count(),
                largest_block_mismatches=mismatches.bit_count(),
                robust_pairs=robust.bit_count(), first_ell=ell)


if __name__ == "__main__":
    result = dict(controls=controls(), full=full())
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    require(json.loads(record.read_bytes()) == result, "record changed")
    print(result)
