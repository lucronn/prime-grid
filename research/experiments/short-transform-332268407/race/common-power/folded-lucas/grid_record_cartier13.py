"""Binary ranks of odd-square strip products for discriminant -52."""
from math import isqrt, prod
from flint import ctx, fmpz

from grid_record_neighbor import SHIFTED_P, SHIFTED_S


def binary_rank(vectors):
    pivots = {}
    for bits in vectors:
        while bits:
            lead = bits.bit_length()-1
            if lead not in pivots:
                pivots[lead] = bits
                break
            bits ^= pivots[lead]
    return len(pivots)


def product_rows(k, columns):
    """Encode each univariate product as a binary vector, by enumerating pairs."""
    modulus = 1 << k
    rows = {(r, v): 0 for r in range(1, modulus, 8) for v in range(5, modulus, 8)}
    for x in range(1, isqrt(modulus*columns-1)+1, 2):
        i, r = divmod(x*x, modulus)
        bound = isqrt((modulus*(columns-i)-1)//13)
        for y in range(1, bound+1, 2):
            j, v = divmod(13*y*y, modulus)
            rows[r, v] ^= 1 << (i+j)
    return rows


def ranks():
    for k in (5, 6, 7, 8):
        columns = 1 << (2*k-4)
        rows = product_rows(k, columns+2)
        mask = (1 << columns)-1
        rank = binary_rank((bits >> j) & mask for bits in rows.values() for j in range(3))
        assert rank == 3*len(rows)
        print("Modulus, products, columns, rank with three shifts",
              1 << k, len(rows), columns, rank)


def finite_minor():
    for k in range(3, 17):
        modulus = 1 << k
        for factor in (1, 13):
            seen = set()
            for x in range(modulus//4+1, modulus//2, 2):
                index, residue = divmod(factor*x*x, modulus)
                assert residue not in seen
                assert factor*(x-2)**2 < index*modulus
                assert factor*(x+2)**2 >= (index+1)*modulus
                assert index < factor*modulus//4
                seen.add(residue)
            assert seen == set(range(factor % 8, modulus, 8))


def shifted_control():
    """Use m=26n+1 to retain the character sign on the P=7, s=5 control."""
    p, s = 3, 5
    stride = ((1 << p)-1)**2 << s
    modulus = 1 << (s+1)
    prime_row = []
    inert = []
    seen = set()
    for n in range(408):
        candidate = stride*(26*n+1)-1
        assert fmpz(13).jacobi(candidate) == -1
        factors = fmpz(candidate).factor()
        blocked = any(e % 2 and fmpz(-13).jacobi(q) == -1 for q, e in factors)
        hits = []
        for y in range(1, isqrt((2*candidate-1)//13)+1, 2):
            square = 2*candidate-13*y*y
            if isqrt(square)**2 == square:
                hits.append(square % modulus)
        assert not (blocked and hits)
        tau = prod(e+1 for _, e in factors)
        assert len(hits) % 2 == (tau//2) % 2
        prime = fmpz(candidate).is_prime()
        if prime:
            assert len(hits) == 1
        prime_row.append(hits[0] if prime else 0)
        inert.append(blocked)
        if n >= 2:
            for offset in range(3):
                row = prime_row[n-2+offset]
                if row and all(inert[n-2+j] for j in range(3) if j != offset):
                    seen.add((row, offset))
    assert seen == {(r, h) for r in range(1, modulus, 8) for h in range(3)}
    print("Shifted labels, isolated row/offset pairs", len(inert), len(seen))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    ranks()
    finite_minor()
    shifted_control()
    assert pow(2, SHIFTED_P, 13) != 1
    assert SHIFTED_S-2 == 111062967
    assert 2*(SHIFTED_P-1) > SHIFTED_S+3
