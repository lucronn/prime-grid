"""Lift the shared-checkpoint constraints via known large prime divisors."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, lcm, prod
from pathlib import Path
from time import process_time

import numpy as np

from shared import probable_prime
from smooth import LOW, STOP, DEGREE, ORDER, PRIMES, algebraic_bases
from structure import progression_primes


PAIRS = ((31, 97), (37, 83), (47, 71), (53, 59))
GENERATORS = [2, *PRIMES]
MAX_T = 335_544_320


def order_witness(q, pair):
    """Pocklington witness for a known factor of q-1 larger than sqrt(q)."""
    assert (ORDER * prod(pair))**2 > q
    for base in range(2, 256):
        if pow(base, q-1, q) != 1:
            raise ValueError("composite trial q")
        if all(gcd(pow(base, (q-1)//p, q) - 1, q) == 1 for p in (2, *pair)):
            return base
    raise ArithmeticError("increase witness search")


def member(q, base, trial, excluded):
    """Walk the odd powers of a primitive ORDER-th root modulo q."""
    root = pow(base, (q-1)//ORDER, q)
    residue = root * pow(2, -40, q) % q
    step = root * root % q
    for _ in range(65536):
        r = LOW + (residue - LOW) % q
        residue = residue * step % q
        x = r << 40
        if r >= STOP or r % 3 == 0 or x in excluded:
            continue
        if all(pow(x, DEGREE, p) != p - 1 for p in trial):
            assert pow(x, DEGREE, q) == q-1
            return x
    return None


def witnesses(pair, trial, excluded, count):
    rows = []
    for j in range(1, 4097):
        q = ORDER * prod(pair) * j + 1
        if q <= STOP // 4 or not probable_prime(q):
            continue
        base = order_witness(q, pair)
        x = member(q, base, trial, excluded)
        if x is not None:
            rows.append((q, base, x))
            excluded.add(x)
        if len(rows) == count:
            return rows
    raise ArithmeticError("insufficient screened rows")


def character_matrix(ell, rows):
    matrix = []
    for q, base, x in rows:
        exponent = (q - 1) // ell
        assert pow(x, exponent, q) == pow(-1, exponent, q) == 1
        element = pow(base, exponent, q)
        logs = {pow(element, k, q): k for k in range(ell)}
        assert len(logs) == ell
        matrix.append([logs[pow(p, exponent, q)] for p in GENERATORS])
    return np.array(matrix, dtype=np.int64)


def check_rank(matrix, p):
    """Compute an inverse by elimination and verify it by exact multiplication."""
    rows, n = matrix.shape
    identity = np.eye(rows, dtype=np.int64)
    work = np.hstack([matrix, identity])
    rank = 0
    for j in range(n):
        pivots = np.flatnonzero(work[rank:, j])
        if not len(pivots):
            continue
        i = rank + pivots[0]
        work[[i, rank]] = work[[rank, i]]
        work[rank] = work[rank] * pow(int(work[rank, j]), -1, p) % p
        factors = work[:, j].copy()
        factors[rank] = 0
        work = (work - factors[:, None] * work[rank]) % p
        rank += 1
    if rank == n:
        assert np.array_equal((work[:n, n:] @ matrix) % p, identity[:n, :n])
    return rank


def possible_times(primes):
    """Solve z=2^(t-23) mod each ell, enumerating bounded z, not time."""
    tables = []
    for p in primes:
        n = next(k for k in range(1, p) if pow(2, k, p) == 1)
        tables.append((p, n, {pow(2, j, p): j for j in range(n)}))
    allowed = []
    limit = (1 << 37) // ORDER
    for z in range(1 - limit, limit):
        offset, period = 0, 1
        for p, order, logarithm in tables:
            if z % p not in logarithm:
                break
            difference = logarithm[z % p] - offset
            common = gcd(period, order)
            if difference % common:
                break
            modulus = order // common
            delta = difference // common * pow(period // common, -1, modulus) % modulus
            offset += period * delta
            period *= modulus
        else:
            for t in range(offset + 23, MAX_T + 1, period):
                assert all((pow(2, t, p) - z * ORDER) % p == 0 for p in primes)
                allowed.append((t, z))
    print("Period:", lcm(*(order for _, order, _ in tables)))
    print("Feasible pairs (t,z) from t=23:", sorted(allowed)[:40], "count:", len(allowed))
    return sorted(allowed)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, help="save the ordered q, base, x certificates")
    args = parser.parse_args()
    start = process_time()
    trial = progression_primes(ORDER, 1 << 38)
    excluded = algebraic_bases()
    digest = sha256()
    verified = []
    records = []
    for pair in PAIRS:
        count = len(GENERATORS)
        rows = witnesses(pair, trial, excluded, count + int(pair == (53, 59)))
        for q, base, x in rows:
            records.append(f"{q} {base} {x}\n")
        for q, base, x in rows[:count]:
            digest.update(f"{q} {base} {x}\n".encode("ascii"))
        for p in pair:
            rank = check_rank(character_matrix(p, rows[:count]), p)
            print("ell", p, "rank", rank, "largest q", rows[count-1][0])
            if rank == count:
                verified.append(p)
    assert digest.hexdigest() == "895e015a9cf269a920e1fc278a56639821c113e9a6ee4c1604c3aba77f51ebe3"
    original = possible_times(verified)
    assert len(original) == 84 and 59 not in verified
    updated_rank = check_rank(character_matrix(59, rows), 59)
    print("After row 98 for ell=59:", updated_rank, "new q:", rows[-1][0])
    if updated_rank == len(GENERATORS):
        possible_times(verified + [59])
    evidence = "".join(records).encode("ascii")
    print("All witness SHA-256:", sha256(evidence).hexdigest())
    if args.record:
        with args.record.open("xb") as stream:
            stream.write(evidence)
    print("Total CPU seconds:", process_time() - start)


if __name__ == "__main__":
    main()
