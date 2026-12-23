"""A weight-two divisor-sum detector for the saved 62-row grid."""
from hashlib import sha256
from math import gcd, isqrt, prod
from statistics import median
from time import process_time

from flint import ctx, fmpz
import numpy as np

from grid_radial_common import scales
from grid_radial_common_density import N
from grid_radial_screen import RESIDUES, choose_rows
from grid_radial_step import FILE, SIZE, SIZES, check
from grid_radial_walk import PROOF_DIGEST, ROW_DIGEST
from grid_radial_walk_extend import PACKED
from grid_strip_holdout import small_primes


MASK_DIGEST = "7dd2ff722f2a0c28da39768a6438154bf745b5896a15fe3776630a404d2e2199"
LEVELS = [p for p in small_primes(337) if p > 70 and p % 4 == 1]


def witness_field():
    """The two odd factors of r-1 exceed every possible local exponent plus one."""
    records = FILE.read_bytes()
    assert sha256(records).hexdigest() == PROOF_DIGEST
    record = records[23*SIZE:24*SIZE]
    seed = int.from_bytes(record[1:5], "big")
    assert record[0] & 8 and fmpz(seed).is_prime()
    r = int(check(record, {seed}))
    s = int.from_bytes(record[-sum(SIZES[-2:]): -SIZES[-1]], "big")
    t, rem = divmod(r-1, 2*s)
    assert not rem and fmpz(t).is_prime()
    assert (r.bit_length(), s.bit_length(), t.bit_length()) == (512, 176, 336)
    assert min(s, t) > N+45

    # For d=2jr±1, sum 1/d <= (1+log(sqrt(H)))/(r-1).
    # The entire endpoint allowance is below 1/(r-1) since M > 2^221245904.
    assert (N+44)//2+1 < 221_245_904
    assert 57_074_844*(20+7*((N+44)//2))*(1 << 458) < 10*(r-1)
    print("Record 23, r", r)
    print("r-1 = 2 times", s, "times", t)
    return r


def character(level):
    """Legendre symbol at an odd prime, including the zero entry."""
    table = [-1]*level
    for n in range(1, level):
        table[n*n % level] = 1
    table[0] = 0
    return table


def cover():
    """Assign each surviving position to the first character giving minus one."""
    assert sha256(RESIDUES.read_bytes()).hexdigest() == ROW_DIGEST
    rows = choose_rows()
    raw = PACKED.read_bytes()
    assert sha256(raw).hexdigest() == MASK_DIGEST
    words = np.frombuffer(raw, dtype="<u8").copy()
    values = np.array(scales(), dtype=np.uint64)
    bits = np.array([1 << j for j in range(len(rows))], dtype=np.uint64)
    assert len(words) == len(values) and int(words.max()) < 1 << len(rows)
    groups = []
    for level in LEVELS:
        coeffs = np.array([int(u % level) for u in rows])
        residues = (1+np.arange(level)[:, None]*coeffs) % level
        symbols = np.array(character(level))[residues]
        masks = (symbols == -1).astype(np.uint64) @ bits
        chosen = words & masks[values % level]
        groups.append(int(np.bitwise_count(chosen).sum()))
        words ^= chosen
    assert not words.any() and sum(groups) == 9_975_704
    print("Disjoint groups", list(zip(LEVELS, groups, strict=True)))


def paired(n, table, r):
    """All label pairs d,n/d combine to one weight independent of n."""
    level = len(table)
    assert n % r == 1 and table[n % level] == -1
    return sum(table[d % level]*(d-pow(d, -1, r))
               for d in range(1, isqrt(n)+1) if n % d == 0) % r


def lambert(limit, table, r):
    """Compute all coefficients through limit by summing geometric series."""
    terms = [0]*(limit+1)
    for d in range(1, limit+1):
        weight = d*table[d % len(table)] % r
        for n in range(d, limit+1, d):
            terms[n] += weight
    return [x % r for x in terms]


def local(n, table, r):
    answer = 1
    for p, e in fmpz(n).factor():
        ratio = int(p)*table[int(p) % len(table)] % r
        answer *= sum(pow(ratio, j, r) for j in range(e+1))
    return answer % r


def read(items, r):
    """Constant term and two first derivatives locate a singleton zero."""
    constant, derivative, weighted = 1, 0, 0
    for rank, value in items:
        derivative = (value*derivative+constant) % r
        weighted = (value*weighted+rank*constant) % r
        constant = value*constant % r
    if constant:
        return "empty", None
    if derivative:
        return "single", weighted*pow(derivative, -1, r) % r
    return "multiple", None


def grouped(r, active):
    """Traverse each possible small divisor once and update all matching positions."""
    result = {}
    for k in range(1, 25):
        for a in range(1, 17):
            if 1+2*r*k*a in active:
                result[k, a] = 0
    for d in range(2, isqrt(max(active))+1):
        if d % r == 0:
            continue
        weight = (d-pow(d, -1, r)) % r
        if not weight:
            continue
        for k in range(1, 25):
            step = 2*r*k
            if gcd(step, d) != 1:
                continue
            for a in range(pow(-step, -1, d), 17, d):
                n = 1+step*a
                if n >= d*d and n in active:
                    table = active[n]
                    result[k, a] += weight*table[d % len(table)]
    return [value % r for value in result.values()]


def controls():
    r = 47
    labels = [1+2*r*k*a for k in range(1, 25) for a in range(1, 17)]
    assert 2**22 > max(labels) and (r-1)//2 == 23
    active = {}
    answers = {}
    for level in LEVELS:
        table = character(level)
        targets = {n for n in labels if n not in active and table[n % level] == -1}
        if not targets:
            continue
        series = lambert(max(targets), table, r)
        for n in targets:
            active[n] = table
            answers[n] = series[n]
            assert series[n] == paired(n, table, r) == local(n, table, r)
    assert all(n in answers or isqrt(n)**2 == n for n in labels)
    chosen = [n for n in labels if n in answers]
    assert grouped(r, active) == [answers[n] for n in chosen]
    primes = [n for n in chosen if fmpz(n).is_prime()]
    false_hits = [n for n in chosen if not fmpz(n).is_prime() and not answers[n]]
    assert all(not answers[n] for n in primes)
    for n in false_hits:
        assert any(n % d == 0 and d % r in (1, r-1) for d in range(2, isqrt(n)+1))
    print("Covered, distinct, primes, composite zeros", len(chosen), len(active),
          len(primes), len(false_hits))

    # Both signs are needed. Without the condition on r-1 other ratios can vanish.
    for n in (281*563, 283*659):
        assert paired(n, character(5), r) == local(n, character(5), r) == 0
    assert paired(3**2*29, character(37), 13) == 0
    assert all(p % 13 not in (1, 12) for p in (3, 29))

    subset = primes[:3]+[n for n in chosen if answers[n]][:9]
    kinds = {"empty": 0, "single": 0, "multiple": 0}
    for mask in range(1 << len(subset)):
        items = [(i, answers[n]) for i, n in enumerate(subset) if mask >> i & 1]
        kind, rank = read(items, r)
        zeros = [i for i, value in items if value == 0]
        assert (kind == "empty") == (not zeros)
        assert (kind == "single") == (len(zeros) == 1)
        assert rank == (zeros[0] if len(zeros) == 1 else None)
        assert bool(prod(a for _, a in items) % r) == (not zeros)
        kinds[kind] += 1
    print("Subsets", kinds)
    for method in ("paired", "grouped", "FLINT"):
        times = []
        for _ in range(7):
            start = process_time()
            if method == "paired":
                found = [n for n in chosen if paired(n, active[n], r) == 0]
            elif method == "grouped":
                found = [n for n, value in zip(chosen, grouped(r, active), strict=True) if not value]
            else:
                found = [n for n in chosen if fmpz(n).is_prime()]
            times.append(process_time()-start)
            assert sorted(found) == sorted(primes+(false_hits if method != "FLINT" else []))
        print(method, "median CPU ms", 1000*median(times))


def suffix_controls():
    """Distinguish suffix pairs at promised inputs by a local zero and a nonzero."""
    r, level, c = 47, 73, 95
    period = 2*r*level
    table = character(level)
    assert c % r == 1 and table[c % level] == -1
    checks = 0
    for base, start in ((2, 7), (47, 2)):
        assert base**start > c and gcd(c, base) == 1
        for e in range(start, start+4):
            for f in range(start, e):
                h = next(x for x in range(r-1, 10000, r) if fmpz(x).is_prime()
                         and table[x % level] == 1 and (base**(e-f)-1) % x
                         and gcd(x, c*period*base) == 1)
                k0 = period*((h-c)*pow(period*base**f, -1, h*h) % (h*h))
                modulus = base**e*period*h*h
                p = next(x for x in range(2, 10000, r) if fmpz(x).is_prime()
                         and table[x % level] == 1 and gcd(x, modulus) == 1)
                first = (c+base**e*k0)*pow(p, -1, modulus) % modulus
                q = next(x for x in range(first, first+1000*modulus, modulus)
                         if x != p and fmpz(x).is_prime())
                k, rem = divmod(p*q-c, base**e)
                assert k > 0 and rem == 0 and k % period == 0
                other = c+base**f*k
                assert other % (h*h) == h and (h+1) % r == 0
                assert local(p*q, table, r) == 3*pow(2, -1, r) % r
                assert local(other, table, r) == 0
                checks += 1
    print("Distinct suffix witnesses", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    witness_field()
    cover()
    controls()
    suffix_controls()
