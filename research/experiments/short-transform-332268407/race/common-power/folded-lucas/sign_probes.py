"""Integer checks for the quantum sign-probe bound and query extraction."""

from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import sys
from time import perf_counter, process_time


HERE = Path(__file__).resolve().parent


def character_table(p):
    assert p % 24 == 7 and all(p % a for a in range(2, isqrt(p)+1))
    squares = {t*t % p for t in range(1, p)}
    return [0]+[1 if a in squares else -1 for a in range(1, p)]


def walsh(values):
    result = values.copy()
    width = 1
    while width < len(result):
        for start in range(0, len(result), 2*width):
            for j in range(start, start+width):
                a, b = result[j], result[j+width]
                result[j], result[j+width] = a+b, a-b
        width *= 2
    return result


def challenge(p, r):
    chi = character_table(p)
    labels = [0]*p
    for t in range(1, p):
        y = (t+r*r*pow(t, -1, p)) % p
        labels[y] += chi[t]
        assert chi[(y-2*r) % p] == chi[t] or t == r
    assert labels == [chi[(y-2*r) % p]+chi[(y+2*r) % p] for y in range(p)]
    return chi, labels


def moments(chi, labels, shifts):
    p = len(chi)
    weights = [0]*(1 << len(shifts))
    for y, weight in enumerate(labels):
        mask = sum((chi[(y-a) % p] < 0) << i for i, a in enumerate(shifts))
        weights[mask] += weight
    sums = walsh(weights)
    assert sums[0] == 0
    for mask, value in enumerate(sums):
        k = mask.bit_count()
        assert max(abs(value)-2*k, 0)**2 <= 4*k*k*p
    return sums


# Basis index layout: two address bits, enable, sign, unit.
DIMENSION = 32


def circuit(tables, replies, roots):
    """Unnormalized integer amplitudes for controlled XOR and Hadamard layers."""
    state = [0]*DIMENSION
    state[1] = 1
    norm = 1
    hit_mass = 0
    for j, table in enumerate(tables):
        state = walsh(state)
        norm *= DIMENSION
        hit_mass *= DIMENSION
        changed = [0]*DIMENSION
        for index, amplitude in enumerate(state):
            destination = index
            if index & 4:
                a = table[index & 3]
                destination ^= replies[a] << 3
                if a in roots:
                    hit_mass += amplitude**2
            # A conditional phase between queries.
            if (index+j) % 7 in (1, 4):
                amplitude = -amplitude
            changed[destination] += amplitude
        state = changed
        assert sum(v*v for v in state) == norm
    state = walsh(state)
    score = sum((-1 if i & 1 else 1)*v*v for i, v in enumerate(state))
    return score, hit_mass*DIMENSION


def circuit_check(p, r, slots, moving):
    chi, labels = challenge(p, r)
    roots = {2*r % p, -2*r % p}
    pool = [a for a in range(p) if a not in roots]
    tables = []
    for j in range(slots):
        start = 3*j if moving else 0
        tables.append([(-1)**j*2*r % p]+pool[start:start+3])
    shifts = sorted(set().union(*tables)-roots)
    m = len(shifts)
    norm = DIMENSION**(slots+1)
    scores = []
    for mask in range(2**m):
        answers = {a: 2+((mask >> i) & 1) for i, a in enumerate(shifts)}
        answers.update({a: 2 for a in roots})
        score, _ = circuit(tables, answers, roots)
        scores.append(score)
    coefficients = walsh(scores)
    assert sum(c*c for c in coefficients) <= (2**m*norm)**2
    degree = max((i.bit_count() for i, c in enumerate(coefficients) if c), default=0)
    assert degree <= 2*slots
    sums = moments(chi, labels, shifts)
    predicted = sum(a*b for a, b in zip(coefficients, sums))

    real = blind = filled = hits = 0
    for t in range(1, p):
        y = (t+r*r*pow(t, -1, p)) % p
        signs = {a: chi[(y-a) % p] for a in shifts+list(roots)}
        replies = {a: 2*(s != 0)+(s < 0) for a, s in signs.items()}
        score, mass = circuit(tables, replies, roots)
        real += chi[t]*score
        hits += mass
        replies.update({a: 2 for a in roots})
        blind += chi[t]*circuit(tables, replies, roots)[0]
        replies = {a: value or 2 for a, value in replies.items()}
        filled += chi[t]*circuit(tables, replies, roots)[0]
    assert predicted == filled*2**m
    assert abs(blind-filled) <= 4*m*norm
    assert (real-blind)**2 <= 16*slots*hits*norm*(p-1)
    return dict(p=p, root=r, slots=slots, moving=moving, degree=degree,
                truth_tables=2**m, score_changed=real != blind,
                random_query_hit=str(Fraction(hits, slots*norm*(p-1))))


def multiplicative():
    n = 55
    squares = {x*x % n for x in range(n)}
    assert 2 not in squares and 4 in squares

    def jacobi(x):
        if x % 5 == 0 or x % 11 == 0:
            return 0
        a = 1 if x % 5 in (1, 4) else -1
        b = 1 if x % 11 in (1, 3, 4, 5, 9) else -1
        return a*b

    assert all(jacobi(2*x) == jacobi(4*x) == jacobi(x) for x in range(n))
    return n


def bounds():
    data = json.loads((HERE/"sieve.json").read_bytes())
    assert 2**30 < data["k0"] < data["k0"]+data["stride"]*data["count"] < 2**31
    lower = data["m"]+30
    assert lower == 332_192_838
    # An elementary bound for e from the exponential series.
    assert 1+1+Fraction(1, 2)+Fraction(1, 6)+Fraction(5, 96) < Fraction(11, 4)
    assert 19**4 < 2*16**4 and 16**12 < 2**29*3**12
    limits = {28: None, 29: 40_900_000, 32: 18_440_000,
              64: 3_860_000, 128: 1_537_000}
    rows = []
    for bits, limit in limits.items():
        if bits == 28:
            log_bound = 2**27
        elif bits == 29:
            log_bound = 2**26+(29*limit+11)//12
        else:
            discount = {32: 23, 64: 21, 128: 20}[bits]
            assert 2*limit >= Fraction(11, 4)*2**discount
            log_bound = (bits-discount)*limit
        degree = 2*limit if limit else 2**bits
        assert 8*degree <= 2**31
        assert lower//2-log_bound-31 > 100_001
        rows.append(dict(address_bits=bits, maximum_queries=limit,
                         log2_walsh_l1_upper=log_bound))
    moving = 1_297_000
    assert moving < 2**127 and lower//2-128*moving-1-31 > 80_001
    assert 8*moving*2**128 < 2**153 and lower-153 > 100_001
    # sqrt(.9)-epsilon > .9486 in each row.
    assert (Fraction(9486, 10000)+Fraction(1, 2**20))**2 < Fraction(9, 10)
    assert Fraction(9486, 10000)**2/(16*limits[128]**2) > Fraction(238, 10**16)
    return dict(fixed=rows, moving_128_bit_queries=moving)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for the first run only")
    start, cpu = perf_counter(), process_time()
    count = 0
    for p in (7, 31, 79, 127, 223, 271):
        for r in (1, 2, 3):
            chi, labels = challenge(p, r)
            shifts = [a for a in range(p) if (a*a-4*r*r) % p][:9]
            count += len(moments(chi, labels, shifts))
    checks = [circuit_check(p, r, slots, moving)
              for p, r in ((31, 2), (79, 3))
              for slots in (1, 2, 3) for moving in (False, True) if slots > 1 or not moving]
    assert any(c["score_changed"] for c in checks)
    result = dict(moments=count, circuits=checks, multiplicative=multiplicative(),
                  bounds=bounds())
    path = HERE/"sign_probes.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(count, "moments and", sum(c["truth_tables"] for c in checks), "circuit tables")
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
