"""Offline aggregate controls and sparse recovery for the Riesel block."""

from math import comb, exp, isqrt, log, log1p
from pathlib import Path
import json
import sys

from flint import ctx, fmpz_mod_ctx, fmpz_mod_mat, fmpz_mod_poly_ctx


HERE = Path(__file__).resolve().parent
ELL = 1_000_000_289
Q = 2*ELL + 1
FIELD = fmpz_mod_ctx(ELL)
POLYS = fmpz_mod_poly_ctx(ELL)
MAX_HITS = 4
COUNT = 2*MAX_HITS
M = 332_192_808
K0 = (1 << 30) + 1
WIDTH = 1 << 27


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def affine(m, k, length):
    """Check the block inequalities and absence of zero or trivial weights."""
    last = k + 6*(length-1)
    assert m >= 4 and m % 2 == 0 and k > 0 and k % 6 == 5 and 0 < length < ELL
    assert (last+1).bit_length() <= m  # last <= 2^m - 2
    power = pow(2, m, Q)
    a, b = (power*k - 1) % Q, 6*power % Q
    inv = pow(b, -1, Q)
    preimages = [(v-a)*inv % Q for v in (0, 1, -1)]
    opposite = -2*a*inv % Q
    assert min(preimages) >= length and opposite > 2*(length-1)
    return dict(m=m, k=k, length=length, a=a, b=b, inverse=inv,
                forbidden_0_1_minus1=preimages, opposite_sum=opposite)


def ap_sums(first, step, terms):
    """Sum powers zero through seven on the arithmetic progression in F_ell."""
    if terms == 1:
        return [pow(first, t, ELL) for t in range(COUNT)]
    sums = []
    for t in range(COUNT):
        previous = sum(comb(t+1, v) * sums[v] for v in range(t))
        sums.append((pow(terms, t+1, ELL) - previous) * pow(t+1, -1, ELL) % ELL)
    return [sum(comb(t, v)*pow(first, t-v, ELL)*pow(step, v, ELL)*sums[v]
                for v in range(t+1)) % ELL for t in range(COUNT)]


def mobius(limit):
    values = [1]*(limit+1)
    composite = bytearray(limit+1)
    for p in range(2, limit+1):
        if composite[p]:
            continue
        for d in range(p, limit+1, p):
            values[d] = -values[d]
            composite[d] = 1
        for d in range(p*p, limit+1, p*p):
            values[d] = 0
    return values


def aggregate_small(block):
    """Calculate products by divisor progressions independently of primality."""
    m, k, length = block["m"], block["k"], block["length"]
    largest = ((k+6*(length-1)) << m)-1
    mu = mobius(largest)
    products = [1]*COUNT
    nonempty = multiple = 0
    for d in range(5, largest+1, 2):
        if d % 3 == 0 or not mu[d]:
            continue
        first = (pow(2, -m, d) - k)*pow(6, -1, d) % d
        if first >= length:
            continue
        terms = 1 + (length-1-first)//d
        nonempty += 1
        multiple += terms > 1
        sums = ap_sums(first, d, terms)
        for t, total in enumerate(sums):
            assert sum(j**t for j in range(first, length, d)) % ELL == total
            products[t] = products[t] * pow(d*d, -mu[d]*total % ELL, Q) % Q
    return products, dict(largest=largest, nonempty=nonempty, multi_index=multiple)


def from_indices(block, hits):
    """Independent expected products, also used for planted full-width supports."""
    values = [1]*COUNT
    for j in hits:
        assert 0 <= j < block["length"]
        n = ((block["k"]+6*j)*pow(2, block["m"], Q)-1) % Q
        for t in range(COUNT):
            values[t] = values[t]*pow(n, 2*j**t, Q) % Q
    return values


def singleton(block, first_product):
    root = pow(first_product, (Q+1)//4, Q)
    assert root*root % Q == first_product
    for signed in (root, -root):
        j = (signed-block["a"]) * block["inverse"] % Q
        if j < block["length"]:
            return j
    return None


class Logs:
    """Baby steps and giant steps for the fixed order-ell group."""
    def __init__(self):
        self.width = isqrt(ELL) + 1
        self.baby = {}
        x = 1
        for j in range(self.width):
            self.baby[x] = j
            x = 4*x % Q
        self.step = pow(x, -1, Q)

    def read(self, value):
        x = value
        for i in range(self.width):
            if x in self.baby:
                result = (i*self.width + self.baby[x]) % ELL
                assert pow(4, result, Q) == value
                return result
            x = x*self.step % Q
        raise ValueError("outside the square subgroup")


def recover(block, products, logs):
    moments = [logs.read(value) for value in products]

    def hankel(h):
        return fmpz_mod_mat([moments[i:i+h] for i in range(h)], FIELD)

    h = hankel(MAX_HITS).rank()
    result = []
    if h:
        matrix = hankel(h)
        if matrix.rank() != h:
            return None
        rhs = fmpz_mod_mat([[-moments[h+i]] for i in range(h)], FIELD)
        coeffs = [int(v) for v in matrix.solve(rhs).entries()]
        roots = POLYS(coeffs + [1]).roots()
        result = sorted(int(x) for x, _ in roots)
        if len(result) != h or result[-1] >= block["length"]:
            return None
    if from_indices(block, result) != products:
        return None
    return result


def small(logs):
    cases = []
    for m, k, length in ((6,5,10), (8,11,7), (8,5,8), (8,5,13),
                         (8,5,14), (8,5,16), (8,5,24), (8,5,42), (10,5,17)):
        block = affine(m, k, length)
        products, stats = aggregate_small(block)
        hits = [j for j in range(length) if prime(((k+6*j) << m)-1)]
        assert products == from_indices(block, hits)
        decoded = recover(block, products, logs)
        if len(hits) <= MAX_HITS:
            assert decoded == hits
        if len(hits) == 1:
            assert singleton(block, products[0]) == hits[0]
        cases.append(dict(m=m, k=k, length=length, hits=hits, products=products,
                          recovered=decoded, **stats))
    assert set(range(MAX_HITS+1)) <= {len(row["hits"]) for row in cases}
    return cases


def planted(block, logs):
    cases = []
    for hits in ([], [0], [WIDTH-1], [0, 9], [0, WIDTH-1], [7, 8, 9],
                 [0, 1, WIDTH//2, WIDTH-1], [11, 37, 103, 911, 8128]):
        products = from_indices(block, hits)
        decoded = recover(block, products, logs)
        single = singleton(block, products[0])
        if len(hits) <= MAX_HITS:
            assert decoded == hits
        if len(hits) == 1:
            assert single == hits[0]
        if hits == [0, 9]:
            assert single == 76_932_989
            assert from_indices(block, [single])[0] == products[0]
        cases.append(dict(planted=hits, products=products, recovered=decoded, singleton=single))
    return cases


def model(height):
    probability = 3/(height*log(2))
    log_miss = log1p(-probability)
    half = WIDTH//2
    single = half*probability*exp((half-1)*log_miss)
    sparse = sum(comb(WIDTH, j)*probability**j*exp((WIDTH-j)*log_miss)
                 for j in range(1, MAX_HITS+1))
    return dict(bits=height, per_position=probability, half_single=single,
                any_half_single=1-(1-single)**2, one_to_four=sparse,
                any_prime=1-exp(WIDTH*log_miss))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions and pass --record or no option")
    ctx.threads = 1
    assert prime(ELL) and prime(Q) and pow(4, ELL, Q) == 1
    target = affine(M, K0, WIDTH)
    logs = Logs()
    assert ap_sums(13, 29, 0) == [0]*COUNT
    checks = small(logs)
    last_k = K0 + 6*(WIDTH-1)
    assert 2**30 < K0 <= last_k < 2**31
    result = dict(ell=ELL, q=Q, target=target, baby_steps=logs.width, small=checks,
                  small_positions=sum(row["length"] for row in checks),
                  synthetic=planted(target, logs), model=[model(M+30), model(M+31)],
                  scan_more_than_two_to=M+28)
    path = HERE / "result.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(result, output, indent=2)
            output.write("\n")
    assert json.loads(path.read_bytes()) == result
    print(result["small_positions"], [r["multi_index"] for r in checks], result["model"])


if __name__ == "__main__":
    main()
