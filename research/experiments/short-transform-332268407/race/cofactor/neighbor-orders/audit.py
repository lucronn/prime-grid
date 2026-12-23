"""Find small-order prime factors of the archived cofactor neighbors.

Run nice -n 18 python3.13 -B audit.py to check the saved results offline.
Add --sources to recheck four rows against the November 2026 Cunningham table.

For prime p and 1 < f < M_p, f | M_p, write C=M_p/f. If 1 < d < p then
gcd(f, M_d)=1 because gcd(M_p,M_d)=1. So for sign s in {-1,1},

    gcd(C+s, M_d) = gcd(2^(p mod d) - 1 + s*f, M_d).

Every base-2 prime in the Cunningham table divides M_d for some d<6000.
The scan includes *all* orders in that range. A prime found once is tested
at its full multiplicity in C+s even if the power has a larger order.

No Mersenne number M_d > f divides C-1 or C+1, even beyond the scan.
Let r=p mod d. The minus case would require 2^r = f+1 modulo M_d,
so f = 2^r - 1, impossible since 1 < f < M_p and p is prime. The plus
case would require 2^r = 1-f modulo M_d, hence f = 2^d - 2^r, even for
r > 0 and equal to M_d for r=0. We also test every Mersenne prime <= f.
"""
from collections import Counter
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import sys
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from proof_cost import analyze, records, valuation

LIMIT = 6000
TABLE = "https://homes.cerias.purdue.edu/~ssw/cun/pmain1126a.txt"
TABLE_HASH = "5a917968983744c9eaba595a553b4867952e06ee1ad78eb5dc30c8cb3d278670"
# Prime -> (one-based source line, exponent n, sign in 2^n +/- 1, source row).
CITATIONS = {
    20959: (269, 499, -1, "499   20959.1998447222711143545931606352264121.P113"),
    12841: (292, 535, -1, "535  (5,107) 12841.95231.879622391.331343920853356078376431."),
    47737: (387, 663, -1, "663  (3,13,17,39,51,221) 47737."),
    15493: (4530, 2582, 1, "2582L (2) 15493.5024694586458429351986046167371826130316951956646312584533.C327"),
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_table(fetch):
    if fetch:
        with urlopen(TABLE, timeout=25) as response:
            data = response.read(1_200_000)
        require(sha256(data).hexdigest() == TABLE_HASH, "Cunningham table changed")
        lines = data.decode("latin1").splitlines()
    for prime, (line, exponent, sign, literal) in CITATIONS.items():
        require((pow(2, exponent, prime) + sign) % prime == 0, "table divisor")
        require(f" {prime}." in literal, "source row")
        if fetch:
            require(lines[line-1].strip() == literal, "source line mismatch")


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def mersenne_primes(max_bits):
    # Lucas-Lehmer gives an exhaustive list below the largest archived f.
    yield 3
    for d in range(3, max_bits+1, 2):
        if is_prime(d):
            modulus = (1 << d) - 1
            state = 4
            for _ in range(d-2):
                state = (state*state-2) % modulus
            if state == 0:
                yield modulus


def scan(p, f):
    covered = {"minus": 1, "plus": 1}
    for d in range(2, LIMIT):
        modulus = (1 << d) - 1
        small = (1 << (p % d)) - 1
        for side, value in [("minus", small-f), ("plus", small+f)]:
            common = gcd(modulus, value)
            if common > 1:
                covered[side] = lcm(covered[side], common)
    return covered


def controls():
    count = 0
    for p, f in [(11, 23), (23, 47), (29, 233*1103), (37, 223)]:
        cofactor, remainder = divmod((1 << p)-1, f)
        require(remainder == 0 and 1 < cofactor, "invalid small control")
        for d in range(2, p):
            modulus = (1 << d)-1
            for sign in (-1, 1):
                direct = gcd(cofactor+sign, modulus)
                short = gcd((1 << (p % d))-1+sign*f, modulus)
                require(direct == short, "small-order mismatch")
                require(modulus <= f or direct < modulus, "large Mersenne divisor")
                count += 1
    return count


def audit():
    old = (HERE.parent/"proof_cost.json").read_bytes()
    groups = json.loads(old)
    ll = records["lucas_lehmer"]
    roster = {"screened": records["results"] + ll["results"], "remaining": ll["outside_method"]}
    require([len(roster[key]) for key in ("screened", "remaining")] == [34, 16], "inventory")
    members = [r for rows in groups.values() for r in rows]
    require(len({r["p"] for r in members}) == len(members) == 50, "duplicate or missing parent")
    largest = max(int(r["divisor"]).bit_length() for r in members)
    mersennes = list(mersenne_primes(largest))
    occurrences = Counter()
    extras = []
    sizes = {}
    for group, rows in groups.items():
        require([r["p"] for r in rows] == [r["p"] for r in roster[group]], "wrong group")
        maximum = {"minus": 0, "plus": 0}
        for row in rows:
            p, f = row["p"], int(row["divisor"])
            require(is_prime(p) and p > LIMIT and 1 < f and f.bit_length() < p, "theorem hypotheses")
            require(pow(2, p, f) == 1, "parent divisor mismatch")
            require(row == json.loads(json.dumps(analyze(p))), "baseline mismatch")
            factors = scan(p, f)
            for side, sign in [("minus", -1), ("plus", 1)]:
                powers = row[side]["prime_powers"]
                known = prod(int(q)**v for q, v in powers.items())
                for q in mersennes:
                    present = valuation(p, f, sign, q)
                    require(present == powers.get(str(q), 0), "new Mersenne factor")
                    if present:
                        require(q <= f and factors[side] % q == 0, "Mersenne check failed")
                        occurrences[str(q)] += 1
                extra = factors[side] // gcd(factors[side], known)
                if extra > 1:
                    # For this snapshot each nontrivial remainder is a single prime.
                    require(is_prime(extra), "new residual needs factorization")
                    order = next(d for d in range(2, LIMIT) if pow(2, d, extra) == 1)
                    power = valuation(p, f, sign, extra)
                    require(power > 0, "missing new factor")
                    known *= extra**power
                    entry = dict(group=group, p=p, side=side, prime=extra, order=order,
                                 valuation=power, old_bits=row[side]["bits"], new_bits=known.bit_length())
                    if extra in CITATIONS:
                        entry["cunningham_line"] = CITATIONS[extra][0]
                    extras.append(entry)
                require((pow(2, p, f*known)-1+sign*f) % (f*known) == 0, "combined product")
                maximum[side] = max(maximum[side], known.bit_length())
        minimum = min(r["cofactor_bits"] for r in rows)
        sizes[group] = dict(cofactors=len(rows), max_known_bits=maximum, min_cofactor_bits=minimum,
                            pocklington_min_bits=(minimum+1)//2)
    require(set(CITATIONS) <= {hit["prime"] for hit in extras}, "table witness absent")
    return dict(input_sha256=sha256(old).hexdigest(), order_exclusive=LIMIT, small_controls=controls(),
                table=TABLE, table_sha256=TABLE_HASH, groups=sizes, new_factors=extras,
                largest_divisor_bits=largest, mersenne_exponents=[q.bit_length() for q in mersennes],
                mersenne_occurrences=dict(occurrences))


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--record"], ["--sources"]), "usage: audit.py [--record | --sources]")
    check_table("--sources" in sys.argv)
    result = audit()
    path = HERE/"result.json"
    if "--record" in sys.argv:
        with path.open("x") as out:
            json.dump(result, out, indent=2)
            out.write("\n")
    require(result == json.loads(path.read_bytes()), "saved results differ")
    print(len(result["new_factors"]), "extra neighbor factors", result["groups"])
    print("Mersenne prime occurrences", result["mersenne_occurrences"])
