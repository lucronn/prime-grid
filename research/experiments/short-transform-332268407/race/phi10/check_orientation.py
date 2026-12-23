"""Validate the character, its prime controls, the order test and archive projections."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import comb, isqrt, prod
from pathlib import Path
from struct import unpack_from
import sys

from flint import arb, ctx, fmpz, fmpz_poly

from orientation import check_endpoint, seed, target_exponent
from uniform import M, full_order, prime_support

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from gfn_quartets import axes, candidate

# Small positive controls, including primes requiring an additional odd-order check.
CASES = {4: (104, 166, 202, 233, 323, 403, 589, 608),
         5: (8, 125, 241, 262, 310, 422, 889),
         6: (214, 224, 451, 452, 688)}


def polynomial_checks():
    z = fmpz_poly([0, 1])
    field = z**32 - z**24 + z**16 - z**8 + 1
    polynomial = 1 + z**4 - z**5 + z**6 + z**10
    assert (z**8+1)*field == z**40+1
    assert polynomial.resultant(field) == 3**8
    # Compute the relative norm in the real field over the trace at order 16.
    y = z**5 - 5*z**3 + 5*z
    real = (z**4-4*z**2+2)
    psi = (z**4-4*z**2+2)**4 - 5*(z**4-4*z**2+2)**2 + 5
    assert (1-z-y).resultant(psi) == 81
    delta = 1-z
    numerator = delta**5-5*delta**3+5*delta-z
    denominator = delta-(z**3-3*z)
    assert denominator.gcd(real).degree() == 0
    assert (numerator - 3*delta**2 * denominator) % real == 0
    return dict(real_norm=81, full_norm=3**8)


def independent_prime(base, m, n):
    """An order test on F=X(sqrt(X)-1) with a separate quadratic split check."""
    a = base**(m//2)
    x = a*a
    f = x*(a-1)
    # Factor a-1 as (base-1) times successive base^(2^j)+1.
    pieces = [base-1] + [base**(1 << j)+1 for j in range((m//2).bit_length()-1)]
    assert prod(pieces) == a-1
    primes = set()
    for part in [base, *pieces]:
        factors = fmpz(part).factor()
        assert prod(q**e for q, e in factors) == part
        for q, _ in factors:
            assert q.is_prime()
            primes.add(int(q))
    assert (n-1) % f == 0 and f**3 > n + f*f
    witnesses = {}
    for p in sorted(primes):
        for a0 in range(2, 100):
            v = pow(fmpz(a0), (n-1)//p, n)
            if pow(v, p, n) == 1 and (v-1).gcd(n) == 1:
                witnesses[str(p)] = a0
                break
        else:
            raise AssertionError("missing independent order witness")
    # Any split (1+iF)(1+jF) has i+j <= 1+ij < F.
    q = int((n-1)//f)
    total = q % f
    product = q // f
    disc = total*total-4*product
    assert total < 2 or disc < 0 or isqrt(disc)**2 != disc
    return witnesses


def prime_control(level, multiplier):
    h = 1 << level
    b = multiplier * 4*h
    m = h//2
    support = prime_support(b)
    odd = tuple(p for p in support if p > 2)
    d = prod(odd)
    x = fmpz(b)**m
    n = x*(x-1)*(x*x+1)+1
    evidence = independent_prime(b, m, n)
    # Direct exponent before reducing the target index, using ordinary integers.
    u = 1 if b % 3 == 1 else -1
    power = (3**(h//4)-1)//h
    target = (-u)*pow(b, -power, int(n)) % int(n)
    assert pow(b, target_exponent(b, level), int(n)) == target
    assert pow(target, h//2, int(n)) == n-1
    g = seed(b, level, n)
    assert pow(g, (n-1)//h, n) == target
    # An arbitrary H-th power multiplier preserves the oriented endpoint.
    first_misses = []
    for twist in range(1, 40):
        a = g * pow(fmpz(twist), h, n) % n
        w = pow(a, (n-1)//x, n)
        value = pow(w, x//(h*d), n)
        assert pow(value, d, n) == target
        defects = [p for p in odd if pow(w, x//p, n) == 1]
        oriented = check_endpoint(b, level, odd, n, value)
        assert oriented == full_order(w, n, x, support) == (not defects)
        if twist == 1:
            first_misses = defects
        if oriented:
            break
    else:
        raise AssertionError("no successful twist")
    return dict(level=level, base=b, bits=n.bit_length(), target_index=target_exponent(b, level),
                initial_misses=first_misses, twist=twist, independent_witnesses=evidence)


def composite_characters():
    # Full prime factorizations and direct local symbol multiplication.
    examples = []
    for b in (64, 128, 256, 320, 448, 512, 640, 704):
        x = b**8
        n = x**4-x**3+x*x-x+1
        factors = fmpz(n).factor()
        assert prod(p**e for p, e in factors) == n and len(factors) > 1
        total = 0
        for p, e in factors:
            assert p.is_prime()
            q = int(p)
            symbol = pow(seed(b, 4, q), (q-1)//16, q)
            j, = (j for j in range(0, 80, 5) if pow(b, j, q) == symbol)
            total += j*e
        assert total % 80 == target_exponent(b, 4)
        assert pow(seed(b, 4, n), (n-1)//16, n) != pow(b, total, n)
        examples.append(dict(base=b, target=total % 80, primes=[int(p) for p, _ in factors]))
    return examples


def project(b, q):
    # Compute the test on a known factor, without constructing a full candidate.
    h = 2*M
    assert fmpz(q).is_prime() and q % (5*h) == 1
    x = pow(b, M, q)
    assert (x**4-x**3+x*x-x+1) % q == 0
    g = seed(b, 21, q)
    assert g != 0
    residue = pow(b, M, h*(q-1))
    exponent, remainder = divmod(residue*(residue-1)*(residue*residue+1), h)
    assert not remainder
    # The same division by H via the base's power of two.
    a = (b & -b).bit_length()-1
    part = pow(b >> a, M, q-1)*pow(2, a*M-21, q-1)
    assert (part*(residue-1)*(residue*residue+1) - exponent) % (q-1) == 0
    actual = pow(g, exponent % (q-1), q)
    expected = pow(b, target_exponent(b, 21), q)
    assert pow(expected, M, q) == q-1 and actual != expected
    return actual, expected


def archive():
    report = json.loads((HERE/"paired/summary.json").read_bytes())["result"]
    values = axes()
    assert values == report["axes"] and report["m"] == M
    bits = sorted((x & -x).bit_length()-1 for x in values)
    assert sum(bits[:4]) >= 23 and all(x % 3 for x in values)
    minus = sum(x % 3 == 2 for x in values)
    plus = len(values)-minus
    by_sign = Counter()
    for k in range(5):
        by_sign["+" if k % 2 else "-"] += comb(minus, k)*comb(plus, 4-k)
    assert sum(by_sign.values()) == report["per_form"]
    raw = decompress((HERE/"paired/phi10.u32le.gz").read_bytes())
    assert sha256(raw).hexdigest() == report["results"]["10"]["sha256"]
    count = 0
    for i in range(0, report["per_form"], 2048):
        code, = unpack_from("<I", raw, 4*i)
        if code:
            project(candidate(values, i)["B"], 2*M*code+1)
            count += 1
    packed = json.loads((HERE/"deeper.json").read_bytes())["result"]
    deep = []
    for row in packed["deeper"]["factors"]:
        actual, expected = project(row["B"], row["q"])
        deep.append(dict(rank=row["rank"], q=row["q"], actual=actual, expected=expected))
    schedules = json.loads((HERE/"plans.json").read_bytes())["schedules"]
    for row in schedules:
        b = row["B"]
        assert b == candidate(values, row["rank"])["B"]
        j = target_exponent(b, 21)
        assert j == 738755 + (5*M if b % 3 == 1 else 0)
        d = prod(row["primes"])
        assert b == d << row["v2"] and len(set(row["primes"])) == 4
        # log2(N-1) differs from 4M log2(B) by less than 4/B^M.
        log2_power = (4*M*arb(b).log() - arb(2*M*d).log()) / arb(2).log()
        steps = (log2_power + arb(0, arb(2)**-100)).floor().unique_fmpz()
        assert steps == row["main_squares"]-20
        assert row["plain_suffix"]-20 == row["v2"]*M-21
    first = schedules[0]
    return dict(counts=dict(by_sign), min_v2=sum(bits[:4]), max_v2=sum(bits[-4:]),
                target_digit=target_exponent(2**23, 21), stride=2048,
                projections=count, deeper=deep, ranked_schedules=len(schedules),
                first_main_squares=first["main_squares"]-20)


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, --record for initial run only")
    ctx.prec = 200
    record = dict(norm=polynomial_checks(),
                  primes=[prime_control(s, d) for s, ds in CASES.items() for d in ds],
                  composites=composite_characters(), archive=archive())
    path = HERE/"orientation.json"
    if sys.argv[1:]:
        with path.open("x") as out:
            json.dump(record, out, indent=2)
            out.write("\n")
    assert json.loads(path.read_bytes()) == record
    print(len(record["primes"]), sum(row["twist"] > 1 for row in record["primes"]),
          len(record["composites"]), record["archive"])


if __name__ == "__main__":
    main()
