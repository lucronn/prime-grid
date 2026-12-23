"""Check a cubic certificate and a published weighting on archived Mersenne exponents."""

import csv
import gzip
from hashlib import sha256
import json
from math import comb, exp, expm1, fsum, gcd, isclose, isqrt, log, log1p, prod
from pathlib import Path
import re
import sys
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mod_poly_ctx
import numpy as np

HERE = Path(__file__).resolve().parent
SNAPSHOT = HERE.parents[3]/"prime-candidate-shortcut/20261215"
sys.path.insert(0, str(Path.home()/"Projects/eff-prime-search"))
from rank_public_effort import CURRENT, GAMMA, MAXIMUM, MINIMUM, exponent_sieve, pm1_model

# Dominguez (2026), arXiv:2603.08994v8, eqs. 36-37 and Appendix A.13.
THETA = 0.593255130346
BETA = 0.642691262463
BOUNDARY = 1.071704
YEAR = 365*86400
COST = 2_256_001
BUDGET = YEAR//COST


def divisor_max(limit):
    """Minimal representative of each prime-factor multiplicity pattern."""
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)
    assert prod(primes) > limit

    def visit(index, cap, n, divisors):
        best = (divisors, -n)
        for e in range(1, cap+1):
            n *= primes[index]
            if n > limit:
                break
            best = max(best, visit(index+1, e, n, divisors*(e+1)))
        return best

    d, negative = visit(0, limit.bit_length(), 1, 1)
    return d, -negative


def ceiling():
    d, n = divisor_max(10**9-1)
    assert d == fmpz(n).divisor_sigma(0)
    count, first = max((int(fmpz(k).divisor_sigma(0)), -k) for k in range(1, 50_001))
    assert divisor_max(50_000) == (count, -first)
    upper = 1-THETA+THETA*d/log(MINIMUM)
    lower = 1-THETA+THETA*4/log(10**9)
    print("Max tau and smallest attaining", d, n)
    assert BETA*upper < 26.38 and upper/lower < 78.74
    print("Decade and arbitrary subset ceilings", BETA*upper, upper/lower)
    print("Raw per-test upper model", BETA*upper*exp(GAMMA)*log(MINIMUM)/(MINIMUM*log(2)))


def divisor_counts(exponents):
    """Segmented factorization of p-1 at all prime exponents in the interval."""
    left = exponents-1
    tau = np.ones(len(left), dtype=np.int64)
    lookup = np.full(MAXIMUM-MINIMUM+1, -1, dtype=np.int32)
    lookup[exponents-MINIMUM] = np.arange(len(left))
    for q in range(2, isqrt(MAXIMUM)+1):
        if not fmpz(q).is_prime():
            continue
        labels = lookup[(1-MINIMUM)%q::q]
        labels = labels[labels >= 0]
        multiplicity = np.ones(len(labels), dtype=np.int64)
        while len(labels):
            left[labels] //= q
            multiplicity += 1
            higher = left[labels]%q == 0
            tau[labels[~higher]] *= multiplicity[~higher]
            labels, multiplicity = labels[higher], multiplicity[higher]
    tau[left > 1] *= 2
    return dict(zip(exponents.tolist(), tau.tolist()))


def high(p, tau):
    return log(tau[p])/log(log(p)) >= BOUNDARY


def weight(p, tau):
    return 1-THETA+THETA*tau[p]/log(p)


def report(tau):
    summary = json.loads((SNAPSHOT/"effort-ranking.json").read_bytes())
    raw = gzip.decompress((SNAPSHOT/summary["input"]).read_bytes())
    table = SNAPSHOT/"pm1prob.c"
    assert sha256(raw).hexdigest() == summary["report_sha256"]
    assert sha256(table.read_bytes()).hexdigest() == summary["pm1_source_sha256"]
    assert len(tau) == summary["prime_exponents_in_interval"]
    survival = pm1_model(table)
    baseline = {}
    for row in csv.DictReader(raw.decode().splitlines()):
        p, b = int(row["Exponent"]), int(row["TF"])
        assert p in tau and p not in baseline and not row["LL status"] and not row["PRP status"]
        b1 = int(row["P-1 B1"] or 0)
        b2 = int(row["P-1 B2"] or b1)
        baseline[p] = exp(GAMMA)*b/(p*survival(p, b, b1, b2))
    assert len(baseline) == summary["rows"] == 60_057
    recorded = json.loads((HERE.parents[1]/"quartets/odds/result.json").read_bytes())["mersenne"]
    assert isclose(fsum(baseline.values()), recorded["rough_expected"], rel_tol=1e-13)
    return baseline


def snapshot_scores(tau, base):
    """Conserve the previous expected count on the selected snapshot."""
    total = fsum(base.values())
    raw = {p: prob*weight(p, tau) for p, prob in base.items()}
    scale = total/fsum(raw.values())
    model = {p: scale*v for p, v in raw.items()}
    assert isclose(fsum(model.values()), total, rel_tol=1e-14)
    print("Pool expected count and calibration", total, scale)
    high_set = [p for p in base if high(p, tau)]
    print("Higher S size, shares of baseline and adjusted weight", len(high_set),
          fsum(base[p] for p in high_set)/total, fsum(model[p] for p in high_set)/total)
    for name, prob in (("baseline", base), ("adjusted", model)):
        order = sorted(prob, key=prob.get, reverse=True)
        leader = order[0]
        print(name, "leader, tau, estimate, individual gain", leader, tau[leader],
              prob[leader], prob[leader]/base[leader])
        print(name, "current tau, score, rank", tau[CURRENT], prob[CURRENT], order.index(CURRENT)+1)
        for budget in (BUDGET-1, BUDGET, 100, 1_000, len(order)):
            selected = order[:budget]
            upper = fsum(prob[p] for p in selected)
            independent = -expm1(fsum(log1p(-prob[p]) for p in selected))
            print(name, "budget, union bound, independence", budget, upper, independent)
    print("Maximum label multiplier", max(model[p]/base[p] for p in base))


def deep_check(tau, base):
    """Do proposed higher-S exponents survive the previously tabulated factor block?"""
    deep = json.loads((SNAPSHOT/"deep-screen.json").read_bytes())
    block = [p for p in tau if deep["lo"] <= p <= deep["hi"]]
    found = set()
    for item in deep["sources"]:
        page = gzip.decompress((SNAPSHOT/item["file"]).read_bytes())
        assert sha256(page).hexdigest() == item["sha256"]
        body = re.search(r"<pre [^>]+>(.*?)</pre>", page.decode(), re.S)[1]
        for row in csv.DictReader(body.strip().splitlines()):
            p, q = int(row["Exponent"]), int(row["Factor"])
            assert 1 < q and q.bit_length() < p and (q-1)%(2*p) == 0 and pow(2, p, q) == 1
            found.add((p, q))
    excluded = {p for p, q in found}
    small = {p for p, q in found if q < 1 << 81}
    survivors = set(base).intersection(block)
    assert len(found) == deep["verified_factors"] and len(small) == 1_110
    assert len(survivors) == 628 and len(block) == 1_769
    assert survivors.isdisjoint(excluded) and survivors | excluded == set(block)
    selected = {p for p in block if high(p, tau)}
    for name, group in (("higher", selected), ("lower", set(block)-selected)):
        print(name, "total, TF removals, extra, survivors, fraction", len(group), len(group & small),
              len(group & (excluded-small)), len(group & survivors), len(group & survivors)/len(group))
    k = len(selected & survivors)
    n, m, draws = len(block), len(survivors), len(selected)
    tail = sum(comb(m, j)*comb(n-m, draws-j) for j in range(k, min(m, draws)+1))/comb(n, draws)
    print("Upper hypergeometric reference", tail)


ONE = (1, 0, 0)


def eisenstein(z, w):
    """Multiply two pairs in Z[u] where u^2+u+1 vanishes."""
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c-b*d


def norm(z):
    a, b = z
    return a*a-a*b+b*b


def parameters(e):
    """Small controls use single-step lifting and multiplication."""
    r, q, alpha = 4, 7, (3, 1)
    for _ in range(e-1):
        q *= 7
        r = (r-(r*r+r+1)*pow(2*r+1, -1, q)) % q
        alpha = eisenstein(alpha, (3, 1))
    assert norm(alpha) == q and (r*r+r+1)%q == 0 and r%7 == 4
    return r, q, alpha


def quotient(n, q, alpha):
    a, b = alpha
    x, y = eisenstein((n, -1), (a-b, -b))
    assert x%q == y%q == 0
    delta = (x//q, y//q)
    assert eisenstein(delta, alpha) == (n, -1)
    return delta


class Cubic:
    """The simplest cubic T^3-m*T^2-(m+3)*T-1, with F(T)=-1/(1+T)."""

    def __init__(self, n, m):
        self.n, self.m = n, m

    def mul(self, x, y):
        a, b, c = x
        h, j, k = y
        m, n = self.m, self.n
        fourth = c*k
        third = b*k+c*j+m*fourth
        return ((a*h+third)%n,
                (a*j+b*h+(m+3)*third+fourth)%n,
                (a*k+b*j+c*h+m*third+(m+3)*fourth)%n)

    def auto(self, x):
        a, b, c = x
        m, n = self.m, self.n
        return ((a-2*b+(2-m)*c)%n, (-(m+1)*b-(m*m+m+1)*c)%n, (b+m*c)%n)

    def conjugate(self, x):
        f = self.auto(x)
        return self.mul(f, self.auto(f))

    def power(self, x, k):
        out = ONE
        while k:
            if k & 1:
                out = self.mul(out, x)
            x = self.mul(x, x)
            k >>= 1
        return out

    def tandem(self, x, pair):
        """Simultaneously raise x and F(x) to signed powers from the pair."""
        a, b = pair
        y = self.auto(x)
        if a < 0:
            x = self.conjugate(x)
        if b < 0:
            y = self.conjugate(y)
        a, b = abs(a), abs(b)
        table = (ONE, x, y, self.mul(x, y))
        t = ONE
        for bit in reversed(range(max(a.bit_length(), b.bit_length()))):
            t = self.mul(t, t)
            entry = ((a >> bit) & 1) + 2*((b >> bit) & 1)
            if entry:
                t = self.mul(t, table[entry])
        return t

    def check_order(self, x, e):
        if gcd(self.n, self.m**2+3*self.m+9) != 1:
            return False
        if self.mul(x, self.conjugate(x)) != ONE:
            return False
        psi = (1, 0) if e == 1 else parameters(e-1)[2]
        y = self.tandem(x, psi)
        if gcd(self.n, y[0]-1, y[1], y[2]) != 1:
            return False
        return self.mul(self.power(y, 3), self.auto(y)) == ONE


def guard(n, r, q):
    """Exclude either allowed nonidentity class in the small-divisor range."""
    assert 1 < n < q*q and n%q == r and n%6 == 1
    return all(t*t > n or n%t for t in (r, q-1-r))


def check_direct(n, m, x, q):
    """Verify the full order directly with FLINT's polynomial quotient arithmetic."""
    ring = fmpz_mod_poly_ctx(n)
    t = ring.gen()
    polynomial = t**3-m*t**2-(m+3)*t-1
    z = ring(list(x))
    assert z.pow_mod(q, polynomial) == 1
    prior = z.pow_mod(q//7, polynomial)-1
    assert gcd(n, *(int(prior[i]) for i in range(3))) == 1


def cubic_checks():
    # Try the first 32 parameters on every candidate before consulting FLINT.
    total = primes = proofs = attempts = 0
    t = (0, 1, 0)
    for e in range(2, 7):
        r, q, alpha = parameters(e)
        first = 1+(1-r-q)%6
        for k in range(first, min(1300, q), 6):
            n = r+k*q
            total += 1
            delta = quotient(n, q, alpha)
            assert q*norm(delta) == n*n+n+1
            accepts = False
            for m in range(32):
                ring = Cubic(n, m)
                assert ring.mul(t, ring.conjugate(t)) == ONE
                x = ring.tandem(t, delta)
                if ring.check_order(x, e) and guard(n, r, q):
                    check_direct(n, m, x, q)
                    accepts = True
                    attempts += m+1
                    break
            prime = bool(fmpz(n).is_prime())
            primes += prime
            proofs += accepts
            assert accepts == prime, (n, e, prime)
    assert (total, primes, proofs) == (713, 148, 148)
    print("Cubic candidates, FLINT primes, certificates, attempts on primes", total, primes, proofs, attempts)

    # A prime square passes the order equations alone.
    p = 10_744_682_090_246_617
    e = 19
    r, q, alpha = parameters(e)
    n = p*p
    assert fmpz(p).is_prime() and q-1-r == p and n%q == r
    for m in range(32):
        ring = Cubic(n, m)
        x = ring.power(t, p*((p*p+p+1)//q))
        if ring.check_order(x, e):
            check_direct(n, m, x, q)
            assert not guard(n, r, q)
            print("Prime-square control n, e, m, x", n, e, m, x)
            break
    else:
        raise AssertionError("failed to reproduce the prime-square control")


def cubic_size():
    ctx.prec = 128
    e = 59_164_734
    qbits = e*arb(7).log()/arb(2).log()
    low = 99_999_999*arb(10).log()/arb(2).log()
    # Allow the full shift of 6 * 2^26 * 7^e and a further unit for the norm.
    assert qbits+31 < low-100 and 2*qbits > low+1
    high = low+arb(2)**-96
    bias = (arb(2)/arb(3).sqrt()).log()/arb(2).log()
    check = (qbits-arb(7).log()/arb(2).log())/2+bias
    produce = high-qbits/2+bias
    assert check < 83_048_203 and produce < 249_144_603
    assert check-1 > 83_048_201 and low-qbits/2+bias-1 > 249_144_601
    print("Q, verification and production log2 bounds", qbits, check, produce)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    cubic_size()
    cubic_checks()
    ceiling()
    flags = exponent_sieve()
    ps = np.flatnonzero(np.frombuffer(flags, dtype=np.uint8))+MINIMUM
    tau = divisor_counts(ps)
    assert all(v == int(fmpz(p-1).divisor_sigma(0)) for p, v in tau.items())
    baseline = report(tau)
    snapshot_scores(tau, baseline)
    deep_check(tau, baseline)
    print("CPU seconds", process_time()-start)
