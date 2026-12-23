"""Finite-field and end-to-end controls for the lifting bound on prime certificates."""

from collections import Counter
from math import ceil, isqrt, log, log1p
from time import process_time_ns

from binary_rank import check_prime, lucas_trace
from character import jacobi
from structure import primes_through


def power_tail(x, s, modulus):
    for _ in range(s-1):
        x = x*x % modulus
    return x == modulus-1


def trace_tail(x, s, modulus):
    for _ in range(s-2):
        x = (x*x-2) % modulus
    return x == 0


def field_controls(primes, exponents):
    checks = Counter()
    for p in primes:
        for s in exponents:
            modulus = 1 << s
            full = sum(power_tail(x, s, p) for x in range(p))
            real = sum(trace_tail(x, s, p) for x in range(p))
            assert full == (modulus//2 if p % modulus == 1 else 0)
            assert real == (modulus//4 if p % modulus in (1, modulus-1) else 0)
            if not full and any(power_tail(x, s-1, p) for x in range(p)):
                checks["short power leaks"] += 1
            if not real and any(trace_tail(x, s-1, p) for x in range(p)):
                checks["short trace leaks"] += 1
            checks.update({"fields": 1, "residues": p, "power roots": full, "trace roots": real})
    assert checks["short power leaks"] and checks["short trace leaks"]
    print("Fields", exponents, dict(checks))


def mixed_controls(primes):
    # x^4 = -1 and y^2 + y + 1 = 0 impose orders eight and three.
    # Omit the two primes dividing 24.
    hits = 0
    for p in primes:
        full = sum(power_tail(x, 3, p) for x in range(p))
        thirds = sum((y*y+y+1) % p == 0 for y in range(p))
        assert full*thirds == (8 if p % 24 == 1 else 0)
        hits += full*thirds
    print("Mixed primes checked, solution pairs", len(primes), hits)


def escape_controls(primes):
    attempted = positives = short = 0
    for s in range(3, 11):
        order = 1 << s
        eligible = [p for p in primes if pow(2, order//2, p) == p-1]
        assert all(p % order == 1 for p in eligible)
        for h in range(s-1):
            coefficient = 1 << (1 << h)
            assert coefficient.bit_length() == (1 << h)+1
            matches = [p for p in primes if power_tail(coefficient % p, s-h, p)]
            assert matches == eligible
            attempted += len(primes)
            positives += len(matches)
            if h == s-2:
                short += len(matches)
                if matches:
                    print("One-product support", s, matches)
    assert short and power_tail(4, 2, 17)
    print("Exceptional comparisons, passes, one-product passes", attempted, positives, short)


def generate(n, k, s, sign, trace, work):
    """Select an argument without primality labels and check the local certificate."""
    for a in range(3 if trace else 2, n-2):
        work["parameters"] += 1
        if trace:
            symbols = (jacobi(a+2, n), jacobi(a-2, n))
            if 0 in symbols:
                return None
            if symbols != (-1, -sign):
                continue
            seed = lucas_trace(a, k, n)
            work["seed products"] += 2*k.bit_length()
            work["tail products"] += s-2
            return (a, seed) if trace_tail(seed, s, n) else None
        symbol = jacobi(a, n)
        if symbol == 0:
            return None
        if symbol < 0:
            seed = a
            for bit in bin(k)[3:]:
                seed = seed*seed % n
                if bit == "1":
                    seed = seed*a % n
            work["seed products"] += k.bit_length()+k.bit_count()-2
            work["tail products"] += s-1
            return (a, seed) if power_tail(seed, s, n) else None
    raise AssertionError(("seed exhaustion", n))


def replay(n, k, s, trace, proof):
    """Rebuild the seed and use a companion matrix or the direct exponent."""
    a, seed = proof
    if not trace:
        assert seed == pow(a, k, n)
        assert pow(a, k << (s-1), n) == n-1
        return
    first, second = 2, a
    for _ in range(k):
        first, second = second, (a*second-first) % n
    assert seed == first
    u, v, w, z = seed, -1, 1, 0
    for _ in range(s-2):
        u, v, w, z = ((u*u+v*w) % n, v*(u+z) % n, w*(u+z) % n, (w*v+z*z) % n)
    assert (u+z) % n == 0


def candidate_controls(exponents):
    for sign, trace in ((1, False), (1, True), (-1, True)):
        work = Counter()
        certificates = []
        start = process_time_ns()
        for s in exponents:
            m = 1 << s
            for k in range(m//2+1, m, 2):
                n = k*m+sign
                work["raw"] += 1
                if any(n % p == 0 for p in (3, 5, 7, 11, 13, 17)):
                    continue
                work["screened"] += 1
                proof = generate(n, k, s, sign, trace, work)
                if proof:
                    replay(n, k, s, trace, proof)
                    work["proved and replayed"] += 1
                certificates.append((n, bool(proof)))
        elapsed = process_time_ns()-start
        for n, decision in certificates:
            prime = all(n % divisor for divisor in range(3, isqrt(n)+1, 2))
            assert decision == prime, (n, sign, trace)
        print("Candidates", exponents, sign, "trace" if trace else "power", dict(work), "ns", elapsed)


def small_allowed_prime(budget):
    """Exhibit one unavoidable residue above the sieve and below the size cutoff."""
    assert budget == 915
    for j in range(budget+1):
        assert pow(5, 1 << j, 1 << (j+3)) == 1+(1 << (j+2))
    exponent = budget+2
    small = primes_through(509)
    raw = screened = 0
    for k in range(5, 4096, 6):
        raw += 1
        q = (k << exponent)+1
        if any(q % p == 0 for p in small):
            continue
        screened += 1
        if pow(3, (q-1)//2, q) == q-1:
            assert check_prime(q, 1, 3, exponent)
            assert (1 << 26) < q < (1 << 929)
            print("Unavoidable prime multiplier, width, raw, tested", k, q.bit_length(), raw, screened)
            return
    raise AssertionError("no prime in the fixed search interval")


def prices():
    s = 166_096_404
    rate = 0.0066899224
    density = 1.781072417990198*26/(2*s)
    jobs = ceil(log(0.5)/log1p(-density))
    assert jobs == 4_972_340
    hours = (s-1)*rate/3600
    days = hours/24
    years = (jobs+1)*days/365.25
    ordinary = (jobs+1)*26.11/365.25
    assert 2**28+1 <= 2*s < 2**29+1
    print("TF26 density, jobs, full years, optimistic days and years",
          density, jobs, ordinary, days, years)
    print("Idealized saving %, ratio, permitted seconds per primary with one replay",
          100*(1-years/ordinary), ordinary/years, (365.25-days)*86400/jobs)
    print("At most 28 omitted products, seconds per tail and total years",
          28*rate, 28*rate*(jobs+1)/(365.25*86400))
    small_allowed_prime(int((365.25-days)*86400/(jobs*rate)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    primes = primes_through(12_289)[1:]
    field_controls([p for p in primes if p <= 251], range(3, 7))
    field_controls([p for p in primes if 257 <= p <= 1021 or p in (8191, 12289)], range(7, 11))
    mixed_controls([p for p in primes if 3 < p <= 1021])
    candidate_controls(range(3, 7))
    candidate_controls(range(7, 11))
    escape_controls(primes)
    prices()
