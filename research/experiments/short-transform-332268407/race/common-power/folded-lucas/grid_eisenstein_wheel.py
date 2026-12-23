"""A base-two search grid with a built-in trial-prime cutoff."""
from hashlib import sha256
from math import ceil, comb, exp, expm1, isqrt, log, log1p, log2, prod, sqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz
from gmpy2 import mpz

from grid_eisenstein_fold import R, full_checks
from grid_eisenstein_slopes import sieve, summarize
from grid_eisenstein_monomial import B, YEAR, parameters
from grid_eisenstein_slice import prime_range

CUTOFF = 75_000_000
TEST_END = 76_000_000
M = 70_490_349


def segments(limit):
    """Odd primes in blocks, with bounds inclusive."""
    small = prime_range(3, isqrt(limit))
    span = 2**21
    for lo in range(3, limit+1, span):
        hi = min(lo+span, limit+1)
        flags = np.ones((hi-lo+1)//2, dtype=bool)
        for q in small:
            if q*q >= hi:
                break
            first = max(q*q, (lo+q-1)//q*q)
            if first % 2 == 0:
                first += q
            flags[(first-lo)//2::q] = False
        yield lo + 2*np.flatnonzero(flags)


def product(factors):
    chunks = [mpz(prod(factors[i:i+128])) for i in range(0, len(factors), 128)]
    return balanced(chunks)


def balanced(parts):
    while len(parts) > 1:
        parts = [prod(parts[i:i+2]) for i in range(0, len(parts), 2)]
    return parts[0]


def build():
    parts = []
    count = 0
    split_count = 0
    log_survival = -log(2)
    estimate = 0.
    for primes in segments(CUTOFF):
        count += len(primes)
        log_survival += float(np.log1p(-1/primes).sum())
        extra = primes[(primes > 2*B) & (primes % 3 == 1)]
        estimate += float(np.log2(extra).sum())
        parts.append(product(extra.tolist()))
        split_count += len(extra)
    factor = balanced(parts)
    assert count+1 == 4_394_304 and split_count == 2_190_730
    assert factor.bit_length() == int(estimate)+1
    print("Prime count, extra split primes, F bits", count+1, split_count, factor.bit_length())
    return factor, estimate, exp(log_survival)


def holdout(split, K):
    primes = prime_range(CUTOFF+1, TEST_END)
    trial = [q for q in primes if q % 3 == 1]
    # Reduce K once modulo the product, then only at successively shorter lengths.
    parts = [mpz(prod(trial[i:i+128])) for i in range(0, len(trial), 128)]
    remainder = K % prod(parts)
    residues = []
    for i, part in enumerate(parts):
        chunk = remainder % part
        for q in trial[128*i:128*(i+1)]:
            residues.append((q, pow(3, M, q)*int(chunk % q) % q))
    records = sieve(split, CUTOFF+1, TEST_END, residues)
    digest = "39db3214aee6e6f3a5b8dd80e34e5f5c4610ad7c4538849a5cfb9a8a4ce2638b"
    coords = summarize(records, TEST_END, digest)
    assert len(records) == 15_441 and len(coords) == 15_436
    # Independent check. Raise 3 once modulo the product of observed primes,
    # then test the original rational formula instead of the squared slopes.
    primes_hit = sorted(set(records[:,2].tolist()))
    modulus = prod(fmpz(q) for q in primes_hit)
    z = pow(fmpz(3), M, modulus)*fmpz(int(K)) % modulus
    c = z*(z+1) % modulus
    values = {q: int(c % q) for q in primes_hit}
    for a, b, q in records.tolist():
        d = (a*a+3*b*b)//4
        assert (1+values[q]*a*a*pow(d, -1, q)) % q == 0
    count = 4*comb(len(split), 2)
    print("Uniform comparison", count*(1-prod(1-1/q for q in primes)))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    split, A = parameters()
    F, estimate, survival = build()
    K = F*A*A
    assert int(K % 1_000_000_007) == 249_542_350
    m = ceil((50_000_000*log2(10)+log2(B)-2*log2(A)-estimate)/log2(3))
    assert m == M and K.bit_length() == 54_371_861
    kappa = (2*pow(3, m, R)*int(K % R)+1) % R
    assert kappa == 998_183_422
    digest = sha256(K.to_bytes((K.bit_length()+7)//8,"little")).hexdigest()
    assert digest == "3ee40cacb32e701727f984220db9af7d5d496d4e85fe6bd557beaa1ee0c19161"
    print("m, K bits, kappa, K digest", m, K.bit_length(), kappa, digest)
    with ctx.workprec(160):
        log3 = arb(3).log()
        logk = arb(int(K)).log()
        logz = m*log3+logk
        low = 2*(logz-arb(B).log())
        high = 2*logz+arb(9).log()
        print("log10 bounds",low/arb(10).log(),high/arb(10).log())
        print("Excess bits over proof threshold",(m*log3-2*logk)/arb(2).log()-2)
        assert m*log3 > 2*logk + arb(5).log()
        assert low > 100_000_000*arb(10).log()
        assert high < 100_000_011*arb(10).log()
    count = 4*comb(len(split),2)
    p = 1/(float(high)*survival)
    pmax = 1/(float(low)*survival)
    half = ceil(-log(2)/log1p(-p))
    print("Model small-prime survival, per test, whole grid, tests, seconds each",survival,p,
          -expm1(count*log1p(-p)),half,YEAR/half)

    def bound(n):
        odds = p/(1-p)
        return exp(n*log1p(-pmax))*(n*odds+comb(n,2)*odds**2)

    peak = round(sqrt(2)/p)
    a, b = 0, peak
    while b-a > 1:
        mid = (a+b)//2
        if bound(mid) >= .5:
            b = mid
        else:
            a = mid
    print("Two-hit bound whole, peak n and bound, first crossing",bound(count),peak,bound(peak),b)
    assert half == 4_941_823 and b == 5_628_696
    for n in (half, b):
        bits = n*332_192_806-1_028_988_264_776
        print("TB, years to write", bits/8e12,bits*332_192_804/(8*320e9*YEAR))
    print("CPU seconds before the decoder and holdout",process_time()-start)
    full_checks(split, kappa)
    holdout(split, K)


if __name__ == "__main__":
    main()
