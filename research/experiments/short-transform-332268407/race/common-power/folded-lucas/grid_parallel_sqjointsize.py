"""Bounds and reduced controls for extracting a prime from a joint parity cell."""
from collections import Counter
from hashlib import sha256
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

J = 201_326_595
CAP = 1_000_000_000


def bounds():
    log2, log3, log10 = (arb(k).log() for k in (2, 3, 10))
    exponent = arb(3)**J
    for scale in (arb(136)/100, arb(10)):
        prime = scale * arb(10)**192_114_380
        q = 4*prime
        cutoff = 2*q.sqrt()*(1+q.log())
        ratio = prime.sqrt()*(3+cutoff.log()/2)/(arb.pi()*exponent)
        print("Class-number ratio ceiling", float(ratio))
        assert ratio < (arb(997)/1000 if scale < 2 else arb(271)/100)
    precision = int((200_000_000*log10/log3).ceil().unique_fmpz())
    bytes_needed = int((precision*log3/(8*log2)).ceil().unique_fmpz())
    print("Ratio precision and bytes", precision, bytes_needed)
    factor = arb(14)/10 * 30**6 * arb(3)**4 * arb(3).sqrt()*4*(1+log2)*9
    assert factor < 10**13
    constant = 10**13 * (1+(3*exponent).log())
    log_n = (exponent*log3-6*constant)/(1+constant)
    log_s = (log_n-CAP*log10)/2
    assert log_s/log10 > arb(10)**96_057_175
    print("Lower bound on log10(log10 s)", float((log_s/log10).log()/log10))
    terms = arb(10)**48_028_594
    gap = (log2+(3*CAP+2*48_028_594)*log10)/log3
    assert gap < 6_500_000_000
    positive = terms*(terms+1)*gap/2
    signed = (arb(2)**319_095_070-1)*gap
    assert positive < exponent and signed < exponent
    print("Maximum covered fraction, positive and signed",
          float(positive/exponent), float(signed/exponent))


def reduced_forms(p):
    """Count reduced [a,2b,c] with ac=b^2+p and usual tie signs."""
    count = 0
    for a in range(1, isqrt(4*p//3)+1):
        for b in range(-((a-1)//2), a//2+1):
            c, r = divmod(b*b+p, a)
            count += r == 0 and (a < c or (a == c and b >= 0))
    return count


def sphere(e):
    total = 2*3**e
    for t in range(1, isqrt(total)+1, 2):
        if t%3 == 0:
            continue
        n = total-t*t
        factors = fmpz(n).factor()
        if prod(v+1 for q,v in factors) % 4 != 2:
            continue
        p, = (int(q) for q,v in factors if v % 2)
        s = isqrt(n//p)
        assert p*s*s == n and p % 24 == 5 and gcd(s,6) == 1
        yield p, t, s


def control():
    prior = {}
    for e in (1,3,9,27):
        all_marks = {}
        fresh = {}
        for p,t,s in sphere(e):
            assert p not in all_marks
            all_marks[p] = (t,s)
            if p in prior:
                a,b = prior[p]
                assert t == abs(2*a**3-3**(e//3+1)*a)
                assert s == abs(b*(2*a*a-3**(e//3)))
            else:
                fresh[p] = (t,s)
        assert prior.keys() <= all_marks.keys()
        prior = all_marks
        decoded = 0
        modulus = 3**e
        for p,(t,s) in fresh.items():
            residue = -(t*pow(s,-1,modulus))**2 % modulus
            assert residue == p % modulus
            decoded += residue == p
            if e <= 9:
                h = reduced_forms(p)
                assert h % (2*e) == 0 and h % 4 == 2
                q = arb(4*p)
                assert h < 2*arb(p).sqrt()/arb.pi()*(3+(2*q.sqrt()*(1+q.log())).log()/2)
        print("e, raw, fresh, s=1, decoded at e digits, min and max p",
              e, len(prior), len(fresh), sum(s == 1 for t,s in fresh.values()),
              decoded, min(fresh), max(fresh))
        if e == 27:
            bits = bytearray((isqrt(2*modulus)+15)//16)
            for t,s in fresh.values():
                bits[t//16] |= 1 << (t//2 % 8)
            assert sha256(bits).hexdigest() == (
                "52dd7dfe1ce6d45c01fcce50b9972029cec538acecb37f8c3d8373c81a80e5e8")
            values = sorted(p for p,(_,s) in fresh.items() if s > 1)
            p = values[0]
            t,s = fresh[p]
            z = t*pow(s,-1,3**8) % 3**8
            assert z == 1064 and -z*z % 3**8 == p and reduced_forms(p) == 54
            print("First s>1 and maximum s", p, (t,s), max(b for a,b in fresh.values()))


def local():
    modulus = 32*27
    total = 2*3**27
    checked = odd = 0
    for p in range(5,1000,24):
        if not fmpz(p).is_prime():
            continue
        hist = Counter(p*s*s % modulus for s in range(modulus))
        for t in range(1,modulus,6):
            assert hist[(total-t*t) % modulus] == 8
            checked += 1
        for q in {5,7,11,13,17,19,23,p}:
            squares = {u*u % q for u in range(q)}
            assert any((total-p*s*s) % q in squares for s in range(q))
            if q == p:
                assert total % q in squares and total % q
            odd += 1
    print("Eight-root tests and odd local checks", checked, odd)


def at_least_one(x, y):
    """The exact sign of x + y sqrt(6) - 1."""
    x -= 1
    if x >= 0:
        return y >= 0 or x*x >= 6*y*y
    return y > 0 and 6*y*y >= x*x


def pell():
    tests = 0
    for e in (*range(3,200,2),729,2187):
        r = 3**(e//2)
        total = 6*r*r
        for t in (1,isqrt(total)//2,isqrt(total)):
            a,b = t,r
            k = 0
            while at_least_one(5*a-12*b,5*b-2*a):
                a,b = 5*a-12*b, 5*b-2*a
                k += 1
            assert (k > 0 or e == 3) and k < e and at_least_one(a,b)
            assert a*a-6*b*b == t*t-total
            for _ in range(k):
                a,b = 5*a+12*b, 5*b+2*a
            assert (a,b) == (t,r)
            tests += 1
    print("Exact unit reductions", tests)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    bounds()
    local()
    pell()
    control()
    print("CPU seconds", process_time()-start)
