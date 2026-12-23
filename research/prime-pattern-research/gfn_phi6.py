"""Matched cyclotomic census with elementary certificates for all labels."""

from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, prod

from flint import arb, ctx
from gmpy2 import powmod

from structure import primes_through


SMALL = primes_through(97)


def base_primes(base):
    rest = base
    primes = []
    for r in SMALL:
        if rest % r == 0:
            primes.append(r)
            while rest % r == 0:
                rest //= r
    if rest > 1:
        # After stripping powers of 2, the remaining D is at most 1536.
        assert rest < SMALL[-1]**2
        primes.append(rest)
    return primes


def label(n, base, x, phi):
    """Pocklington with F=X or X squared. An unsuccessful search is never a label."""
    known = x if phi else x*x
    assert (n-1) % known == 0 and known**2 > n
    missing = set(base_primes(base))
    for a in range(2, 129):
        if powmod(a, n-1, n) != 1:
            return False
        missing = {r for r in missing if gcd(powmod(a, (n-1)//r, n)-1, n) != 1}
        if not missing:
            return True
    raise ArithmeticError((n, missing))


def selected(base):
    return base % 7 in (2, 3, 4, 5)


def side_test(n, x, powers):
    product_w = prod(powers.values())
    r = prod(w//prime for prime, w in powers.items())
    assert x % product_w == 0 and x//r > r*r+r
    h = pow(7, (n-1)//(2*product_w), n)
    if pow(h, product_w, n) != n-1:
        return False
    batch = prod(1+pow(h, product_w//w, n) for w in powers.values())
    result = gcd(batch, n) == 1
    direct = all(gcd(powmod(7, (n-1)//w, n)-1, n) == 1 for w in powers.values())
    assert result == direct
    return result


def reduced(base, x, greedy):
    odd = base_primes(base)[1:]
    powers = {r: r*r for r in odd}
    if greedy:
        remainder = prod(odd)
        for r in reversed(odd):
            new = remainder*r
            while x % (powers[r]*r) == 0 and x//new > new*new+new:
                powers[r] *= r
                remainder = new
                new *= r
    return powers


def report(rows):
    size, positive = len(rows), sum(y for _, y in rows)
    count = sum(flag for flag, _ in rows)
    hits = sum(flag*y for flag, y in rows)
    denominator = comb(size, count)
    pmf = [comb(positive, j)*comb(size-positive, count-j) for j in range(min(count, positive)+1)]
    assert sum(pmf) == denominator

    def quantile(percent):
        total = 0
        for j, mass in enumerate(pmf):
            total += mass
            if total*1000 >= percent*denominator:
                return j

    tail = Fraction(sum(pmf[hits:]), denominator)
    print("Top and total, lift, recall, p, null central 95% range",
          (hits, count), (positive, size), round(hits*size/(count*positive), 6),
          round(hits/positive, 6), round(float(tail), 7), (quantile(25), quantile(975)))
    return tail


def audit():
    groups = {}
    proof = Counter()
    for length in (4, 8):
        for phi in (True, False):
            rows = {}
            for d in range(2, 1537 if phi else 1025):
                if d % 3 == 0:
                    continue
                base = 16*d
                x = base**length
                n = x*x+1-(x if phi else 0)
                score = selected(base)
                survived = all(n % q for q in SMALL)
                if d <= 1024 and survived:
                    prime = label(n, base, x, phi)
                    rows[n] = score, prime
                    if phi and score:
                        plain = {r: r for r in base_primes(base)[1:]}
                        assert side_test(n, x, plain) == prime
                    if not phi and prime:
                        assert powmod(3, (n-1)//2, n) == n-1
                elif phi and score:
                    prime = label(n, base, x, phi)
                if not (phi and score):
                    continue
                proof[length, "all"] += 1
                proof[length, "prime"] += prime
                for greedy in (False, True):
                    powers = reduced(base, x, greedy)
                    ok = side_test(n, x, powers)
                    assert not ok or prime
                    if greedy:
                        assert ok == prime
                    proof[length, greedy] += ok
                if prime and not side_test(n, x, {r: r for r in base_primes(base)[1:]}):
                    misses = {}
                    for r in powers:
                        w = r
                        while (n-1) % w == 0 and powmod(7, (n-1)//w, n) == 1:
                            w *= r
                        if w > r:
                            misses[r] = w//r
                    print("Witness miss L, B, lost powers, greedy powers", length, base, misses, powers)
            groups[length, phi] = rows
    print("Proof by L", proof)
    multiplicity = Counter(n for rows in groups.values() for n in rows)
    for key, rows in groups.items():
        clean = [row for n, row in rows.items() if multiplicity[n] == 1]
        print("L, Phi, duplicate rows", *key, len(rows)-len(clean))
        assert report(list(rows.values())) > Fraction(1, 40)
        if len(clean) < len(rows):
            assert report(clean) > Fraction(1, 40)


def physical():
    lo, hi = 833_544_593_152, 905_348_067_328
    length = 1 << 22
    lower = (2*length*arb(lo).log()+(1-arb(1)/lo).log())/arb(10).log()
    assert lower > 99_999_999
    assert 2*length*arb(hi).log()/arb(2).log() < 333_192_839
    assert prod(SMALL[2:12]) > hi//16
    for shift in (4, 8, 12, 13, 14, 15):
        step = 1 << shift
        residues = [j for j in range(21) if j % 3 and selected(step*j)]
        count = sum((hi//step-j)//21-((lo-1)//step-j)//21 for j in residues)
        print("Shift and raw ceiling", shift, count)
    width = sum(isqrt(hi//r)-isqrt((lo-1)//r) for r in (1, 2))
    print("Squares or twice squares, raw upper bound", width)
    mixed, plain = arb("7.252794350"), arb("7.198244317")
    seconds = (4*length*(mixed-plain)-mixed)/1000
    print("Paired step difference lower, seconds and nominal years",
          float(seconds), float(seconds*1_570_382/31_557_600))
    assert pow(928, 4, 73) == 9 and (9*9-9+1) % 73 == 0


if __name__ == "__main__":
    ctx.prec = 300
    audit()
    physical()
