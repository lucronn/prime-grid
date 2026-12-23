"""Swap two coordinates on x² + t² + 4v² = 2·3^e and check the limits."""
from collections import Counter
from math import gcd, isqrt, prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_mirrorcheck import pixels, START, STOP
from grid_strip_holdout import small_primes


PRIME_EXPONENT = 209_590_379
INDEX = 69_864_217
POWER = 3*INDEX
SIEVE_LIMIT = 2_000_000


def multiply(u, v, d, modulus):
    a,b = u
    c,h = v
    return (a*c-d*b*h) % modulus, (a*h+b*c) % modulus


def power(u, exponent, d, modulus):
    out = (1,0)
    while exponent:
        if exponent % 2:
            out = multiply(out,u,d,modulus)
        u = multiply(u,u,d,modulus)
        exponent //= 2
    return out


def fixed_label(e, modulus):
    t,v = power((1,1),e,2,modulus)
    return (t*t+4*v*v) % modulus


def independent_sieve():
    """Double the Lucas traces over one product instead of using quadratic pairs."""
    modulus = fmpz.primorial_ui(SIEVE_LIMIT)//2
    left,right,ninth = fmpz(1),fmpz(-1),fmpz(1)
    for bit in bin(POWER)[2:]:
        middle = (2*left*right+ninth) % modulus
        if bit == "0":
            left,right = (2*left*left-ninth) % modulus, middle
            ninth = ninth*ninth % modulus
        else:
            left,right = middle, (2*right*right-9*ninth) % modulus
            ninth = 9*ninth*ninth % modulus
    twice = 3*pow(fmpz(3),POWER,modulus)-left
    assert twice.gcd(modulus) == 1
    print("Independent Lucas gcd", 1, "modulus bits", modulus.bit_length())


def viewer_extension():
    """Check the next primes by doubling the real part of (1+sqrt(-2))^k."""
    assert START == SIEVE_LIMIT
    qs, _ = pixels()
    modulus = fmpz.primorial_ui(STOP)//fmpz.primorial_ui(START)
    assert modulus == prod(fmpz(prod(qs[i:i+256])) for i in range(0, len(qs), 256))
    a, b, h = fmpz(1), fmpz(1), fmpz(1)
    for bit in bin(POWER)[2:]:
        # a = a_k, b = a_(k+1), h = 3^k. The middle term is a_(2k+1).
        middle = (2*a*b-h) % modulus
        if bit == "0":
            a, b, h = (2*a*a-h) % modulus, middle, h*h % modulus
        else:
            a, b, h = middle, (2*b*b-3*h) % modulus, 3*h*h % modulus
    assert h == pow(fmpz(3), POWER, modulus)
    residue = (2*h-a*a) % modulus
    assert residue.gcd(modulus) == 1
    print("Fixed label, viewer primes checked, limit, gcd", POWER, len(qs), STOP, 1)


def orbit(e, t):
    u = t*t % 32
    return min(u, (2*pow(3,e,32)-4-u) % 32)


def predicted_small(e, start, p, times, modulus):
    """(start+sqrt(-p))^times divided by 2^((times-1)/2)."""
    assert times % 2 and e % times == 0
    assert start*start+p == 2*3**(e//times)
    step = ((start*start-p)//2, start)
    return multiply((start,1),power(step,(times-1)//2,p,modulus),p,modulus)


def direct_checks():
    labels = marks = raw = proven = 0
    for e in range(1,18,2):
        sphere = 2*3**e
        counts = Counter()
        primaries = {}
        block = Counter()
        starters = {}
        for t in range(1,isqrt(sphere)+1,2):
            if t % 3 == 0:
                continue
            n = sphere-t*t
            assert n % 24 == 5
            factors = fmpz(n).factor()
            odd = [(int(p),a) for p,a in factors if a % 2]
            marked = len(odd) == 1 and odd[0][1] % 4 == 1
            if e <= 13:
                reps = 0
                for v in range(1,isqrt(n//4)+1,2):
                    x = isqrt(n-4*v*v)
                    if x*x+4*v*v == n:
                        assert x % 3 and v % 3 and orbit(e,x) == orbit(e,t)
                        reps += 1
                assert reps % 2 == marked
                raw += 1
            if marked:
                p = odd[0][0]
                assert p not in primaries
                primaries[p] = t
                counts[orbit(e,t)] += 1
                marks += 1
            labels += 1
            if fmpz(n).is_prime():
                assert marked
                block[orbit(e,t)] += 1
                proven += 1
        t,v = power((1,1),e,2,2*sphere)
        t = min(t, 2*sphere-t)
        v = min(v, 2*sphere-v)
        assert t*t+2*v*v == 3**e
        assert {k for k,c in counts.items() if c%2} == {orbit(e,t)}
        for d in (1,3):
            if e % d:
                continue
            for u in (1,) if d == 1 else (1,5,7):
                p = 2*3**d-u*u
                a,b = predicted_small(e,u,p,e//d,2*sphere)
                a,b = min(a,2*sphere-a), min(b,2*sphere-b)
                assert a*a+p*b*b == sphere
                if p in starters:
                    assert starters[p] == a
                starters[p] = a
                if b % p:
                    assert primaries[p] == a
        if e in (7,11,15,17):
            print("Exponent, fixed label, block marks/primes",e,sphere-t*t,
                  sorted((k,c,block[k]) for k,c in counts.items()))
    print("Labels, direct circle counts, marks, primes", labels,raw,marks,proven)


def local_checks():
    """Enumerate all projected edges, retaining a third square exactly."""
    count = 0
    for m in (96,192,288,384,480,672,864,1_056,1_248,2_400):
        for e in (3,5,9,11):
            total = 2*pow(3,e,m) % m
            verts = [u for u in range(m) if gcd(u,6) == 1]
            third = {4*v*v % m for v in verts}
            neighbors = {t:{x for x in verts if (total-t*t-x*x)%m in third} for t in verts}
            left = {t for t,edges in neighbors.items() if edges}
            found = set()
            while left:
                t = next(iter(left))
                component = {t}
                pending = [t]
                while pending:
                    extra = neighbors[pending.pop()]-component
                    pending.extend(extra)
                    component.update(extra)
                assert {orbit(e,x) for x in component} == {orbit(e,t)}
                assert orbit(e,t) not in found
                found.add(orbit(e,t))
                left -= component
            assert len(found) == 3
            count += 1
    print("Complete modular graph checks",count)


def full_scale():
    assert fmpz(PRIME_EXPONENT).is_prime() and fmpz(INDEX).is_prime()
    assert fixed_label(PRIME_EXPONENT,25) == 20
    assert fixed_label(PRIME_EXPONENT,53**2) == 954
    for e in (PRIME_EXPONENT,POWER):
        lower = e*arb(3).log()/arb(10).log()
        upper = lower+arb(2).log()/arb(10).log()
        assert lower.floor().unique_fmpz() == upper.floor().unique_fmpz()
        assert lower > 100_000_000
        t,v = power((1,1),e,2,32)
        assert (t,v) == (27,25)
        odd = {orbit(e,t)}
        starts = (1,) if e == PRIME_EXPONENT else (1,5,7)
        times = e if e == PRIME_EXPONENT else INDEX
        rows = []
        for start in starts:
            p = 2*3**(e//times)-start**2
            x,y = predicted_small(e,start,p,times,32*p)
            assert y % p and (x*x+p*y*y-2*pow(3,e,32*p)) % (32*p) == 0
            odd ^= {orbit(e,x)}
            rows.append((p,x*x%32))
        assert odd == ({1,25} if e == PRIME_EXPONENT else {9,25})
        r = (4*arb(2)**(48 if e == PRIME_EXPONENT else 45)/3).sqrt()
        assert r*(1+r.log()) < 2*times
        print("Exponent, fixed log10 interval, removed, remaining odd", e,
              float(lower),float(upper),rows,sorted(odd))
    # Search only the two index classes that keep the fixed block odd.
    primes = tuple(small_primes(SIEVE_LIMIT))
    assert len(primes) == 148_933
    rejected = []
    for index in range(209_590_360//3, INDEX+1):
        if index%16 not in (7,9) or not fmpz(index).is_prime():
            continue
        factor = next((p for p in primes if fixed_label(3*index,p) == 0),None)
        if index == INDEX:
            assert factor is None
        else:
            assert factor
            rejected.append((index,factor))
    assert len(rejected) == 7
    print("Previous indices and factors",rejected)
    print("Unresolved fixed label, primes checked",POWER,len(primes))


def sieve_bound():
    log_b = 128*arb(2).log()
    assert 2*((1+log_b).log()+2) < 13
    assert (-arb(65)/3).exp() > arb(2)**(-32)
    assert (arb(1).exp()*13/128)**128 < arb(2)**(-230)
    assert 7+127*129 < 16_400
    assert (arb(2)**(-32)-arb(2)**(-230)-arb(2)**(-47)
            -arb(2)**(16_401-166_096_398) > arb(2)**(-33))
    print("Per-component position exponent lower bound",166_096_398-33)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.prec = 128
    ctx.threads = 1
    begin = process_time()
    direct_checks()
    local_checks()
    full_scale()
    independent_sieve()
    viewer_extension()
    sieve_bound()
    print("CPU seconds",round(process_time()-begin,4))
