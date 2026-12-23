"""Replay the dyadic cover from its unit targets, then extend the interval."""

from fractions import Fraction as F
from math import comb, gcd, isqrt, prod
from time import process_time

from flint import fmpz

from prime_cache_period import H, SMALL, cover, erase, forbidden, primes_through


D_BITS = 164_585_019
A = 25


def projected(p, n):
    # Enumerate y first. Recover possible x by an independent character check.
    values = {(n-3*y*y) % p for y in range(p)}
    return {u for u in values if pow(u, (p-1)//2, p) <= 1}


def omitted(p, n):
    values = projected(p, n)
    return {d for d in range(p) if not any((u+d) % p in values for u in values)}


def character(p, n):
    v = pow(n, (p-1)//2, p)
    return -1 if v == p-1 else v


def check_local(primes):
    compared = 0
    maxima = []
    for p in [q for q in primes[1:] if q <= 401]+[1009, 1013, 1019]:
        if p == 3:
            assert omitted(p, 1) == {1, 2}
            continue
        # All units are squares times one of two representatives.
        nonsquare = next(x for x in range(2, p) if character(p, x) == -1)
        targets = range(1, p) if p <= SMALL else (1, nonsquare)
        most = 0
        for n in targets:
            missing = omitted(p, n)
            assert missing == forbidden(p, n)
            most = max(most, len(missing))
            if p > SMALL:
                active = p % 12 == 5 or (p % 12 == 11 and character(p, n) < 0)
                assert missing == ({n, p-n} if active else set())
            compared += 1
        if p <= SMALL:
            maxima.append(most)
    print("local comparisons, small maxima", compared, maxima)


def strike(word, p, allowed):
    for r in allowed:
        # Element i stands for h=3(i+1). A zero residue starts at p-1.
        start = (r-1) % p
        word[start::p] = bytes((len(word)+p-1-start)//p)


def witness(p, n):
    assert 0 < n < p
    if p <= SMALL:
        return omitted(p, n)
    if p % 12 == 5 or p % 12 == 11 and character(p, n) < 0:
        return {n, p-n}
    return set()


def replay(primes, choices, a, extend=False):
    assert choices[3] == 1 and choices[5] == 2
    word = bytearray([1])*((2**(a+int(extend))-1)//3)
    first = 0
    added = 0
    max_used = max(choices)
    for p in primes[2:]:
        if extend and p > max_used and p % 3 == 2:
            first = word.find(1, first)
            if first < 0:
                break
            i = first
            while i >= 0 and (i+1) % p == 0:
                i = word.find(1, i+1)
            if i < 0:
                continue
            n = (i+1)*3*pow(2, H-a, p) % p
            choices[p] = p-n if p % 4 == 3 and character(p, n) == 1 else n
            added += 1
        n = choices.get(p, 1)
        missing = witness(p, n)
        if not missing:
            continue
        # Fermat inversion and complementary orientation to the primary code.
        inverse = pow(3*pow(2, (H-a) % (p-1), p), p-2, p)
        residues = {(-d*inverse) % p for d in missing}
        assert all(p-r in residues for r in residues)
        strike(word, p, residues)
    first = word.find(1)
    if first >= 0:
        h = 3*(first+1)
        for p in primes[2:]:
            assert h*pow(2, H-a, p) % p not in witness(p, choices.get(p, 1))
    else:
        h = None
    print("power, extend, added, first gap, remaining", a, extend, added, h, word.count(1))
    return h


def cross_check(primes, choices, gap):
    # Use the primary orientation and no selection history. Scale the period
    # by a square at all odd primes to approach the certified gap.
    e = 125
    r = isqrt((2**e-1)//gap)+1
    while not fmpz(r).is_prime():
        r += 1
    assert 2**20 < r < 2**102 and (A-e) % 2 == 0
    print("square rescaling, excess, reduction", r, gap*r*r-2**e, 2**(e+1)/r**2)
    assert gap*r*r >= 2**e
    alive = bytearray([1])*(gap//3+1)
    alive[0] = 0
    for p in reversed(primes[2:]):
        n = choices.get(p, 1)
        q = r*r*pow(2, A-e, p) % p
        rescaled = 2 if p == 5 else q*n % p
        if p <= SMALL:
            drops = forbidden(p, n)
            assert forbidden(p, rescaled) == {q*d % p for d in drops}
        elif p % 3 == 2:
            assert p % 4 == 1 or pow(rescaled, (p-1)//2, p) == p-1
            drops = (n, -n)
        else:
            continue
        inv = pow(3*pow(2, H-e, p)*r*r, -1, p)
        for d in drops:
            erase(alive, p, d*q*inv % p)
    assert alive.count(1) == 1 and alive[-1]
    print("cross-checked first gap", gap)


def universal_check(primes):
    bounds = {3: 2}
    for p in primes[2:]:
        if p > 227:
            break
        bounds[p] = max(len(forbidden(p, n)) for n in range(1, p)) if p <= SMALL else 2*(p % 3 == 2)
    a = [F(v, p) for p, v in bounds.items() if p <= 13]
    b = [F(v, p) for p, v in bounds.items() if p > 13 and v]
    c = [p for p in primes if p > 227 and p % 3 == 2]
    sum_c = F(sum((2**41+p-1)//p for p in c), 2**40)
    assert prod(1-v for v in a) > F(".0149")
    assert len(b) == 24 and sum(b) < F(9, 8) and sum(v.numerator for v in b) <= 60
    assert prod(1-v for v in b) > F(".29") and sum_c < F(".943")
    poly = [F(1)]+[F(0)]*5
    for v in (F(".261"), F(".163"), F(".118"), *([F(".028")]*21)):
        poly = [poly[0]]+[poly[i]+v*poly[i-1] for i in range(1, 6)]
    assert poly[5] < F(".006")
    terms = 225*((1+2*len(c))*sum(comb(60, j) for j in range(5))+comb(60, 5))
    assert 2**55*F(".00015") > F(terms+1, 2)
    print("uniform gap check, tail sum, fifth term, CRT terms", float(sum_c), float(poly[5]), terms)


def mask_checks():
    cases = corrections = 0
    for s in (9, 13):
        for w in (105, 1155):
            for scale in (1, 4):
                t = 2**(s+12)
                gap = 39
                primes = (137, 167, 263)
                p = prod(primes)
                y = t//(16*w)
                for r, b in ((137, 1), (263, 2)):
                    assert 128*b <= r
                    h = p//r*b
                    shift = 128*y*b//r
                    u = 8*t*h-p*w*shift
                    assert 0 < u < 2*w*p
                    modulus = (scale*t+gap-1)//gap
                    modulus += (pow(2, s, 2*w)-modulus) % (2*w)
                    modulus += w
                    while gcd(modulus, p) > 1:
                        modulus += 2*w
                    rem = modulus*gap-scale*t
                    assert modulus % 2 and 0 <= rem < 48*w*gap
                    direct = -scale*p*w*shift
                    assert (direct-scale*u-8*rem*h) % modulus == 0
                    corrections += (direct-scale*u) % modulus != 0
                    odd = 17**2
                    high = -8*2**12*h % odd
                    assert (-p*w*shift-u-2**s*high) % (2**s*odd) == 0
                    cases += 1
    assert corrections
    print("non-dyadic mask checks, corrections needed", cases, corrections)


def merge(pairs):
    row = pairs
    while len(row) > 1:
        nxt = []
        for i in range(1, len(row), 2):
            a, p = row[i-1]
            b, q = row[i]
            t = (b-a)*pow(p, -1, q) % q
            nxt.append((a+t*p, p*q))
        if len(row) % 2:
            nxt.append(row[-1])
        row = nxt
    return row[0]


def verify_leaves(value, primes, choices):
    if len(primes) <= 128:
        assert all(value % p == choices.get(p, 1) for p in primes)
        return
    mid = len(primes)//2
    for block in (primes[:mid], primes[mid:]):
        modulus = product(block)
        verify_leaves(value % modulus, block, choices)


def product(values):
    if len(values) < 128:
        return fmpz(prod(values))
    mid = len(values)//2
    return product(values[:mid])*product(values[mid:])


def crt_check(primes, choices):
    start = process_time()
    odd = primes[1:]
    # First combine target integers, then invert D once at the whole wheel.
    target, wheel = merge([(fmpz(choices.get(p, 1)), fmpz(p)) for p in odd])
    dmod = pow(fmpz(2), D_BITS, wheel)
    c = (target+1)*pow(dmod, -1, wheel) % wheel
    if c % 2 == 0:
        c += wheel
    elapsed = process_time()-start
    assert 0 < c < 2*wheel and c % 2 and wheel.bit_length() == 1510927
    verify_leaves((dmod*c-1) % wheel, odd, choices)
    print("CRT build CPU, wheel bits, c bits, c mod 1000000007",
          round(elapsed, 3), wheel.bit_length(), c.bit_length(), c % 1000000007)
    xs, ys = [2], [3]
    for p in odd[1:]:
        n = choices.get(p, 1)
        size = p-character(p, -3)
        xs.append((size+1+character(p, n))//2)
        ys.append((size+1+character(p, 3*n))//2)
        if p <= SMALL:
            u = projected(p, n)
            assert xs[-1] == sum(4*x*x % p in u for x in range(p))
            assert ys[-1] == sum((n-3*y*y) % p in u for y in range(p))
    # Bound normalized endpoints and total CRT rounding in units of 2^k.
    xnum, ynum = product(xs), product(ys)
    lo = 4*4677*xnum+5400*ynum
    hi = 4*4678*xnum+5401*ynum
    assert 4677**2*32 < 7*10**8 < 4678**2*32
    assert 5400**2*24 < 7*10**8 < 5401**2*24
    den = 80000*wheel
    saving = den.bit_length()-lo.bit_length()+1
    while (lo << (saving-1)) > den:
        saving -= 1
    assert (lo << saving) > den+1 and (hi << saving) < 2*den-1
    assert H//2 > 2*wheel.bit_length()+saving+30
    print("explicit unary visits, log2 between", H//2-saving, H//2-saving+1)


def small_norms():
    trials = false_both = wrong = removed = square_transfers = 0
    signs = set()
    for height in (18, 20, 22):
        xbound = 1 << height
        for bound in (7, 11):
            primes = primes_through(bound)
            w = prod(primes[1:])
            m = 64*w
            for a in range(2, 8):
                _, _, left, _, targets = cover(primes, a, height=height)
                if left:
                    continue
                raw = xbound >> a
                c, mod = merge([((targets[p]+1)*pow(32, -1, p) % p, p) for p in primes[1:]])
                c += mod*(c % 2 == 0)
                base = (3*xbound//4+m-1)//m*m+32*c-1
                labels = list(range(base, 7*xbound//8, m))
                if len(labels) < 2:
                    continue
                sets = {p: projected(p, n) for p, n in targets.items()}
                xs = [4*x*x for x in range(1, isqrt(7*xbound//32)+1, 2)]
                ys = [3*y*y for y in range(3, isqrt(7*xbound//24)+1, 2) if y % 16 in (3, 13)]
                xf = [u for u in xs if all(u % p in s for p, s in sets.items())]
                yf = [v for v in ys if all((targets[p]-v) % p in s for p, s in sets.items())]
                true = []
                period = raw//32
                circle = bytearray(period)
                for u in xf:
                    for v in yf:
                        circle[((u-4)//32+(v-27)//32) % period] ^= 1
                for label in labels:
                    count = 0
                    for y in range(1, isqrt(label//3)+1, 2):
                        x = isqrt((label-3*y*y)//4)
                        count += x % 2 and 4*x*x+3*y*y == label
                    true.append(count % 2)
                    assert circle[(label-31)//32 % period] == count % 2
                    assert all(u+v == label or (u+v-label) % raw for u in xf for v in yf)
                    aliases = [u+v-label for u in xs for v in ys
                               if u+v != label and (u+v-label) % raw == 0]
                    signs.update(d > 0 for d in aliases)
                    removed += len(aliases)
                    false_both += len(aliases) % 2
                    trials += 1
                root = (labels[0]-31)//32
                for i in range(len(labels)-1):
                    fwd = circle[(root+i*m//32) % period] ^ circle[(root+(i+1)*m//32) % period]
                    rev = circle[(root+i*m//32) % period] ^ circle[(root+(i-1)*m//32) % period]
                    assert fwd == true[i] ^ true[i+1]
                    wrong += fwd != rev
                for p in primes[1:]:
                    q = pow(17, 2, p)*pow(4, -1, p) % p
                    target = targets[p] if p == 5 else targets[p]*q % p
                    assert omitted(p, target) == {q*v % p for v in omitted(p, targets[p])}
                    square_transfers += 1
    assert signs == {False, True} and wrong and false_both
    print("toy labels, unfiltered aliases, parity changes, sign errors, scalings",
          trials, removed, false_both, wrong, square_transfers)


if __name__ == "__main__":
    primes = primes_through(2**20)
    check_local(primes)
    universal_check(primes)
    mask_checks()
    small_norms()
    start = process_time()
    before, used, after, missing, choices = cover(primes, A, "best")
    max_used = max(choices)
    print("initial power-25 setup CPU", round(process_time()-start, 3))
    assert (before, used, after, missing, max_used) == (171760, 33221, 0, None, 832889)
    assert replay(primes, choices, A) is None
    gap = replay(primes, choices, A, extend=True)
    assert gap and gap >= 2**A
    cross_check(primes, choices, gap)
    crt_check(primes, choices)

