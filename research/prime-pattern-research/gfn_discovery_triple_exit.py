"""Check zero Jacobi symbols of state triples under two GFN witness choices."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, prod
from random import Random
from time import process_time

from flint import arb, ctx, fmpz
import gmpy2 as g

from gfn_base_twists import predecessor
from gfn_wave_bisect_price import SLOW, YEAR
from structure import primes_through


A = 1 << 24
HEIGHT = 333_192_839
K = 13*(1 << 56)-70_383
CAMPAIGNS = ((1_562_267, "112524.691365"), (1_578_064, "113642.000729"))
SIGNS = tuple(product((1, -1), repeat=2))
CUTS = (4095, 65535, 1048575)
ALLOWANCE = 2_400_000
PANEL_HASHES = {
    8: "b74bf1cb31b6b30b120fc31826ecce534b7ec8148ccf98d3719e25c91dfcb3a2",
    16: "0f2180d3ef9043c3b747743df170d64bb501bbf732abc54edee205b96b4bdbf3",
    32: "4c8ffc8257694323d4dd0143200e13b6bb547da059d83484d2dfe7e92ea540d0",
}


def local_checks():
    cases = pairs = repeated = 0
    bad = None
    for q in primes_through(43)[1:]:
        for e, b, c in product(range(1, q), (0, 1), (0, 1)):
            u = e+b
            for twist in ({0, 1} if b == c else (0,)):
                v = 3*u+c-b+twist
                for s, t in SIGNS:
                    roots = [x for x in range(1, q)
                             if (1+s*pow(x, u, q)+t*pow(x, v, q)) % q == 0]
                    ratios = {x*pow(y, -1, q) % q for x in roots for y in roots if x != y}
                    count = len(roots)*(len(roots)-1)
                    if b == c and not twist:
                        if count > q-2 and bad is None:
                            bad = (q, e, b, s, t, roots)
                        continue
                    assert gcd(u, v) == 1 and count == len(ratios) <= q-2
                    for x in roots:
                        repeated += (s*u*pow(x, u, q)+t*v*pow(x, v, q)) % q == 0
                    pairs += count
                    cases += 1
    assert bad and repeated
    assert 457 in primes_through(457) and 457 % 8 == 1
    counts = [sum((1+pow(x, 24, 457)+pow(x, v, 457)) % 457 == 0
                  for x in range(1, 457)) for v in (72, 73)]
    assert counts == [24, 2] and 24*23 > 455
    print("Corrected sign polynomials, ratios, repeated roots, failure", cases, pairs, repeated, bad)

    tests = exceptional = 0
    for n in range(3, 256, 2):
        units = [x for x in range(n) if gcd(x, n) == 1]
        draw = [x for x in units if g.jacobi(x, n) == -1]
        if not draw:
            assert g.is_square(n)
            continue
        assert 2*len(draw) == len(units)
        for q in primes_through(n):
            if n % q == 0:
                sizes = Counter(x % q for x in draw)
                assert (q-1)*max(sizes.values()) <= 2*len(draw)
                exceptional += len(sizes) < q-1
                tests += 1
    # Coefficient chosen after reading x can force zero everywhere except at -1.
    assert all((1+x+(-(1+x)*pow(x, -2, 43) % 43)*x*x) % 43 == 0 for x in range(1, 42))
    assert 41*40 > 43-2 and exceptional
    print("Jacobi marginals, proper local restrictions", tests, exceptional)


def signed_orbit_checks():
    counts = Counter()
    for q in primes_through(43)[1:]:
        units = range(1, q)
        for restricted in (False, True):
            if restricted and q % 4 != 1:
                continue
            inputs = [x for x in units if not restricted or g.jacobi(x, q) == -1]
            half = len(inputs)//2
            for e, b, c in product(units, (0, 1), (0, 1)):
                u = e+b
                v = 3*u+c-b+int(b == c)
                image = Counter()
                roots = set()
                for x in inputs:
                    y, z = pow(x, u, q), pow(x, v, q)
                    for s, t in SIGNS:
                        pair = (s*y % q, t*z % q)
                        image[pair] += 1
                        if (1+sum(pair)) % q == 0:
                            assert x not in roots
                            roots.add(x)
                assert len(image) == 4*half and set(image.values()) == {2}
                line = [p for p in image if (1+sum(p)) % q == 0]
                assert 2*len(line) == len(roots)
                ratios = {(i*pow(k, -1, q) % q, j*pow(l, -1, q) % q)
                          for i, j in line for k, l in line if i != k}
                assert all(i != j and i != 1 and j != 1 for i, j in ratios)
                forbidden = 2*sum(gcd(n, half) for n in (u, v, v-u))-2
                assert len(ratios) == len(line)*(len(line)-1) <= len(image)-forbidden
                counts[restricted, 'cases'] += 1
                counts[restricted, 'roots'] += len(roots)
                counts[restricted, 'ratios'] += len(ratios)
    print("Four signs by coset", dict(counts))


def signed_prices():
    # Summing over the entire scheduled chain also pays for unreached positions.
    average = arb(60_000)+arb(str(SLOW))*(HEIGHT+1)/2
    print("Mean remaining upper allowance", average.str(17))
    for k in (1 << 55, K):
        w = k//64
        root = arb(A*k).sqrt()
        scale = arb(A*k+1).sqrt()/root
        ordinary = 2*arb(2).sqrt()*scale+1/root
        excess = (4-2*arb(2).sqrt())*scale+1/root
        interval = (8+12*arb(w)/k)/root
        for signs in ([], [3], primes_through(31)[1:]):
            modulus = prod(signs)
            assert w > modulus
            position = interval*(ordinary/arb(w).log()
                                 + excess/((1 << len(signs))*(arb(w)/modulus).log()))
            chance = position*HEIGHT
            print("K, sign modulus, position, job", k, modulus, position.str(15), chance.str(15))
            for price in (arb(ALLOWANCE), average):
                for jobs, years in CAMPAIGNS:
                    refund = chance*price*jobs/YEAR
                    fraction = refund/arb(years)
                    print("Jobs, seconds per slot, years, %, ratio", jobs,
                          *(v.str(14) for v in (position*price, refund, 100*fraction, 1/(1-fraction))))
                    if k == K and modulus > 3:
                        gate = ".0001" if price > 2_000_000 else ".00005"
                        assert fraction < arb(gate)


def pricing():
    assert HEIGHT*SLOW+60_000 < ALLOWANCE
    assert 26_787+318*80+4_106 < 60_000
    for k in (1 << 55, K):
        q_min = A*k
        root = arb(q_min).sqrt()
        constant = ((arb(q_min+1)).sqrt()+arb(1)/2)/root
        divisors = (HEIGHT*arb(2).log()/arb(q_min).log()).floor().unique_fmpz()
        worst = 2*constant*int(divisors)/root
        direct = 24*constant*(1+1/arb(q_min))/(root*arb(k).log())
        w = k//64
        interval = 2*constant*(8+12*arb(w)/k)/(root*arb(w).log())
        assert 0 < interval < direct < worst < 1
        print("K, divisor ceiling, per check worst, BT, interval, break-even s",
              k, divisors, *(x.str(14) for x in (worst, direct, interval, interval*ALLOWANCE)))
        for jobs, years in CAMPAIGNS:
            for rate in (direct, interval):
                probability = rate*4*HEIGHT
                saved = probability*jobs*ALLOWANCE/YEAR
                fraction = saved/arb(years)
                print("Jobs, full-probe probability, years, %, ratio, below .03%",
                      jobs, *(x.str(13) for x in (probability, saved, 100*fraction, 1/(1-fraction))),
                      fraction < arb(".0003"))

    # Geometric sum of exponents bounds the log heights of all signed comparisons.
    for binary in (True, False):
        last = []
        for bits in range(1, 65):
            if binary:
                # At bit i: exponents up to 2^i−1, plus at most one for equal bits.
                limit = 4*((1 << (bits+1))-8+max(0, bits-2)) if bits >= 3 else 0
            else:
                # At product i every prior exponent is at most 2^i.
                limit = 4*((1 << (bits+1))-2+bits)
            chance = min(arb(1), limit*arb(3).log()/(K*arb(A*K).log()))
            costs = [100*jobs*ALLOWANCE*chance/(YEAR*arb(years)) for jobs, years in CAMPAIGNS]
            if all(cost < arb(".01") for cost in costs):
                last.append(bits)
            if bits in (24, 32, 40, 48, 49, 50, 56):
                print("Binary, bits, literal probability, % ceilings", binary, bits,
                      *(x.str(13) for x in (chance, *costs)))
        print("Binary, last passing step", binary, max(last))


def classify(x, y, z, n):
    """One symbol for four signs, disambiguating a vanishing product."""
    zz = z*z % n
    combined = ((x+y)**2-zz)*((x-y)**2-zz) % n
    if g.jacobi(combined, n):
        return False
    if combined:
        return True
    return any(r and not g.jacobi(r, n) for s, t in SIGNS if (r := (x+s*y+t*z) % n))


def visit(a, n, bits, *, trace=None):
    x = a
    y = x*x % n
    if bits[1] == "1":
        y = y*a % n
    for i in range(2, len(bits)):
        z = y*y % n
        if bits[i] == "1":
            z = z*a % n
        last = z*a % n if bits[i] == bits[i-1] else z
        result = classify(x, y, last, n)
        if trace is not None:
            trace.append(result)
        elif result:
            return i, z
        x, y = y, z
    return None, y


def direct(a, n, bits):
    """Integer reference using four individual unit tests on every triple."""
    x = int(a)
    values = [x]
    for bit in bits[1:]:
        x = x*x*int(a)**int(bit) % n
        values.append(x)
    answer = []
    for i in range(2, len(bits)):
        x, y, z = values[i-2:i+1]
        if bits[i-1] == bits[i]:
            z *= int(a)
        answer.append(any(1 < gcd(x+s*y+t*z, n) < n for s, t in SIGNS))
    return answer


def ordinary(a, n, bits):
    x = a
    for bit in bits[1:]:
        x = x*x % n
        if bit == "1":
            x = x*a % n
    return x


def candidates(length, start, primes):
    rng = Random(202612212401+length)
    sieves = []
    low = 0
    for cut in CUTS:
        sieves.append(g.mpz(prod(q for q in primes if low < q <= cut and q % (2*length) == 1)))
        low = cut
    rows = []
    timing = [0.0]*3
    draws = 0
    for d in range(start, start+20_000, 2):
        if d % 3 == 0 or g.is_power(d):
            continue
        base = 16*d
        n = base**length+1
        passed = 0
        for j, sieve in enumerate(sieves):
            begin = process_time()
            accepted = g.gcd(sieve, n) == 1
            timing[j] += process_time()-begin
            if not accepted:
                break
            passed += 1
        if not passed:
            continue
        prime = predecessor(n, base)
        assert bool(fmpz(n).is_prime()) == prime
        assert g.jacobi(3, n) == -1
        while True:
            draws += 1
            witness = rng.randrange(1, n)
            if g.jacobi(witness, n) == -1:
                break
        radical = prod(int(q) for q, _ in fmpz(d).factor())
        h = d**length//radical
        bits = format(h, "b")+"0"*(4*length-1)
        assert int(bits, 2) == (n-1)//(2*radical)
        rows.append((d, n, prime, passed, bits, witness))
        if len(rows) == 256:
            break
    assert len(rows) == 256
    print("L, last d, draws, incremental screen CPU", length, rows[-1][0], draws,
          *(round(v, 6) for v in timing))
    return rows


def panel(length, start, primes):
    rows = candidates(length, start, primes)
    digest = sha256()
    for random in (False, True):
        data = []
        for j, (d, n, prime, depth, bits, witness) in enumerate(rows):
            a = g.mpz(witness if random else 3)
            modulus = g.mpz(n)
            before = process_time()
            endpoint = ordinary(a, modulus, bits)
            middle = process_time()
            hit, state = visit(a, modulus, bits)
            after = process_time()
            used = hit if hit is not None else len(bits)-1
            assert endpoint == g.powmod(a, int(bits, 2), n)
            assert state == g.powmod(a, int(bits[:used+1], 2), n)
            assert not prime or hit is None
            if j < 8 or hit is not None:
                trace = []
                visit(a, modulus, bits, trace=trace)
                assert trace == direct(int(a), n, bits)
                first = next((i for i, v in enumerate(trace, 2) if v), None)
                assert hit == first
            digest.update(f"{d} {int(prime)} {depth} {a} {hit}\n".encode())
            data.append((depth, prime, hit is not None, len(bits)-1, used,
                         middle-before, after-middle))
        for i, cut in enumerate(CUTS):
            selected = [r for r in data if r[0] > i]
            count = len(selected)
            _, labels, flags, total, used, plain, stopped = zip(*selected, strict=True)
            assert sum(labels) > 0 and count > sum(flags)
            print("Panel", length, int(random), cut, count, sum(labels), sum(flags),
                  sum(total), sum(used), round(count/(count-sum(flags)), 7),
                  round(sum(plain), 6), round(sum(stopped), 6),
                  sum(used)*100 < 99*sum(total) and sum(stopped) < sum(plain))
    assert digest.hexdigest() == PANEL_HASHES[length]
    print("Row SHA256", digest.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all prime-retention checks")
    with ctx.workprec(192):
        local_checks()
        pricing()
        signed_orbit_checks()
        signed_prices()
        # 1+1+3 vanishes over the prime five. Whole-modulus zeros are inconclusive.
        assert not classify(1, 1, 3, 5)
        pool = primes_through(CUTS[-1])
        for level, first in ((8, 71_000_001), (16, 72_000_001), (32, 73_000_001)):
            panel(level, first, pool)
