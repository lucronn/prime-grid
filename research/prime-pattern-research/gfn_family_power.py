"""Compare factorized and direct exponent preparation, then price private finishing."""

from argparse import ArgumentParser
from decimal import Decimal as D
from hashlib import sha256
from math import prod
from time import process_time

from flint import arb, ctx, fmpz
from gmpy2 import mpz

from gfn_bits import check_odd
from gfn_discovery_parity_grid import LOW, N, VARIABLE
from gfn_discovery_parity_price import YEAR, small_powers
from gfn_discovery_signed_middle_price import STEPS, blocks


# Lowest complete line rank on the public 42-bit mask (gfn_family_inventory.py).
CORE = 1_086_626_371_873_639_139_136_441_576_264_808_978_029_477_889
LINE = tuple(range(466,539,6))
SAMPLE = (466,484)
QUOTA = 1_591_069
BUDGET = D("95750.485438")
PREFIX_GROUPS = 812_599


def divide(value, divisor):
    q, r = divmod(value,divisor)
    if r:
        raise ArithmeticError("nonintegral exponent")
    return q


def split(d, s, n):
    shift = (d & -d).bit_length()-1
    u = d >> shift
    w = prod(small_powers(d))
    assert u**16 % w == 0
    return u, s*s*w, shift*n-1


def validate(d, s, n, odd, zeros):
    """Recover the undivided numerator using separately derived side powers."""
    u = d
    shift = 0
    while u % 2 == 0:
        u //= 2
        shift += 1
    side = s*s
    for p in range(5,u+1,2):
        if u % p == 0 and fmpz(p).is_prime():
            power = p
            while power < 2**37:
                power *= p
            side *= power
    if not odd & 1 or shift*n != zeros+1:
        raise ArithmeticError("incorrect odd part or zero suffix")
    # gfn_bits uses a fresh FLINT computation by (x-1)(x+1)+1.
    check_odd(odd*side,u*s,n)


def stream(odd, zeros):
    mixed = odd.bit_length()-1
    data = odd.to_bytes((mixed+8)//8,"big")
    first = 8*len(data)-mixed
    assert data[0].bit_length() == 9-first
    # Endpoints of the odd stream, internal byte boundaries, and the zero tail.
    for offset in (0,1,7,8,mixed//2,mixed-71,mixed-1,mixed,mixed+zeros-1):
        if offset < 0:
            continue
        length = min(137,mixed+zeros-offset)
        high = mixed-offset
        low = high-length
        expected = int(odd[max(0,low):high]) << max(0,-low) if high>0 else 0
        start = first+offset
        end = start+length
        a,b = start//8,(end+7)//8
        actual = int.from_bytes(data[a:b].ljust(b-a,b"\0"),"big")
        assert (actual >> (-end % 8)) & ((1 << length)-1) == expected
    return len(data),sha256(data).hexdigest()


def prepare():
    """Generate two fee-matched samples, keeping only the common power between jobs."""
    fields = [p for p in VARIABLE if CORE % p == 0]
    assert prod(fields) == CORE and len(fields) == 5
    print("Shared field primes", fields)
    results = {}
    for mode in ("direct","shared"):
        t0 = process_time()
        common = divide(mpz(CORE)**N, CORE*CORE) if mode=="shared" else None
        generate = process_time()-t0
        print(mode,"cold common CPU seconds",round(generate,6))
        checks = packing = 0.
        for d in SAMPLE:
            t0 = process_time()
            u,w,zeros = split(d,CORE,N)
            if common is None:
                odd = divide(mpz(u*CORE)**N,w)
            else:
                odd = common*divide(mpz(u)**N,w//(CORE*CORE))
            t1 = process_time()
            validate(d,CORE,N,odd,zeros)
            t2 = process_time()
            report = (odd.bit_length(),zeros,*stream(odd,zeros))
            t3 = process_time()
            assert results.setdefault(d,report) == report
            generate += t1-t0
            checks += t2-t1
            packing += t3-t2
            print(mode,d,"bits, zeros, bytes, SHA-256", *report,
                  "generate, verify, pack+hash", *(round(x,6) for x in (t1-t0,t2-t1,t3-t2)))
            del odd
        print(mode,"totals, CPU seconds", *(round(x,6) for x in
              (generate,checks,packing,generate+checks+packing)))


def controls():
    # Small enough for complete arbitrary-precision powers with the original fields.
    corrupt = passes = total = 0
    for d in LINE:
        for n in (16,32):
            u,w,zeros = split(d,CORE,n)
            odd = divide(mpz(CORE)**n,CORE**2)*divide(mpz(u)**n,w//CORE**2)
            validate(d,CORE,n,odd,zeros)
            stream(odd,zeros)
            for altered, suffix in ((odd ^ 1, zeros), (odd ^ 2, zeros),
                                    (odd ^ (1 << (odd.bit_length()-1)),zeros),
                                    (odd+2*(u**n//(w//CORE**2)),zeros), (odd,zeros-1)):
                try:
                    validate(d,CORE,n,altered,suffix)
                except ArithmeticError:
                    corrupt += 1
                else:
                    raise AssertionError("accepted a corrupted exponent")
            p = (d*CORE)**n+1
            common = 2**(n-1)*CORE**(n-2)
            private = (d//2)**n//prod(small_powers(d))
            assert private*common == int(odd) << zeros
            assert 2*w*common*private == p-1
            shared = pow(pow(3,common,p),private,p)
            assert shared == pow(3,(p-1)//(2*w),p)
            powers = [q**2 for q in VARIABLE if CORE%q==0]+small_powers(d)
            assert prod(powers) == w
            for side in [1]+powers:
                assert pow(shared,w//side,p) == pow(3,(p-1)//(2*side),p)
            total += 1
    print("Reduced production-family cases, rejected corruptions",total,corrupt)

    # For small toy candidates keep one copy of each odd prime dividing the base.
    # A sign pass on a prime can still be inconclusive on a side.
    counts = [0,0]
    total = 0
    for s in (5,7,11,13,17,19):
        for d in range(2,42,2):
            if d%3 == 0 or d%s == 0:
                continue
            sides = [q for q in range(3,d+1,2) if d%q==0 and fmpz(q).is_prime()]+[s]
            w = prod(sides)
            for n in (2,4,8):
                p = (s*d)**n+1
                common = 2**(n-1)*s**(n-1)
                private = (d//2)**n//(w//s)
                assert common*private*2*w == p-1
                z = pow(pow(3,common,p),private,p)
                signs = [pow(z,w//q,p) for q in [1]+sides]
                assert signs == [pow(3,(p-1)//(2*q),p) for q in [1]+sides]
                prime = bool(fmpz(p).is_prime())
                counts[prime] += 1
                if signs[0] == p-1 and p-1 not in signs[1:]:
                    # The guaranteed order contains every prime power here.
                    assert prime
                    passes += 1
                total += 1
    assert 0 < passes <= counts[1] < total
    print("Toy composites, primes and successful certificates", *counts,passes)


def sensitivity():
    # A width-five sliding window needs 16 odd powers. The first window
    # initializes the answer; reserve one extra product for table squaring.
    mixed = STEPS[0]
    assert LOW > 638*(1 << 149) and (N-2)*149 >= mixed
    assert N-1 >= STEPS[1]
    with ctx.workprec(192):
        worst = max((int(((N*arb(d//(d & -d)).log()-arb(prod(small_powers(d))).log())/
                          arb(2).log()).floor().unique_fmpz())+1,d)
                    for d in range(458,639,2) if d%3)
    width = 5
    products = (worst[0]+width-1)//width - 1 + (1 << (width-1))
    pairs = (QUOTA-PREFIX_GROUPS+1)//2
    print("Max private odd bits, d, dense operations, paired primaries",
          *worst,products,2*pairs)
    print("Bytes for 16 eleven-field tables with byte parity",16*(11*4+1)*N)
    rate = blocks.K_RATES[0]
    # Use the published rate as the common time unit; no benchmark credit.
    times = 2*pairs*rate/(1000*YEAR)
    print("Common T4-year exposure", times*mixed)
    for ratio in (1,2,3):
        overhead = times*ratio*products
        exposure = times*mixed
        print("Extra product ratio, overhead, break-even %, 1% campaign threshold %",
              ratio, round(overhead,5),round(100*overhead/exposure,6),
              round((100*overhead+BUDGET)/exposure,6))
        for discount in (1,2,5,10):
            net = exposure*discount/100-overhead
            print("Discount %, saving years, total %, speedup",discount,round(net,5),
                  round(100*net/BUDGET,5),round(BUDGET/(BUDGET-net),7))
    print("Upper bound if all starts lose 3600 seconds", (QUOTA+3169437)*D(3600)/YEAR)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    parser = ArgumentParser()
    parser.add_argument("--full",action="store_true",help="Include two full exponent preparations")
    args = parser.parse_args()
    controls()
    sensitivity()
    if args.full:
        prepare()
