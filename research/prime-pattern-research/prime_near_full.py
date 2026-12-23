"""Exercise the full-word near-square sieve and reprice its concurrent schedule."""

from decimal import Decimal as D
from math import ceil
from subprocess import run
from sys import argv

from flint import fmpz

from prime_near_depth import BITS, SIZE, YEAR, pilot
from prime_near_pipeline import LAUNCH_CAP, MOMENTS, ROOT, available, long_run, year


def word_checks(path):
    radix = 2**64
    changed = 0
    primes = []
    for side in (1, -1):
        p = 2**63+side
        for _ in range(1024):
            while p % 8 not in (1, 7) or not fmpz(p).is_prime():
                p += 2*side
            primes.append(p)
            p += 2*side
    crossing = " ".join(map(str, [64, *sorted(primes, reverse=True)]))
    reply = run([path], input=crossing+"\n", text=True, capture_output=True, check=True)
    assert reply.stdout.split()[-2:] == ["2048", "2048"]
    print("crossing primes, verified roots", len(primes), 2*len(primes))
    # Independent full integers for the formerly discarded 129th bit.
    p = radix-1
    for _ in range(2048):
        while p % 8 not in (1, 7) or not fmpz(p).is_prime():
            p -= 2
        a = p-1
        k = -a*a*pow(p, -1, radix) % radix
        quotient, low = divmod(a*a+k*p, radix)
        assert low == 0 and quotient < 2*p
        wrong = quotient % radix
        wrong -= p*(wrong >= p)
        changed += wrong != quotient % p
        assert quotient*radix % p == 1
        assert (a+a) % p == p-2 and (a+a) % radix != p-2
        p -= 2
    assert changed
    print("uncorrected carry errors out of 2048", changed)


def generation():
    bound = D(2)**32
    count = D("1.25506")*bound/bound.ln()
    assert count < 244_000_000
    blocks = ceil(244_000_000/510)+2*8192+2
    assert 2*(blocks*4096+32*2**20)+32*2**20 < 4*2**30
    # Queue bound in the added band using the complete Euler products.
    small = (D(2)**20).ln()
    large = bound.ln()
    ratio = D("1.782")*large*(1+1/(2*large**2))/(D("1.781")*small*(1-1/(2*small**2)))
    assert ratio.ln()+2*count/2**62 < D(".48")
    assert D("7.932")+25*D(".48") < 20
    assert 2*(bound/2*D("1e-7")+count*D("1e-6")) < 1000
    print("queue upper count, blocks per stream, queued visits/position",
          ceil(count), blocks, round(ratio.ln()+2*count/2**62, 9))
    for p in (2**32-5, 2**32-17, 2**32-65):
        for r in (1, 7):
            first = (p*p-1)//8
            if r == 7:
                first += ((6*p % 8)*p-6)//8
            assert (8*first+r) % p == 0 and 8*first+r >= p*p
            assert 8*(first-p)+r < p*p
            for offset in (0, 1, 2**20-1):
                advance, next_offset = divmod(offset+p, 2**20)
                assert 0 < advance <= 4096 and next_offset < 2**20


def price(rate):
    print("frozen root us", rate)
    ready = available(SIZE, LAUNCH_CAP, 10, rate)
    print("TF64 scan in years, survivor bounds",
          round(ready[64]/YEAR, 4), *[round(v, 10) for v in MOMENTS[64][-2:]])
    for linear in (D(0), D(".001")):
        print("historical and current 63")
        old = long_run(linear, 10, depth=63, root_us=ROOT)
        same = long_run(linear, 10, depth=63, root_us=rate)
        print("new 64")
        full = long_run(linear, 10, depth=64, root_us=rate)
        assert full < min(same, old)
        print("years saved vs old, vs same kernel", round(D(old-full)*86400/YEAR, 4),
              round(D(same-full)*86400/YEAR, 4))
        for ns in (20, 50):
            long_run(linear, ns, depth=64, root_us=rate)
        long_run(linear, 10, lower_rate=True, depth=64, root_us=rate)
        year(linear, rate)


if __name__ == "__main__":
    generation()
    if len(argv) == 3 and argv[1] == "--rate":
        price(D(argv[2]))
    elif len(argv) == 2:
        word_checks(argv[1])
        rate, _ = pilot(argv[1], BITS+(64,))
        price(rate)
    else:
        raise SystemExit("pass a compiled prime_near_pilot path or --rate MICROSECONDS")

