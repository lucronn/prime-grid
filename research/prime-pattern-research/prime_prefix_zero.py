"""Shared Proth prefix. Independent counts and upper bounds on a Jacobi zero."""

from collections import Counter
from fractions import Fraction as Q
from math import gcd, isqrt, prod

from flint import arb, ctx

from character import jacobi
from structure import primes_through


S = 166_096_404
QUOTA = 4_972_340
BLOCK = 100_000_000
TRIAL = primes_through(17)[1:]
BASES = primes_through(127)[1:]


def replay():
    """Test each individual zero against a single direct power at the midpoint."""
    small = primes_through(32_768)[1:]
    counts = Counter()
    for s in range(10, 16):
        for k in range(2**(s-1)+1, 2**s, 2):
            n = k*2**s+1
            if any(n % p == 0 for p in TRIAL):
                continue
            counts["rows"] += 1
            limit = isqrt(n)
            prime = all(n % p for p in small if p <= limit)
            counts["primes"] += prime
            # For n=1 mod 8, the first nonresidue or nonunit must be an odd prime.
            base = next(p for p in BASES if pow(n, (p-1)//2, p) != 1)
            if n % base == 0:
                assert not prime
                counts["seed exit"] += 1
                continue
            assert jacobi(base, n) == -1
            hit = gcd(pow(base, k << (s//2), n)-1, n) != 1
            individual = any(jacobi(pow(base, k << i, n)+sign, n) == 0
                             for i in range(s//2) for sign in (-1, 1))
            assert hit == individual
            assert prime == (pow(base, k << (s-1), n) == n-1)
            assert not (prime and hit)
            counts["hits"] += hit
            counts["full"] += s-1+k.bit_length()-1+k.bit_count()-1
            counts["saved"] += hit*(s-1-s//2)
    print("Independent midpoint census", dict(counts))
    assert (counts["rows"], counts["primes"], counts["hits"]) == (5824, 1678, 611)
    assert counts["full"] == 193_389 and counts["saved"] == 3913


def period_controls():
    """Enumerate the r|k, p|N classes only, then inspect every wheel residue."""
    wheel = (3, 5, 7, 11)
    period = prod(wheel)
    survival = prod(Q(q-1, q) for q in wheel)
    checked = wrong = 0
    for p in (13, 17, 29):
        for r in (1, 3, 5, 7, 9, 15, 21, 35, 55, 105):
            step = 2*p*r
            m = 2**8
            start = next(k for k in range(r, step, 2*r) if (k*m+1) % p == 0)
            size = period//gcd(r, period)
            counts = Counter()
            for j in range(size):
                n = (start+step*j)*m+1
                assert n % p == 0
                if gcd(n, period) > 1:
                    continue
                base = next((q for q in wheel if jacobi(q, n) < 0), None)
                counts[base] += 1
            eligible = [q for q in wheel if r % q]
            conditional = prod(Q(q-1, q) for q in eligible)
            assert conditional == survival*prod(Q(q, q-1) for q in wheel if r % q == 0)
            for q in wheel:
                predicted = conditional/2**(1+eligible.index(q)) if q in eligible else 0
                assert counts[q] == size*predicted
                wrong += counts[q] != size*conditional/2**(1+wheel.index(q))
                checked += 1
            assert counts[None] == size*conditional/2**len(eligible)
    assert wrong > 0
    print("First-sign classes and wrong independent answers", checked, wrong)


def cofactor_controls():
    """Cover shared two-parts and count the admissible cofactor progression directly."""
    count = 0
    for s in range(5, 11):
        m = 2**s
        for f in range(3, m, 2):
            for r in range(1, min(f, 31), 2):
                if (f-1) % r:
                    continue
                first = pow(f, -1, m)
                total = sum(p % r == 1 % r for p in range(first, m*m//f+1, m))
                assert total <= 1+Q(m, f*r)
                count += 1
    print("Outer cofactor progressions", count)


def first_sign_terms():
    """Bound additive charges for skipping bases dividing r, before trial normalization."""
    total = [arb(0), arb(0), arb(0)]
    last = arb(0)
    weighted = constant = arb(1)
    for a in BASES:
        height = arb(a).log()/arb(2).log()
        total[0] += (height-last)*weighted
        total[1] += (height.sqrt()-last.sqrt())*weighted
        total[2] += (height-last)*constant
        weighted *= arb(a)/(2*(a-1))
        constant *= (1+arb(a)/(a-1))/2
        last = height
    print("First-base log, root log and endpoint", *(x.str(12) for x in total))
    assert total[0] < arb("2.64") and total[1] < arb("1.61") and total[2] < 12


def limits():
    ctx.prec = 224
    assert len(BASES) == 30
    assert 2*2**26+26+512+256+5-(S-2) < -31_000_000
    assert arb(1).exp()/2 < arb("1.36")
    assert 1+S*arb(2).log() < 2**27
    height = len(BASES)*7*2**(80+2*64)
    assert height < 2**216
    high_v = Q(2**27+4, 2**80)
    middle = len(BASES)*(Q(2**27, 2**64)+Q(4, 2**80))+high_v+Q(1, 2**39)
    far = 4*Q(2**27, 2**64)+4*Q(2**27, 2**80)+4*high_v+Q(1, 2**256)
    other = middle+far+Q(".068")/2**len(BASES)+Q(1, 2**256)
    assert other < Q("1e-9")
    print("Outer ranges, late base and period risk", float(other))

    def harmonic(limit):
        return arb("1.36")*(1+arb(limit).log()/2)

    first_sign_terms()
    short = arb(0)
    union = arb(0)
    weighted_short = arb(0)
    weighted_union = arb(0)
    for b in range(26, 256):
        p = arb(2)**b
        density = harmonic(p)
        alpha = 112/(b*p)
        short += density*(alpha+1/p)+arb(".68")*(2*alpha).sqrt()
        beta = 3*(7/(2*b*p)).sqrt()
        cut = 1/(2*beta)
        assert cut > 1 and cut < p
        union += (beta*harmonic(cut)+arb("1.36")/(4*cut)
                  +density/(2*cut**2)+(b+1)*density/p)
        q = (b*p/(32*arb("2.64"))).sqrt()
        assert q > 1 and q < p
        weighted_short += (8/(b*p)*(arb("2.64")*arb("1.36")*q+12*harmonic(q))
                           +arb("1.36")/(4*q)+density/(2*q**2)+density/p)
        mean = 3*arb("1.61")/(2*b*p).sqrt()
        split = 1/(2*mean)
        assert split > 1 and split < p
        weighted_union += (mean*harmonic(split)+arb("1.36")/(4*split)
                           +density/(2*split**2)+(b+1)*density/p)
    assert weighted_short < short and weighted_union < union
    # Sort each prime list across the full interval before integrating reciprocals.
    y, end, cut = arb(2)**26, arb(2)**256, arb(2)**19
    c = 32/(26*y)
    assert 1+arb.pi()/arb(2).log() < arb("5.54")
    sorted_short = (arb("1.36")*arb.pi()*arb("1.61")*c.sqrt()/4
                    +12*harmonic(end)*c/2+harmonic(end)/y)
    sorted_union = (arb("1.61")*arb("5.54")*harmonic(cut)/(2*26*y).sqrt()
                    +256*harmonic(cut)/y+harmonic(end)/y
                    +(end/y).log()*(arb("1.36")/(4*cut)+harmonic(end)/(2*cut**2)))
    assert sorted_short < weighted_short and sorted_union < weighted_union
    print("Dyadic then weighted bounds",
          *(v.str(13) for v in (short, union, weighted_short, weighted_union)))
    conversion = arb(BLOCK)/(arb(".999319")*QUOTA)
    for name, bound, j, ceiling in (("four", sorted_short, 4, ".000346"),
                                   ("any", sorted_union, 0, ".002335"),
                                   ("half", sorted_union, S//2, ".002335")):
        raw = arb(".068")*bound+arb("2.625e-7")+arb("1e-9")
        selected = conversion*raw
        assert selected < arb(ceiling)
        full = QUOTA*arb("26.11")/arb("365.25")
        tail = QUOTA*(S-1-j)*arb(".0066899224")/31_557_600
        saving = selected*tail
        print(name, "small sum, raw, selected, full ceiling years, tail years, seconds per job",
              *(v.str(13) for v in (bound, raw, selected, selected*full, saving,
                                     saving*31_557_600/QUOTA)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the census and price assertions")
    limits()
    replay()
    period_controls()
    cofactor_controls()
