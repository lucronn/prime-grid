"""Test single-checkpoint and direct witnesses for shifted generalized Fermat numbers."""

from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from math import ceil

from flint import fmpz
from gmpy2 import powmod

from gfn_early_sign import decide
import gfn_bases as base


def stream(d, shift, j, witness, modulus, *, seed=None, flip=False, multiplier=None):
    """Read D^L MSB first, followed by the known zero tail."""
    length = 1 << j
    value = witness if seed is None else seed
    scalar = witness if multiplier is None else multiplier
    words = bin(d**length)[3:]
    for i, bit in enumerate(words):
        value = value*value % modulus
        if (bit == "1") != (flip and i == len(words)-1):
            value = value*scalar % modulus
    for _ in range(shift*length-1):
        value = value*value % modulus
    return value


def signals():
    counts = Counter()
    damaged = Counter()
    for shift, j in product((14, 17), (3, 4, 5)):
        length = 1 << j
        for d in range(1501, 4096, 2):
            if d % 3:
                continue
            b = d << shift
            n = b**length+1
            witness = 7 if d % 5 == 0 else 5
            if witness == 7 and n % 7 not in (3, 5, 6):
                continue
            e = (n-1)//2
            assert (1 << (shift*length))**2 > n
            assert fmpz(witness).jacobi(fmpz(n)) == -1
            prime = bool(fmpz(n).is_prime())
            direct = int(powmod(witness, e, n))
            assert (direct == n-1) == prime
            counts[witness, prime] += 1
            if counts[witness, prime] <= 12:
                assert stream(d, shift, j, witness, n) == direct
                for key, options in (("seed", {"seed": 3}), ("bit", {"flip": True}),
                                     ("base", {"multiplier": 3})):
                    same = stream(d, shift, j, witness, n, **options) == direct
                    damaged[key, same] += 1
            # A wrong subgroup or sign choice could lose primes even if the main
            # arithmetic is correct. Keep three throughout the control chain.
            plus = int(powmod(3, (n-1)//(2*length), n))
            assert not prime or plus == 1
            routed = plus == 1 and direct == n-1
            assert routed == prime
            counts["routed", prime] += plus == 1
            if witness != 5:
                continue
            for extra in (1, 6):
                status, y = decide(b, n, j, shift, extra)
                assert y == plus
                assert (status == "earlier" or (status == "fallback" and direct == n-1)) == prime
                counts[extra, status] += 1
            u = b**(length//2)
            assert u % 5 == 1 and (u*u+1) == n
            assert (2*u-1)*(2*u+1)+5 == 4*n
            a = 1+2*u
            assert fmpz(a).jacobi(fmpz(n)) == -1
            assert fmpz(1-2*u).jacobi(fmpz(n)) == 1
            positive = int(powmod(a, e, n))
            assert (positive == n-1) == prime
            assert int(powmod(2-u, e, n)) == positive
            if prime:
                assert int(powmod(1-2*u, e, n)) == 1
                counts["conjugate rejects prime"] += 1
    assert all(counts[w, outcome] for w, outcome in product((5, 7), (True, False)))
    assert all(damaged[key, False] > 0 for key in ("seed", "bit", "base"))
    # Composite outside the family with 3^((N-1)/8)=1.
    assert pow(3, 15, 121) == 1 and not fmpz(121).is_prime()
    print("Fresh decisions", dict(counts))
    print("Perturbation and equality with correct terminal", dict(damaged))


def seventh():
    """For j=22 the power on nonzero residues modulo seven reduces to four."""
    least, largest = base.LOW-2, base.HIGH+2
    residues = [r for r in range(15, 210, 30) if (r << 53) % 7 in (2, 3, 4, 5)]
    assert len(residues) == 4
    count = 0
    for r in range(15, 210, 30):
        n = (pow(r << 53, 1 << 22, 7)+1) % 7
        assert (r in residues) == (pow(n, 3, 7) == 6)
        if r in residues:
            count += len(range(least+(r-least) % 210, largest+1, 210))
    total = len(range(least+(15-least) % 30, largest+1, 30))
    excluded = sum(len(range(least+(r-least) % 210, largest+1, 210))
                   for r in range(15, 210, 30) if (r << 53) % 7 in (0, 1, 6))
    assert total-excluded == count
    print("Seventh residues, admissible D, unused D", residues, count, excluded)


def costs():
    """Reproduce the extension with prices from the earlier offline replays."""
    year = D(base.YEAR)
    rate = D(".007261895029052734")
    m_jobs, m_steps = 142_240, 47_805_229_551_034
    main_m = (D("1.01")*m_steps+m_jobs*(360525+10+96*1033))*rate+4624*m_jobs
    replay = (360525+40+7680)*D(".7898870832577813")+11*D("196.405")
    mixed, plain = base.archived_rates()["paired"]
    primary = D("1.10")*(110894726*mixed+222298111*plain)+4624
    wide = D("1.10")*32*86400+4624
    extended = D("1.10")*(333192837*D(".006885231")+110894726*D(".011020750"))+4624
    screens = 6468973*60+4345755*15360
    fixed = main_m+replay+100*year+41*wide+screens
    new_cap = 320_000
    current = fixed+1804349*(primary+1)+82*extended
    assert abs(current/year-D("144835.19518055")) < D("1e-7")
    old = D("144980.43446411422")*year
    margin = old-current
    print("Primary, wide, full five, scheduled years, margin years",
          primary, wide, extended, current/year, margin/year)
    for possible in (0, 1, 41, 42, 632, 633, 320_000):
        extra = 2*extended*max(0, possible-41)
        print("Plus hits, reserved years incl overruns", possible, (current+extra)/year)
    assert ceil(margin/(2*extended)) == 592
    charged_mixed = D("1.10")*110894726*mixed
    print("Slowdown ceilings, whole primary and mixed-only",
          margin/(new_cap*primary), margin/(new_cap*charged_mixed))
    # Pool the earlier allocations at the worst replay price. Keep the
    # winning audit separate even after the last in-flight ambiguity pair.
    reserve = 41*wide + 82*extended
    for disputes in (40, 80):
        singles = 1+disputes
        pairs = int((reserve-singles*extended)//(2*extended))
        assert (2*pairs+singles)*extended <= reserve < (2*pairs+singles+2)*extended
        delta = singles*extended-41*wide
        print("Dispute runs, pair ceiling, full 41-pair price, ms ceiling",
              disputes, pairs, (current+delta)/year,
              1000*mixed*(1+(margin-delta)/(new_cap*charged_mixed)))
    print("Pooled mixed ceiling ms", 1000*mixed*(1+margin/(new_cap*charged_mixed)))
    for percent in (0, 1, 2, 3, 5):
        print("Switch case, extra mixed %, calendar", percent,
              (current+new_cap*charged_mixed*percent/100)/year)
    for reserve in (wide, extended, 2*extended):
        trials = int((year-reserve)//(primary+1))
        print("One-year reserve, primary slots, slack", reserve, trials,
              year-reserve-trials*(primary+1))


if __name__ == "__main__":
    signals()
    seventh()
    with localcontext() as ctx:
        ctx.prec = 45
        costs()
