"""Account for the dependence of mixed and plain interval counts on the same d."""

from decimal import Decimal as D, localcontext
from functools import cache

from gfn_checks import SPAN, lengths
from gfn_discovery import MIXED, PLAIN
from gfn_discovery_skipped_price import RATES, inputs
from gfn_discovery_parity_rates import YEAR_MS


def full(size, block):
    return ((size-1)//block)*block


M = full(SPAN,MIXED)
P = full(SPAN,PLAIN)


def guaranteed(s):
    return (316-2*s)*M, (2*s-1)*P


def enumerate_steps(mixed, plain):
    """Walk the actual span plan, excluding the transition span and first intervals."""
    result = [0,0]
    position = 0
    for size in lengths(mixed+plain,PLAIN):
        end = position+size
        if end<=mixed or position>=mixed:
            phase = int(position>=mixed)
            block = (MIXED,PLAIN)[phase]
            start = position+(size-1)%block+1
            for _ in range(start,end,block):
                result[phase] += block
        position = end
    assert position==mixed+plain
    return result


@cache
def audit():
    phases, _, prior, _ = inputs()
    assert len(phases)==61 and prior==(298*M,P)
    # The correction for small remainders uses only plain spans.
    for rem in range(1,PLAIN+1):
        pair = list(lengths(SPAN+rem,PLAIN))
        assert len(pair)==2 and sum(pair)<=2*SPAN-1
        assert sum(full(size,PLAIN) for size in pair)>=P
    shifts = set()
    direct = 0
    for d,(low,high,plain) in phases.items():
        s = (d & -d).bit_length()-1
        shifts.add(s)
        assert plain==2*s*SPAN-1 and 1<=s<=9
        assert 316*SPAN+PLAIN<low+plain<=high+plain<318*SPAN
        counts = guaranteed(s)
        assert 100*sum(counts) >= 104*sum(prior)
        for m in (low,high):
            actual = enumerate_steps(m,plain)
            assert all(a>=b for a,b in zip(actual,counts,strict=True))
            direct += 1
    assert {1,9} <= shifts
    for s in shifts:
        plain = 2*s*SPAN-1
        for rem in (0,1,PLAIN,PLAIN+1,SPAN-1):
            actual = enumerate_steps(317*SPAN+rem-plain,plain)
            assert all(a>=b for a,b in zip(actual,guaranteed(s),strict=True))
            direct += 1
    # Additional work beyond the earlier guarantee is affine in s.
    for mixed_gain,plain_gain in ((1,1),(5,4),(4,5),(0,1),(1,0)):
        def value(s):
            a,b = guaranteed(s)
            return (a-prior[0])*mixed_gain+(b-prior[1])*plain_gain
        assert min(map(value,shifts))==16*min(M*mixed_gain,P*plain_gain)
    print("Full steps per span",M,P,"shifts",sorted(shifts),"direct checks",direct)
    for s in (1,9):
        counts = guaranteed(s)
        print("Shift, guaranteed steps and increase %",s,*counts,100*(sum(counts)/sum(prior)-1))
    return prior


def extra_years(ratios, rates):
    """Additional saving under the same protective phase rates and setup costs."""
    with localcontext() as context:
        context.prec = 60
        audit()
        standard = tuple(map(max,zip(RATES,rates["S"],strict=True)))
        gains = [s-max(k,s*r) for s,k,r in zip(standard,rates["K"],ratios,strict=True)]
        assert min(gains)>0
        per_job = 16*min(M*gains[0],P*gains[1])
        print("Extra ms saved per primary", per_job)
        return {case.density: case.jobs*per_job/YEAR_MS for case,_ in inputs()[-1]}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable span checks")
    audit()
