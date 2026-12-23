"""Replay six geometric checks and a fresh coded equation on the full GFN schedule."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import localcontext
from itertools import accumulate, pairwise, product
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_stream as stream
import gfn_guarantee as recovery
import gfn_witness_budget as budget
from gfn_checks import lengths
from gfn_joint_rows import MIXED, TOTAL, joint, maximum_correction, rhs_cost


BLOCK = 2372
WEIGHTS = (1, 1, 2, 1, 4)


def coded_shifts(first, n):
    return [first+k*n+w.bit_length()-1 for k,w in enumerate(WEIGHTS)]


def weighted(values):
    return sum(v*w for v,w in zip(values,WEIGHTS,strict=True))


def grouped(seed, end, fresh, corrections, first, n, block, p):
    a, b, c, d, e = fresh
    left = pow(e,8,p)*c*d*end % p
    left = pow(left,4,p)*b % p
    left = left*left*end*a % p
    packed = pow(e*e*c,2,p)*a*b*d % p
    h = weighted(corrections)
    # Multiple seed factors can share the same shift, even with the packed input.
    insert = [(block,packed)] + [(j,seed) for j in coded_shifts(first,n)]
    insert.sort(reverse=True)
    top = max(insert[0][0],h.bit_length()-1)
    value = None
    for bit in range(top,-1,-1):
        triple = (h >> bit)&1
        if bit == top:
            if triple:
                value = 3 % p
        else:
            value = value*value*(3 if triple else 1) % p
        while insert and insert[0][0] == bit:
            _, factor = insert.pop(0)
            value = factor if value is None else value*factor % p
    assert not insert
    return left,value


def small():
    rng = Random(20261221037)
    count = 0
    for block,n,p in product((8,20,2372),(1,2,5,442),(8,11,25,77,257)):
        for first in (1,block-1,block):
            seed, end, *fresh = [rng.randrange(p) for _ in range(7)]
            for corr in ([0]*5, [1 << block,0,0,0,0],
                         [rng.getrandbits(block+k*n) for k in range(5)]):
                left = right = 1
                for k,w in enumerate(WEIGHTS):
                    x = end*pow(fresh[k],1 << k,p)
                    y = pow(fresh[k],1 << block,p)*pow(seed,1 << (first+k*n),p)*pow(3,corr[k],p)
                    left = left*pow(x,w,p) % p
                    right = right*pow(y,w,p) % p
                assert grouped(seed,end,fresh,corr,first,n,block,p) == (left,right)
                count += 1

    # Each row of this table needs at most five faults including erasures.
    feasible = set(range(12))
    for m, positions, values, period in (
        (5,(1,3),(1,4),4), (5,(0,2,3),(1,2,2),4),
        (13,(2,6,10),(1,1,1),6), (27,(1,3,5),(1,4,22),6),
    ):
        def row(k):
            return sum(v*pow(2,k*t,m) for t,v in zip(positions,values)) % m
        assert all(row(i) == row(i+period) for i in range(len(values)))
        assert weighted([row(i) for i in range(5)]) % m == 0
        assert len(values)+sum(bool(row(i)) for i in range(6)) <= 5
        feasible = {b for b in feasible if row(b) == 0}
    assert feasible == {8}
    print("Grouped power controls",count,"allowed spacing residues",feasible)


def accumulate_rows(samples, span, odd, indices):
    """Give each occurrence of k its own state and independent correction updates."""
    states = [[1]*len(indices) for _ in stream.MODULI]
    increments = [0]*len(indices)
    location = span.start
    for j, sample in zip(range(span.interiors+1),samples,strict=True):
        index, position, width, chunk, end = sample
        assert (index,position,width) == (j,location,span.block if j else span.first)
        assert chunk == stream.word(odd,location,width)
        location += width
        for slot,k in enumerate(indices):
            increments[slot] = (increments[slot] << k)+chunk
        if j == span.interiors:
            continue
        for i,p in enumerate(stream.MODULI):
            for slot,k in enumerate(indices):
                states[i][slot] = pow(states[i][slot],1 << k,p)*end[i] % p if j else end[i]
    assert location == span.start+span.size and all(end)
    return end,states,increments


def checked(samples, seed, span, odd, damage=False):
    assert span.block % 12 == 8 and span.interiors > 0
    end,states,increments = accumulate_rows(samples,span,odd,(*range(6),*range(5)))
    masks = []
    for i,p in enumerate(stream.MODULI):
        mask = 0
        for k,acc in enumerate(states[i][:6]):
            left = end[i] if k < 5 else end[i]*pow(acc,32,p) % p
            right = joint(acc,seed[i],k,span.first+k*span.interiors,span.block,
                          increments[k],p,k < 5)
            mask |= int(left != right) << k
        fresh = states[i][6:]
        if damage:
            fresh[0] = 3*fresh[0] % p
        left,right = grouped(seed[i],end[i],fresh,increments[6:],span.first,
                             span.interiors,span.block,p)
        masks.append(mask | (int(left != right) << 6))
    return end,tuple(masks)


def transition_controls(checker, step, data, offset, seed, span, odd, expected):
    total = 0
    for f in range(1,6):
        samples = stream.records(step,data,offset,seed,span,stream.polynomial(f))
        terminal,masks = checker(samples,seed,span,odd)
        assert all(x != y for x,y in zip(terminal,expected))
        for lost in range(128):
            if lost.bit_count() <= 1 or f+lost.bit_count() <= 5:
                assert all(mask & ~lost for mask in masks)
                total += len(masks)
    print("Fault masks checked at",span.start,total)


def controls(step, data, offset, seed, span, odd, expected):
    samples = stream.records(step,data,offset,seed,span)
    assert checked(samples,seed,span,odd,damage=True) == (expected,(64,64))
    transition_controls(checked,step,data,offset,seed,span,odd,expected)


def prices(span, mixed, totals):
    n = span.interiors
    # Fresh coded accumulators and geometric ones are charged separately.
    squares = (15+10)*(n-1)+5+8
    products = 11*(n-1)+1+15+1  # ordinary LHS, coded row, spare
    bounds = []
    for k in range(6):
        c = maximum_correction(BLOCK,k,span.first,n) if mixed else 0
        bounds.append(c)
        s,m = rhs_cost(BLOCK,k,span.first+k*n,c,k < 5)
        squares += s
        products += m
    top = max(BLOCK,max(coded_shifts(span.first,n)))
    bits = weighted(bounds[:5]).bit_length()
    squares += max(top,bits-1)
    products += int(bits > top)
    totals.update(squares=squares,products=products,widen=n+2,compare=8,spans=1)
    return bits+sum(c.bit_length() for c in bounds)


RATES = (6.885231,11.020750,.917122,.803926)
PLANS = (
    (budget.Terms(),budget.Plan(70,65,4609363,1838566,2460444,35840),177253),
    (budget.Terms(),budget.Plan(70,65,4705467,1877215,2511276,0),216076),
    (budget.Terms(debits=1),budget.Plan(70,65,4678695,1866438,2497185,0),205252),
)


def single_prices():
    """Full mixed and plain checks, arbitrary plain tail, extra mixed charge for five."""
    rates = RATES
    main_span = recovery.SPAN

    def interval(mixed):
        counts = Counter()
        correction = prices(stream.Interval(0,main_span,BLOCK,5),mixed,counts)
        seconds = sum(counts[key]*v for key,v in zip(("squares","products","widen","compare"),rates))
        return 10+seconds/1000, correction*rates[1]/1000

    mixed, increment = interval(True)
    plain, _ = interval(False)
    # Bound two arbitrary final plain intervals. The cap already includes the
    # spare product, zero check and 10 s per span. Add the seventh equation.
    n = (main_span-1)//BLOCK
    tail = recovery.cap(BLOCK,6,5,False,rates)
    coded_s = 10*(n-1)+8+BLOCK+4*n+2
    coded_p = 5*(n-1)+15
    tail += (coded_s*rates[0]+coded_p*rates[1]+rates[3])/1000
    assert 316*main_span+BLOCK < 332192805 <= TOTAL < 318*main_span
    assert 105*main_span < MIXED < 106*main_span and plain <= tail
    return mixed, plain, tail, increment


def check_bounds(fast):
    """Upper checking seconds per power of three, power of five and one retry."""
    with redirect_stdout(None):
        old_check = recovery.thresholds(3276,5,(fast-4625)/1.10,RATES)
    old_bits = recovery.span_cost(recovery.SPAN,True,3276,9,5)[2]
    extra = old_bits*RATES[1]/1000
    old_retry = recovery.cap(3276,9,5,True,RATES)+extra
    old_by_base = (old_check,old_check+106*extra)
    mixed, plain, tail, increment = single_prices()
    check = 106*mixed+210*plain+2*tail
    new_by_base = (check,check+106*increment)
    return (*old_by_base,old_retry), (*new_by_base,max(mixed+increment,tail))


def sensitivity():
    budget.verify_calibration()
    delta = budget.premium()
    fast = float(budget.OLD-delta)
    slow = float(budget.OLD)
    original_checks, joint_checks = check_bounds(fast)
    old_by_base,old_retry = original_checks[:2],original_checks[2]
    new_by_base,new_retry = joint_checks[:2],joint_checks[2]
    print("Old checks, joint checks, old and new worst retry check",
          old_by_base,new_by_base,old_retry,new_retry)
    assert new_retry <= old_retry
    for original,old,new in zip((fast,slow),old_by_base,new_by_base):
        old_slack = (original-4625)/11-old
        new_slack = old_slack+old-new-.019*original
        print("Job price, old and revised retry seconds, maximum haircut %",
              original,old_slack,new_slack,100*(old-new)/original)
        assert new_slack >= old_slack > 0
    archive = budget.mix.Archive()
    for law,plan,premium in PLANS:
        prior = budget.replay(archive,law,plan,premium,delta)
        variable = (plan.tests*fast+premium*float(delta))/budget.base.YEAR
        updated = prior-.019*variable
        print("Fixed retry sensitivity, years, saved %, speedup",
              updated,100*(1-updated/prior),prior/updated)


def run(step, odd):
    data = odd.to_bytes((MIXED+8)//8,"big")
    offset = 8*len(data)-MIXED
    state = (3,3)
    totals = Counter()
    for i,(start,end) in enumerate(pairwise(accumulate(lengths(TOTAL,BLOCK),initial=0)),1):
        span = stream.Interval(start,end-start,BLOCK,5)
        seed = state
        samples = stream.records(step,data,offset,seed,span)
        state,masks = checked(samples,seed,span,odd)
        assert masks == (0,0) and state == stream.independent(seed,odd,start,span.size)
        if i in stream.BOUNDARIES:
            assert (seed,state) == stream.BOUNDARIES[i]
            controls(step,data,offset,seed,span,odd,state)
        if start < MIXED < end:
            edge,remaining = divmod(MIXED-start-span.first,BLOCK)
            assert (i,edge+2,remaining,BLOCK-remaining) == (106,336,1846,526)
        prices(span,start < MIXED,totals)
    assert i == 318 and end == TOTAL and (span.first,span.interiors) == (1997,334)
    ns = totals["squares"]*6885231 + totals["products"]*11020750
    ns += totals["widen"]*917122+totals["compare"]*803926
    print("Terminals",state,"counts",dict(totals),"projected seconds",ns/1e9+10*i)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    small()
    with TemporaryDirectory() as folder:
        run(stream.build(Path(folder)),stream.verified_odd(stream.D,stream.L))
    with localcontext() as context:
        context.prec = 55
        sensitivity()
