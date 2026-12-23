"""Count and locate primes using only two short outputs of the joint gcds."""
from collections import Counter
from math import gcd
from random import Random
from time import process_time

from flint import arb, ctx

from grid_parallel_sqcross import combined, thresholds
from grid_parallel_sqholdout import survivor_flags
from grid_parallel_sqjoint import halves
from grid_parallel_sqlow import SLOPE, decode_pair
from grid_parallel_sqprimitive import HEIGHT, LAST, LOWER, exponents
from proth_diffusion_auxtrace import floor_sum


BLOCK = 50_000_000
PHASE = 5**14
LOW = 5**24
A, Q = 116_282_759, 397_573_379
GAP = 12_736_015


def nearest(value):
    return int((value+arb(1)/2).floor().unique_fmpz())


def log2(n):
    return arb(n).log()/arb(2).log()


def certify():
    beta = (log2(3)-1)/2
    assert LOWER < beta*2**64 < LOWER+1
    f = floor_sum(LAST,1 << 64,LOWER,LOWER)
    assert f == floor_sum(LAST,1 << 64,LOWER+1,LOWER+1)
    s = LAST*(LAST+1)//2
    excess = LAST*(log2(36)-5)+8*(beta*s-f)
    assert excess+1 < 218_494_001
    assert 218_494_001+2*BLOCK < 4*HEIGHT+5
    limit = LAST*(4*HEIGHT+14)//BLOCK
    assert (limit+1)*PHASE < 2**61 and LOW < 2**56
    print("Total floor sum, drift, largest coarse word bound",f,excess,limit)
    assert gcd(A,Q) == 1 and 2*LAST < Q
    truncation = PHASE/(arb(16)*2**31*arb(2).log())
    assert truncation < 0.27
    correction = 2/(36*arb(2)**28*arb(2).log())
    error = 2*LAST*abs(beta*Q-A)+4*arb(Q)/PHASE+Q*correction/8
    assert error < 0.285
    print("Integer phase rounding error bound",error)
    d1,k1,d2,k2 = GAP,37_439_643,78_932_242,232_034_507
    modulus = 5**11
    e1 = (SLOPE-beta)*d1-k1*modulus
    assert d1*k2-k1*d2 == -1
    assert -0.60 < e1 < -0.59 and 5*d1+3*LAST < 5*modulus
    print("Only gap at precision 5^12, displacement",d1,e1)


def upper_word(exponent, top, block):
    """Input is the binary exponent and up to 32 leading significant bits."""
    approx = exponent-(top.bit_length()-1)+log2(top)
    scaled = PHASE*approx/16
    # At a half-integer either choice has adequate precision.
    rounded = int((scaled+arb(1)/2).mid().floor().unique_fmpz())
    assert abs(scaled-rounded) < 0.51
    return (exponent//block)*PHASE+rounded % PHASE


def words(g, block):
    exponent = g.bit_length()-1
    top = int(g >> max(0,exponent-31))
    return upper_word(exponent,top,block), int(g % LOW)


def read(height, block, first, last):
    h0,p0 = divmod(first[0],PHASE)
    h1,p1 = divmod(last[0],PHASE)
    count = (h1-h0+1)*block//(4*height+5)
    if count == 0:
        return 0,[]
    if count > 2:
        return count,None
    # This integer is A*sum(r)-Q*sum(floor(beta*r)) modulo 2Q.
    c = 4*height+log2(36)
    t = nearest(2*arb(Q)*(p1-p0)/PHASE-Q*count*c/8)
    s = t*pow(A,-1,Q) % Q
    if count == 1:
        return 1,[s]
    parity = ((A*s-t)//Q) % 2
    upper = int((((log2(3)-1)/2)*s).floor().unique_fmpz())
    f = upper-(upper-parity) % 2
    v = 2*height-s-2*f
    shifted_product = 36**2*pow(16,v,LOW)*pow(81,s,LOW) % LOW
    product = last[1]*pow(first[1],-1,LOW) % LOW
    total = (product-shifted_product+1) % LOW
    if (total*total-4*product) % LOW == 0:
        assert s % 2 == GAP % 2
        return 2,[(s-GAP)//2,(s+GAP)//2]
    # Outside the unique gap, the earlier 25-digit solver accepts any lift
    # of the two 24-digit residues, since the root difference loses <= 11 digits.
    return 2,decode_pair(height,product,total)


def reduced():
    counts = Counter()
    labels = 0
    primes = 0
    beta = (log2(3)-1)/2
    for height in range(7,84,2):
        parts = halves(height)
        row = parts[2]+parts[3]
        excess = len(row)*(log2(36)-5)+8*sum(beta*i.r-(beta*i.r).floor() for i in row)
        assert excess+3 < 4*height+5
        a,b = thresholds(row)
        selection = [i for i in row if i.a >= a or i.b >= b]
        expected = [i.r for i in selection if i.n.is_prime()]
        for use_lcm in (False,True):
            first,last = combined(selection,a,b,use_lcm)
            count,positions = read(height,1,words(first,1),words(last,1))
            assert count == len(expected)
            assert positions == (expected if count <= 2 else None)
        counts[len(expected)] += 1
        labels += len(selection)
        primes += len(expected)
    print("Reduced labels, primes, count histogram",labels,primes,sorted(counts.items()))


def supplied(positions, common):
    """Construct words from supplied indices, without large input arithmetic."""
    alpha = log2(3)
    leading = log2(common)
    low = common % LOW
    for r in positions:
        v,_ = exponents(r)
        leading += 4*v+2+(4*r+2)*alpha
        low = low*(1+pow(2,4*v+2,LOW)*pow(3,4*r+2,LOW)) % LOW
    # Sum of the omitted log2(1+1/(N-1)) terms is below 2^-300.
    leading += arb(0,arb(2)**-300)
    exponent = int(leading.floor().unique_fmpz())
    top = int((arb(2)**(leading-exponent+31)).floor().unique_fmpz())
    first = words(common,BLOCK)
    last = upper_word(exponent,top,BLOCK),low
    return first,last


def controls():
    for g in (1,257,(1 << 40)+1,(1 << 72)-1):
        both = words(g,BLOCK)
        assert read(HEIGHT,BLOCK,both,both) == (0,[])
    flags = survivor_flags()
    pairs = [(32_033,20_409_657),(7_673_642,12_768_048)]
    quartet = (9,10,214,38_459_941)
    assert all(flags[r-1] for group in [*pairs,quartet] for r in group)
    assert sum(pairs[0]) == sum(pairs[1])
    assert sum(exponents(r)[0] for r in pairs[0]) == sum(exponents(r)[0] for r in pairs[1])
    samples = [supplied(group,1)[1] for group in pairs]
    (u,p),(v,q) = samples
    assert u == v and p != q and (p-q) % (LOW//5) == 0
    assert supplied(quartet,1)[1][1] % 5**13 == 1
    print("Same coordinate sums and 23 digits, products at 24 digits",p,q)
    special = [(1,), (LAST,), (1,LAST), (LAST//2,LAST//2+1),
               (32_033,12_768_048), *pairs, quartet]
    rng = Random(397573379)
    groups = special+[tuple(sorted(rng.sample(range(1,LAST+1),k)))
                      for k in (1,2,3) for _ in range(500)]
    for group in groups:
        common = 5*rng.randrange(1,2**192)+1
        first,last = supplied(group,common)
        count,positions = read(HEIGHT,BLOCK,first,last)
        assert count == len(group)
        assert positions == (list(group) if count <= 2 else None)
    print("Supplied groups by size",sorted(Counter(map(len,groups)).items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    ctx.threads = 1
    ctx.prec = 192
    start = process_time()
    certify()
    reduced()
    controls()
    print("CPU seconds",round(process_time()-start,4))
