"""Independent four-span calculation from direct mask lengths and decimal fees."""

from decimal import Decimal as D
from functools import cache
from math import ceil

from gfn_discovery_group_audit import exponent, laws


SQUARE = 6_885_231
PRODUCT = 11_020_750
YEAR = 31_557_600
WINDOWS = 442_688_211_600
INITIAL = D("51860.75775871159813891905")
RETRY = D("4708.2392289995")
SETUP = D("1.204122262")
EXTRA = D(".1602131")+684*D(".005")+683*(D(".034324597")-D(".023203218"))
BASE = D(".005451383687508")
SPAN = 1 << 20
SLOW = D("1.05")


def repeat_seconds():
    retries = 20*SLOW
    arithmetic = SLOW*(318+retries)*SPAN*BASE
    fees = INITIAL+20*RETRY+(1+retries)*SETUP+(318+retries)*EXTRA
    fees += (13959+683*retries)*D(".002")+retries*3*D("23.362664")
    assert arithmetic+fees < 2_400_000
    return arithmetic+fees


def score(density, inflation, n):
    """Evaluate a fixed number of jobs without using the bisection's inputs."""
    moment = D(3*26_824_607**2+3_630_021_647)/16
    moment += D(4652*26_824_607**2)/(2*(2**19-1)**2)
    fill = 1-ceil(n/100000)*27*moment/(256*n*50000**3)
    bits = 44+D(WINDOWS).ln()/D(2).ln()
    p = density*bits*D("5.345470278820121941456250804958026123724705861e-9")
    repeated = max(338*x.single + 318*x.incident**8 + (-exponent(338*x.incident, 21)).exp()
                   for x in laws(4, SLOW))
    loss = []
    for law in laws(4, inflation):
        paid = (74*16+22)*law.single*law.incident/(1-law.incident)
        loss.append(74*law.grouped+22*law.single+318*n*law.incident**8+paid)
    gross = fill*(1-(n*(1-p).ln()).exp())
    result = gross*(1-max(loss)-repeated-7*D(-22).exp())
    return result-D(".0030142203")-D(3)/(WINDOWS*4194304-1)


def cached_run(length):
    """Try every cache via its explicit sequence of doublings and extensions."""
    best = None
    for run in range(1, length+1):
        built = 1
        products = 0
        for bit in bin(run)[3:]:
            built += built
            products += 1
            if bit == "1":
                built += 1
                products += 1
        assert built == run
        copies, tail = divmod(length, built)
        products += copies+tail
        price = (built-1)*SQUARE+products*PRODUCT
        candidate = price, built, products
        if best is None or candidate < best:
            best = candidate
    return best


@cache
def group_ns():
    """Build four complete new checks, with no subtraction of a weighted check."""
    local = cached_run(3102)
    low, high = cached_run(437), cached_run(2664)
    assert (local[1:], low[1:], high[1:]) == ((66, 54), (23, 26), (72, 44))
    word = 2**3102-1
    plain = tilted = 2**100-1
    for _ in range(338):
        plain += word
        tilted = 2*tilted+word
    local_cost = (plain.bit_length()-1)*SQUARE + local[0] + PRODUCT
    shared = ((4*tilted).bit_length()-1)*SQUARE + low[0]+high[0]+8*PRODUCT
    stage = 3*(10**9+16*PRODUCT)
    prefix = 337*SQUARE+675*PRODUCT+340*917122+3*803926+10**10
    switches = 339*34_324_597+340*12_853_344
    new = 4*(prefix+switches+local_cost)+shared+stage
    old = 10**10+4595*SQUARE+1403*PRODUCT+663*917122+3*803926
    old += 662*34_324_597+663*12_853_344
    assert old == 88_954_862_645
    return 4*old-new


def cost(policy, work, slowdown):
    """Expand every charge from the independent reverse sum in milliseconds."""
    n, tickets = policy.jobs, policy.grants
    paid = SLOW*tickets
    timed = D(work.numerator)/(1000*work.denominator) + paid*SPAN*BASE
    slow = D(slowdown.numerator)/slowdown.denominator
    total = timed*slow + n*INITIAL + tickets*RETRY
    total += (n+paid)*SETUP + (318*n+paid)*EXTRA + (13959*n+683*paid)*D(".002")
    total += D("3759658051.256559642")+7*86400+YEAR*D("58.675")*5350/5300*D("1.25")
    windows = WINDOWS-2**26
    total += windows*D(".070374079")*D("1.25")**2+((windows+63)//64)*D(".353919623")
    total -= n*74*D(group_ns())/10**9
    total += tickets*121+3*86400+(policy.slots+1)*2_400_000
    ordinary = 8225+D("1.10")*(332_824_911*D(".006885231")
                                 +27_564_743*D(".012741798")+3*D("23.362664"))
    total -= (82-2*policy.earlier)*ordinary
    return total/YEAR
