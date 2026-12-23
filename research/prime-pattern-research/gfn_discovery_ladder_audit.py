"""Independent rank-by-rank inversion of the ordered ladder price bound."""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import ceil, comb
from pathlib import Path

BUDGET = 31557600*10**20//648008869930816857


def rate(marks, b, k):
    # For fixed r the t slope is constant before clipping. Its intercept
    # lies below b. The largest secant is at the clipped crossing or a neighbor.
    cap = marks*1855
    num, den = 0, 1
    for r in range(65537):
        if r*num >= (cap-b)*den:
            break
        a = (k+1)*(b+r)
        debt = r*b+r*(r-1)+k*r*(r+1)//2
        crossing = max(1, r, (cap-b+debt)//a)
        for t in (crossing, crossing+1):
            x = min(cap-b, a*t-debt)
            if x*den > num*t:
                num, den = x, t
    assert num*65536 > (cap-b)*den
    return Fraction(num, den)


def bound(n, density):
    cutoff = 13*2**56
    u = D("1.781072417990198")*79*density/332192807
    u *= (D(".11846039550956")+1/D(2**56-2)).exp()
    independent = 1-sum(comb(n, j)*(-u)**j for j in range(14))
    total = independent+D(256)/(cutoff-1)
    for r in range(1, 14):
        w = 13*r
        div = w*2**33*D(2).ln()/(cutoff-w)+D(w)**2/(4*(cutoff-w-1))
        weight = comb(3129803,r)
        fraction = D(comb(n,r))/weight
        drift = min((div/2).sqrt(), (2*div*fraction).sqrt()+2*div)
        if r==13:
            drift += fraction
        total += u**r*weight*drift*(D(128)*r*(r-1)/(cutoff-1-r)).exp()
    return total


def check():
    assert BUDGET == 4869933339
    report = Path(__file__).with_name("gfn_discovery_ladder_envelope.md")
    rows = [line.split("|")[1:-1] for line in report.read_text().splitlines()
            if line.startswith(("| E |", "| cE/d |"))]
    assert len(rows) == 6
    # An independent inverse-residue count at a selection of odd multipliers.
    for c in (1,3,5,7,9,501,8191):
        lost = {(-d*pow(c,-1,2**25)) % 2**25 for d in range(c+1)}
        assert len(lost)==c+1
        assert sum(x%8 in (0,7) for x in lost)==2*(1+c//8)
    odds = (D(1),D(".99"))
    for factor, half in zip(odds, (1450424,1465113), strict=True):
        assert bound(half-1,factor) < D(".5") < bound(half,factor)
    for target, width, threshold, limit, following, prob, years in rows:
        exact = target.strip() == "E"
        marks = 126861 if exact else 118400
        b = int(width.replace(",",""))+26+(0 if exact else 369)
        for step, printed in enumerate((limit,following)):
            rho = rate(marks,b,int(threshold)+step)

            def required(n):
                return ceil((marks*(5391575620-(3600000-n)*1855)-n*b)/rho)

            n = int(printed.replace(",",""))
            assert required(n)<=BUDGET<required(n+1)
            if step:
                continue
            upper = [ceil(bound(n,d)*10**6) for d in odds]
            assert upper == [int(D(x)*10000) for x in prob.split("/")]
            costs = [D(required(h))*D(".00648008869930816857")/31557600
                     for h in (1450424,1465113)]
            assert [round(x,6) for x in costs] == [D(x) for x in years.split("/")]
            print("marks, width incl context, k, rate, paths, gross upper in ppm",
                  marks, b, int(threshold), rho, n, upper)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with localcontext() as ctx:
        ctx.prec = 60
        check()
