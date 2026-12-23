"""Bound residual sieve gains and check changes of generator for dyadic fields."""

from fractions import Fraction as F
from math import ceil, isqrt

from flint import arb, ctx, fmpz_mat, fmpz_poly as Poly


B = 117_429_180_625 << 44
CONTROL = 1 << 21
HEIGHT = 340_000_000
X = Poly([0, 1])


def defect_bits(d, unramified):
    # Coefficient height after translation at most 2^HEIGHT (d+1)^3.
    width = d.bit_length()  # ceiling of log2(d+1)
    height = HEIGHT + 3*width
    determinant = (2*d-1)*(height+2*width)
    return height + F(determinant, 2 if unramified else 1)


def first_bit(d, unramified):
    two_defects = 2*defect_bits(d, unramified)
    for bit in range(d.bit_length(), 100):
        error = two_defects/(bit*((1 << bit)-d))
        if error < F(1,101):
            print("Same-field 1% sufficient cutoff, degree cap and bit", d, bit)
            return
    raise AssertionError("no threshold")


def bound(d, root_bits, unramified, *, native=False):
    """Rational upper bound, then a separate direct real-ball evaluation."""
    assert B > d >= CONTROL and (1 << 80) < B < (1 << 81)
    defect = F(0) if native else defect_bits(d, unramified)
    exception = defect / (80*(B-d))
    low, high = 80*F(693, 1000), 81*F(694, 1000)
    pi = F(314, 100)
    log_disc = F(694, 1000)*(d*root_bits+CONTROL*21)
    c = (1/(2*pi)+2/low)*log_disc+d
    e = (d+CONTROL)*(1/(8*pi)+2/low**2)
    ideal = (c+e*high+2*(1+1/low)*(c+e*(high+2)))/isqrt(B)
    logs = F(d*d, 2*(B-d))
    total = exception+ideal+logs
    assert 0 < total < F(1, 101)
    with ctx.workprec(160):
        ln2 = arb(2).log()
        log_b = arb(B).log()
        disc = (d*root_bits+CONTROL*21)*ln2
        first = (1/(2*arb.pi())+2/log_b)*disc+d
        slope = (d+CONTROL)*(1/(8*arb.pi())+2/log_b**2)
        edge = first+slope*log_b
        full = (edge+2*(1+1/log_b)*(edge+2*slope))/arb(B).sqrt()
        full += arb(d)**2/(2*(B-d))
        full += arb(defect.numerator)*ln2/(defect.denominator*(B-d)*log_b)
        upper = 1/(1-total)
        assert full.exp() < arb(upper.numerator)/upper.denominator
        print("Degree, root bits, Arb ratio bound", d, root_bits, full.exp().str(15))
    print("Rational upper parts (trillionths) exception, ideals, nonlinear, ratio-1",
          *(ceil(v*10**12) for v in (exception, ideal, logs, upper-1)))
    if not native:
        print("One or two exception charges, ratio-1 trillionths",
              *(ceil(10**12*j*exception/(1-j*exception)) for j in (1,2)))
    return upper


def polynomials(d):
    """Standard generator, the two traces, then a ramified control."""
    positive, negative = X**2-2, X**2+2
    for _ in range(d.bit_length()-2):
        positive, negative = positive**2-2, negative**2-2
    return X**d+1, positive, negative, X**d-3


def images(f):
    """Take a second primitive generator by exact multiplication in the power basis."""
    d = f.degree()
    generator = X**2+3*X+1
    columns = [(generator*X**j)%f for j in range(d)]
    matrix = fmpz_mat([[col[i] for col in columns] for i in range(d)])
    other = matrix.charpoly()
    assert other.discriminant() and not other(generator)%f
    for g in (f,other):
        yield g
        yield g(15*X+1)
        for k in (0,1,2,3,4,5):
            # Invert around k, moving that residue to infinity.
            h = Poly(list(reversed(g(X+k).coeffs())))
            assert h.degree()==d
            yield h
            yield Poly([h[j]*7**(d-j) for j in range(d+1)])


def valuation(value, p):
    assert value
    count = 0
    while value%p==0:
        count += 1
        value //= p
    return count


def local_checks():
    primes = [p for p in range(2,258) if all(p%i for i in range(2,isqrt(p)+1))]
    cases = modified = lost = gained = infinity = collisions = ramified = 0
    for d in (2,4,8,16):
        for kind, f in enumerate(polynomials(d)):
            reference = {}
            for p in primes:
                raw = sum(f(x)%p==0 for x in range(p))
                if kind<3:
                    residue = (2*d+1,4*d-1,2*d-1)[kind]
                    predicted = 1 if p==2 else d*int(p%(4*d) in (1,residue))
                    assert raw==predicted
                else:
                    # Eisenstein at 3. At 2 use the shift taking x to x+1.
                    assert p not in (2,3) or raw==1
                reference[p] = raw
            for g in images(f):
                g = g//g.content()
                a = int(g[d])
                disc = abs(int(g.discriminant()))
                assert disc and disc*abs(a)==abs(int(g.resultant(g.derivative())))
                for p in primes:
                    count = sum(g(x)%p==0 for x in range(p))
                    bad = int(a%p==0)
                    v = valuation(disc,p)
                    change = reference[p]-count
                    wild = p==2 or (kind==3 and p==3)
                    cases += 1
                    ramified += wild
                    assert abs(change)<=v+bad
                    if not wild:
                        assert 2*abs(change)<=v+2*bad
                        infinity += 2*abs(change)>v
                        collisions += abs(change)>bad
                    modified += change!=0
                    lost += change>0
                    gained += change<0
    assert min(lost,gained,infinity,collisions,ramified)>0
    print("Local checks, changed, lost, gained, ramified", cases, modified, lost, gained, ramified)
    print("Failures without infinity charge, without collision charge", infinity, collisions)


def supply():
    """Solve each monotone log inequality directly at the two endpoints."""
    degree = 1 << 24
    with ctx.workprec(160):
        lower = arb(99_999_999)*arb(10).log()
        upper = arb(HEIGHT)*arb(2).log()
        assert (1 << 29)*((1+arb(5).sqrt())/2).log() > upper
        def log_value(kind,x):
            if kind==0:
                z = degree*arb(x).log()
                return z+(1+(-z).exp()).log()
            y = (x+arb(x*x+(-4 if kind==1 else 4)).sqrt())/2
            t = degree*y.log()
            return t+(1+(-2*t).exp()).log()
        for kind in range(3):
            left = 912_988-int(kind!=0)
            right = 1_260_512-int(kind!=0)
            assert log_value(kind,left-2)<lower<log_value(kind,left)
            assert log_value(kind,right)<upper<log_value(kind,right+2)
            assert (right-left)//2+1==173_763
        jobs = 3*173_763
        threshold = 1-(-arb(2).log()/jobs).exp()
        p = arb("1.781072417990198")*arb(B).log()/arb(2).log()/333_192_839
        print("Distinct inputs, p for 50%, multiple of nominal p",
              jobs, threshold.str(13), (threshold/p).str(13))
        print("Gross at nominal p and at 1.01 p",
              (1-(1-p)**jobs).str(12), (1-(1-p*101/100)**jobs).str(12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the numerical controls")
    local_checks()
    supply()
    bound((1 << 24)-1, 1536, False)
    bound(1 << 23, 24, True)
    bound(1 << 21, 22, True)
    bound(1 << 28, 29, True, native=True)
    first_bit((1 << 24)-1, False)
    first_bit(1 << 23, True)
