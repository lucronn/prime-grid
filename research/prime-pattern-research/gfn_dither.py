"""Check randomized eleven-field squaring for the packed generalized Fermat grid."""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from math import exp, factorial, log, prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_doubled_order import LOW, HIGH
from gfn_packed_schedule import AXES


N = 1 << 21
FIELDS = (2130706433, 2113929217, 1012924417, 1004535809, 998244353,
          985661441, 975175681, 962592769, 950009857, 943718401, 935329793)
Q = prod(FIELDS)
COFACTORS = tuple(Q//q for q in FIELDS)
TABLE = 1 << 16
SCALE = 1 << 54
UNIT = 1 << 30
SPLIT = SCALE//UNIT
GUARD = F(19, 20)
DELTA = F(1, 1 << 19)


def nearest(value, modulus):
    return (value+modulus//2)//modulus


def center(x, q):
    return x-nearest(x, q)*q


def projection(value, modulus):
    fixed = nearest(value*SCALE, modulus)
    hi = nearest(fixed, SPLIT)
    return hi, fixed-hi*SPLIT


def proof():
    assert all(fmpz(q).is_prime() and (q-1) % N == 0 for q in FIELDS)
    assert len(set(FIELDS)) == 11 and max(FIELDS) < 1 << 31
    small, large = (LOW << 8)**4, (HIGH << 8)**4
    assert 2**157 < small < large < 2**159
    assert 7864*large**2 < Q < 15232*small**2
    # Sum of the absolute centered weights and the lift magnitude.
    mass = sum(q//2 for q in FIELDS)+6
    assert mass < 6_507_000_000
    assert F(mass, SCALE) < DELTA
    assert DELTA+F(46_001, small) < F(1, 2*TABLE)
    assert F(3*Q+large, small-1) < 45_999*small
    # Upper part of each projection includes at most half a unit of splitting error.
    slope = F(3*15232, min(FIELDS))
    assert slope < F(1, 2048)
    projection_error = F(mass, 7864*UNIT)
    h_error = projection_error+F(1 << 24, 7864*UNIT)+F(6*45700*UNIT, 1 << 57)
    assert h_error < F(3,1000) and 6*45700*UNIT < 1 << 55
    assert (mass*(UNIT//2+1)+mass*(UNIT//2048+1)+6*45700*UNIT
            + mass+UNIT) < 1 << 63
    assert 2*mass*(SPLIT//2) < 1 << 63
    for q in FIELDS:
        column = mass*(q//2)+mass
        assert column < min(1 << 63, F(4, 5)*(1 << 32)*q)
        assert q*q < 1 << 63
    # Conditional union over true powers after each protected transition input.
    steps = 2_000_000*333_192_838+4_000_000*(1 << 20)
    starts = (318*2_000_000+4_000_000)*683
    states = steps+starts
    assert states*N < 2*10**21
    mu = F(N, TABLE)
    bad = 144
    deviation = DELTA+F(46_001, small)
    variance = 2*N*(F(1, 4)+F(1, TABLE**2))**2
    bound = 2*(1+F(1, TABLE**2))
    threshold = GUARD*F(Q,large**2)-2-F(N,TABLE**2)-(2+deviation)*(bad+F(N,small))
    exponent = threshold**2/(2*variance+2*bound*threshold/3)
    assert threshold > 7181 and exponent > 96
    # log(144/32) > 1.5, and exp(1) > 2.7 suffice for the rational bound.
    series = sum(F(1, factorial(k)) for k in range(6))
    assert F(27, 10) < series and series+F(7, 6*720) < F(68, 25)
    assert F(68, 25)**3 < F(144, 32)**2
    assert 144*F(3, 2)-144+mu == 104
    risk = states*F(10,27)**104+2*states*N*F(10,27)**96
    assert risk < F(1,10**19)
    numeric = states*exp(-bad*log(bad/mu)+bad-mu)+2*states*N*exp(-exponent)
    print("Field bits, Q/B² from/to", log(Q, 2), Q/large**2, Q/small**2)
    print("Coefficient slots, threshold, exponent, numerical and rational union",
          states*N, float(threshold), float(exponent), numeric, float(risk))


@dataclass
class Plan:
    base: int
    scale: int

    def __post_init__(self):
        b, a = self.base, self.scale
        constants = (*COFACTORS, Q)
        self.whole = [nearest(a*m,b) for m in constants]
        self.frac = [projection(center(a*m,b), b) for m in constants]
        self.slope = [projection(a*m,b*b) for m in constants]
        self.inverse = [pow(m,-1,q) for m,q in zip(COFACTORS,FIELDS,strict=True)]
        self.matrix = [[center(x,q) for x in self.whole] for q in FIELDS]
        self.parity = [x & 1 for x in self.whole]
        assert all(abs(h) <= UNIT//2+1 and abs(l) <= SPLIT//2 for h,l in self.frac)
        assert all(0 <= h < UNIT//2048 and abs(l) <= SPLIT//2 for h,l in self.slope[:-1])
        assert 7864*UNIT <= self.slope[-1][0] < 45700*UNIT

    def weights(self, c, parity):
        t = [center(c*v,q) for v,q in zip(self.inverse,FIELDS,strict=True)]
        odd = (parity-sum(t)) & 1
        top = sum(x*pair[0] for x,pair in zip(t,self.slope[:-1],strict=True))
        denominator = self.slope[-1][0]
        h = 2*((top+(1-odd)*denominator)//(2*denominator))+odd
        adjusted = ((top >> 24)*nearest(1<<56,denominator)) >> 32
        if abs(c) <= GUARD*Q and parity == (c & 1):
            assert h == 2*((adjusted+1-odd)//2)+odd
        assert abs(h) <= 6
        return t+[-h]

    def encode(self):
        def line(values):
            return " ".join(map(str,values))
        constants = [self.inverse, self.parity, *self.frac, *self.slope, *self.matrix]
        return "\n".join(map(line,constants))+"\n"


def shift(x):
    return [-x[-1], *x[:-1]]


def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def square(digits):
    out = [0]*len(digits)
    for i,x in enumerate(digits):
        for j,y in enumerate(digits):
            wrap, k = divmod(i+j,len(out))
            out[k] += (-1 if wrap else 1)*x*y
    return out


def value(digits, base):
    y = 0
    for x in reversed(digits):
        y = y*base+x
    return y % (base**len(digits)+1)


def carry(plan, digits, draws):
    n, b, a = len(digits), plan.base, plan.scale
    c = square(digits)
    normalized = [a*x for x in c]
    slope, residual, weights = [], [], []
    for i, x in enumerate(c):
        assert abs(x) < GUARD*Q
        parity = 0 if i&1 else (digits[i//2]^digits[i//2+n//2])&1
        w = plan.weights(x,parity)
        assert dot(w,(*COFACTORS,Q)) == x
        weights.append(w)
        slope.append(dot(w,[h*SPLIT+l for h,l in plan.slope]))
        residual.append(dot(w,[h*SPLIT+l for h,l in plan.frac]))
    outgoing = []
    for i,(w,prev) in enumerate(zip(weights,shift(slope),strict=True)):
        correction = (residual[i]+prev+draws[i]*(SCALE//TABLE))//SCALE
        z = dot(w,plan.whole)+correction
        assert (dot(w,plan.parity)+correction-z)%2 == 0
        for q,row in zip(FIELDS,plan.matrix,strict=True):
            assert (dot(w,row)+correction-z)%q == 0
        outgoing.append(z)
    result = [x+prev-b*z for x,prev,z in zip(normalized,shift(outgoing),outgoing,strict=True)]
    for i,(x,prev,z) in enumerate(zip(normalized,shift(normalized),outgoing,strict=True)):
        fraction = F(x*b+prev,b*b)+F(draws[i],TABLE)-z
        assert -DELTA < fraction < 1+DELTA
    assert max(map(abs,result)) < b*(1+DELTA)+46_001
    return result


def rounding_controls(plan, d):
    # At coordinate zero the shifted predecessor is zero for a lone constant.
    for root,draw in ((1,TABLE//2), ((256*d)**2//2,TABLE-plan.scale*TABLE//4)):
        c = root**2
        weights = plan.weights(c,c&1)
        residual = dot(weights,[h*SPLIT+l for h,l in plan.frac])+draw*(SCALE//TABLE)
        whole = dot(weights,plan.whole)
        rounded = whole+residual//SCALE
        exact = F(plan.scale*c,plan.base)+F(draw,TABLE)
        assert rounded == 0
        if root == 1:
            truncated = whole+int(F(residual,SCALE))
            assert truncated == 1 and exact-truncated < -DELTA
        else:
            assert exact == 1 and exact-rounded < 1+DELTA


def controls():
    rng = Random(20261221183)
    steps = 0
    for d in (LOW,*AXES,HIGH):
        b = (256*d)**4
        plans = {a:Plan(b,a) for a in (1,3)}
        for n in (2,4,8,16,32):
            modulus = b**n+1
            draws = [rng.randrange(TABLE) for _ in range(n)]
            for initial in ([-1]+[0]*(n-1), [b//2]*n, [rng.randrange(b) for _ in range(n)]):
                g = [(x*TABLE+r*b)//(b*TABLE) for x,r in zip(initial,draws,strict=True)]
                digits = [x-b*z+prev for x,z,prev in zip(initial,g,shift(g),strict=True)]
                target = value(initial,b)
                assert value(digits,b) == target
                for j in range(12):
                    a = (1,3,3,1)[j%4]
                    digits = carry(plans[a],digits,draws)
                    target = target*target*a % modulus
                    assert value(digits,b) == target
                    steps += 1
        for a,plan in plans.items():
            if d == max(AXES):
                rounding_controls(plan,d)
            for x in (0,1,-1,Q//2,-Q//2,19*Q//20,-(19*Q//20)):
                assert dot(plan.weights(x,x&1),(*COFACTORS,Q)) == x
                assert dot(plan.weights(x,1-(x&1)),(*COFACTORS,Q)) != x
            for _ in range(1024):
                x = rng.randrange(-(19*Q//20), 19*Q//20+1)
                assert dot(plan.weights(x,x&1),(*COFACTORS,Q)) == x
    print("Small-ring steps, random lifts, wrong parity rejections",steps,4*2*1024,4*2*7)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--audit", action="store_true",
                        help="test both packed inputs with undefined-behavior checks")
    args = parser.parse_args()
    proof()
    controls()
    flags = ["-fsanitize=undefined","-fno-sanitize-recover=all"] if args.audit else []
    with TemporaryDirectory() as name:
        program = Path(name)/"dither"
        run(["clang++","-std=c++17","-Wall","-Wextra","-Werror","-O3",*flags,
             "-isystem","/opt/homebrew/include","-L/opt/homebrew/lib",
             Path(__file__).with_suffix(".cpp"),"-lgmpxx","-lgmp","-o",program],
            check=True,timeout=25)
        for d in sorted(AXES) if args.audit else [max(AXES)]:
            print("Packed D",d)
            data = " ".join(map(str,(d,*FIELDS)))+"\n"+Plan((256*d)**4,3).encode()
            run([program],input=data,text=True,check=True,timeout=75)
