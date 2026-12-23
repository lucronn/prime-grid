"""Certify four rounding draws per independent word on the original dither grid."""

from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random

from gfn_dither import AXES, DELTA, GUARD, HIGH, LOW, N, Q, TABLE, Plan, carry, square, value
from gfn_dither_results import PLANS, YEAR


GROUP = 4
COARSE = 64
OFFSETS = 256
GRID = COARSE*OFFSETS


def unpack(word):
    """One shared low byte and four independent high six-bit draws."""
    low = word & 255
    return [(((word >> (8+6*i)) & 63)*OFFSETS+low)*(TABLE//GRID) for i in range(GROUP)]


def marginals():
    assert N % GROUP == TABLE % GRID == 0
    assert OFFSETS*COARSE**GROUP == 1 << 32
    seen = [bytearray(GRID) for _ in range(GROUP)]
    for low in range(OFFSETS):
        for high in range(COARSE):
            a = [(high+17*i) % COARSE for i in range(GROUP)]
            word = low+sum(x << (8+6*i) for i,x in enumerate(a))
            for i, draw in enumerate(unpack(word)):
                assert draw == (a[i]*OFFSETS+low)*(TABLE//GRID)
                seen[i][draw//(TABLE//GRID)] += 1
    assert all(min(count) == max(count) == 1 for count in seen)

    # For fractional part r in [j/GRID,(j+1)/GRID), condition on low byte b.
    # The Bernoulli mean is p_b = floor((j+b)/OFFSETS)/COARSE.
    # Remove j//OFFSETS from the count. Check both endpoints of the cell,
    # including the limiting value approached from below at its right edge.
    for u in range(OFFSETS):
        increments = [(u+b)//OFFSETS for b in range(OFFSETS)]
        assert sum(increments) == u
        for endpoint in (u, u+1):
            scaled = [endpoint-OFFSETS*bit for bit in increments]
            assert max(map(abs, scaled)) <= OFFSETS
            assert sum(x*x for x in scaled) <= OFFSETS*(OFFSETS**2//4+1)


def ambiguity_exponent():
    # At most one full draw per digit can be ambiguous. For c_b such
    # candidates sharing b, the conditional mgf is z^c_b, z=1+(exp(t)-1)/64.
    # Concentrating the <=4 candidate bytes in one bin maximizes the sum.
    t = F(4,5)
    upper = F(2226,1000)
    first = sum(t**j/factorial(j) for j in range(8))
    assert first+t**8/factorial(8)/(1-t/9) < upper
    z = 1+(upper-1)/COARSE
    for counts in product(range(GROUP+1), repeat=GROUP):
        if sum(counts) <= GROUP:
            assert sum(z**c-1 for c in counts) <= z**GROUP-1
    # Four simultaneous ambiguities at the same word have probability 2^-32,
    # larger than the product of their marginal probabilities.
    assert F(1, 1 << 32) == OFFSETS**3*F(1, GRID)**GROUP
    log_mgf = F(N, GROUP*OFFSETS)*(z**GROUP-1)
    return 300*t-log_mgf


def proof():
    small, large = (LOW<<8)**4, (HIGH<<8)**4
    deviation = DELTA+F(46_001, small)
    assert F(3*Q+large, small-1) < 45_999*small
    assert 2*deviation < F(1, GRID)
    ambiguous = ambiguity_exponent()
    assert ambiguous > F(785,10)

    # Fix the true trajectory before drawing the table. Given the low bytes,
    # the ideal errors Y_i have independent high draws and means mu_i=r-p_b.
    # The sum of mu_i² is a sum of independent GROUP-digit functions.
    # By 2|mu_i mu_j| <= mu_i²+mu_j² it controls all coefficient biases.
    mean = N*(F(1,4*COARSE**2)+F(1,GRID**2))
    range_squared = F(N,GROUP)*F(GROUP,COARSE**2)**2
    hoeffding = 2*5**2/range_squared
    bias = mean+5
    assert bias < F(133008,1000) and hoeffding == 100

    # E[Y_i²|b] = p_b(1-p_b)+mu_i². Off-diagonal pairs are disjoint.
    # Reserve two diagonals plus all possible perturbations before Bernstein.
    variance = 2*N*(F(1,4)+F(1,COARSE**2))**2
    bound = 2*(1+F(1,COARSE**2))
    threshold = GUARD*F(Q,large**2)-2-bias-(2+deviation)*(300+F(N,small))
    exponent = threshold**2/(2*variance+2*bound*threshold/3)
    assert threshold > 6735 and exponent > F(849,10)

    # Union over every input and every planned square, even when a whole
    # transition shares one table. Redraw after each protected input or retry.
    states = 2_000_000*333_192_838+4_000_000*(1<<20)+(318*2_000_000+4_000_000)*683
    assert sum(F(1,factorial(j)) for j in range(6)) > F(27,10)
    decay = F(10,27)
    risk = states*(decay**78+decay**100+2*N*decay**84)
    assert risk < F(165,10**17) < F(1,10**12)
    print("States, ambiguity and bias exponents", states, float(ambiguous), float(hoeffding))
    print("Bernstein threshold, exponent, campaign upper bound",
          float(threshold), float(exponent), float(risk))


def perturbations(base, digits, draws):
    # Permit both signs of the full error allowance independently, even
    # when every possible rounding change acts against the same coefficient.
    n = len(digits)
    radius = DELTA*base+46_000
    nominal = [x+d*(base//TABLE) for x,d in zip(digits,draws,strict=True)]
    choices = [range((x-radius)//base, (x+radius)//base+1) for x in nominal]
    count = sum(len(options) == 2 for options in choices)
    assert all(len(options) in (1,2) for options in choices)
    ideal = [x-base*(y//base) for x,y in zip(digits,nominal,strict=True)]
    reference = square(ideal)
    target = value(digits, base)
    cases = wraps = 0
    for g in product(*choices):
        assert max(map(abs,g)) <= 1
        prev = (-g[-1], *g[:-1])
        actual = [x-base*z+p for x,z,p in zip(digits,g,prev,strict=True)]
        assert max(map(abs,actual)) <= base+radius+1
        assert sum(abs(x-y) for x,y in zip(actual,ideal,strict=True)) <= count*base+n
        diff = max(abs(x-y) for x,y in zip(square(actual),reference,strict=True))
        assert diff <= (2*base+radius+1)*(count*base+n)
        assert value(actual,base) == target
        if g[-1]:
            actual[0] += 2*g[-1]
            assert value(actual,base) != target
            wraps += 1
        cases += 1
    return cases, wraps


def controls():
    rng = Random(20261221204)
    total = wraps = steps = 0
    for d in (LOW,*AXES,HIGH):
        base = (d<<8)**4
        assert base % TABLE == 0
        plans = {a: Plan(base,a) for a in (1,3)}
        for words in ((0,0), (0xffffffff,0xffffffff), (0x3355aaee,0xdeadc0de)):
            draws = [u for word in words for u in unpack(word)]
            ties = [(-u*(base//TABLE)) % base for u in draws]
            cases = ([-1]+[0]*7, ties, [(x+(-1)**i) % base for i,x in enumerate(ties)])
            for digits in cases:
                tested, rejected = perturbations(base, digits, draws)
                total += tested
                wraps += rejected

        for start in ([-1]+[0]*15, [base//2]*16, [rng.randrange(base) for _ in range(16)]):
            draws = [u for _ in range(4) for u in unpack(rng.getrandbits(32))]
            outgoing = [(x+u*(base//TABLE))//base for x,u in zip(start,draws,strict=True)]
            prev = [-outgoing[-1], *outgoing[:-1]]
            digits = [x-base*g+p for x,g,p in zip(start,outgoing,prev,strict=True)]
            expected = value(start,base)
            modulus = base**len(start)+1
            for a in (1,3,3,1)*3:
                digits = carry(plans[a],digits,draws)
                expected = a*expected**2 % modulus
                assert value(digits,base) == expected
                steps += 1
    assert wraps and total and steps == 144
    print("Adverse digit vectors, reversed wraps rejected, repeated squares", total, wraps, steps)


def cost():
    jobs, retries, _, _ = PLANS["nominal"]
    count = 683*(318*jobs+F(105,100)*retries)
    # Maximum measured combined fee versus the existing 10 ms price floor.
    old = F("16.310935")
    max_saving = count*(old-10)/(1000*YEAR)
    assert 72 < max_saving < 73
    print("Independent bits per digit, fresh MiB per transition", 32//GROUP, N*4//GROUP//2**20)
    print("Maximum T4-years from lowering only the recorded fee", float(max_saving))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the probability and arithmetic checks")
    marginals()
    proof()
    controls()
    cost()
