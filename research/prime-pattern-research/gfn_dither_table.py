"""Bound and test rounding tables made with 256 independent field coefficients."""

from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_dither import DELTA, FIELDS, GUARD, HIGH, LOW, N, Q, TABLE


FIELD = FIELDS[0]
WIDTH = 256
BIN = (FIELD-1)//TABLE
TRANSITIONS = (318*2_000_000+4_000_000)*683
STATES = 2_000_000*333_192_838+4_000_000*(1<<20)+TRANSITIONS


def exponential_upper(x):
    assert 0 <= x <= 1
    partial = sum(x**k/factorial(k) for k in range(12))
    return partial+x**12/factorial(12)/(1-x/13)


def proof():
    assert fmpz(FIELD).is_prime() and FIELD == BIN*TABLE+1 and BIN == 32512
    assert pow(1213133211,N//2,FIELD) == FIELD-1
    # One 31-bit proposal per coefficient, accepting values below FIELD.
    # Stop on the 37th rejection instead of biasing the table.
    assert F((1<<31)-FIELD,1<<31) < F(1,128)
    exhaustion = TRANSITIONS*F(comb(292,37),128**37)
    assert exhaustion < F(53,10**21)
    small, large = (LOW<<8)**4, (HIGH<<8)**4
    deviation = DELTA+F(46_001,small)
    assert 2*deviation < F(1,TABLE)

    # At most one ambiguous bin per coordinate. The 112th factorial moment
    # uses only 112 evaluations and so agrees with the independent model.
    peak = F(BIN+1,FIELD)
    changes = comb(N,112)*peak**112/comb(144,112)
    assert changes < F(18,10**47)
    eps = F(1,TABLE)+F(1,FIELD)
    variance = 2*N*(F(1,4)+eps**2)**2
    bound = 2*(1+eps**2)
    threshold = GUARD*F(Q,large**2)-2-N*eps**2-(2+deviation)*(144+F(N,small))
    assert threshold > 7181

    # The 128th power of the centered paired sum involves at most 256
    # distinct coordinates per term. Use Bernstein only in the iid model.
    t = F(22,1000)
    exponent = variance*t*t/(2*(1-bound*t/3))
    assert exponent < F(644,10)
    mgf = exponential_upper(F(1))**64*exponential_upper(F(2,5))
    coefficient = 2*factorial(128)*mgf/(t*7181)**128
    risk = STATES*(changes+N*coefficient)+exhaustion
    assert risk < F(39,10**18)
    print("Threshold, iid log mgf, changes, exhaustion, total",
          *(float(x) for x in (threshold,exponent,changes,exhaustion,risk)))
    print("Fresh bytes per transition, reduction",292*4,round(2*N/(292*4),3))


def small_moments():
    # A degree-three polynomial on F_7 matches four-coordinate moments.
    # Removing the highest coefficient breaks each identity.
    targets = (1,0,3,2,1,3)
    for width in (3,4):
        second = fourth = 0
        for poly in product(range(7),repeat=width):
            buckets = []
            for point in range(6):
                x = 0
                for a in reversed(poly):
                    x = (x*point+a)%7
                buckets.append(4*x//7)
            centered = [7*int(u>=4-c)-(2*c-1) for u,c in zip(buckets,(1,2,3)*2,strict=True)]
            # Both orders of each off-diagonal product contribute.
            paired = centered[0]*centered[3]+centered[1]*centered[2]-centered[4]*centered[5]
            second += (2*paired)**2
            fourth += comb(sum(x==y for x,y in zip(buckets,targets,strict=True)),4)
        assert (F(second,7**width)==1104) == (width==4)
        assert (F(fourth,7**width)==F(104,2401)) == (width==4)
        print("Toy coefficients, second moment, ambiguity moment",width,
              F(second,7**width),F(fourth,7**width))


def host():
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"table"
        source = Path(__file__).with_name("gfn_dither_table_test.cpp")
        run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-Werror",source,"-o",binary],
            check=True,timeout=20)
        run([binary],check=True,timeout=30)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable table assertions")
    proof()
    small_moments()
    host()
