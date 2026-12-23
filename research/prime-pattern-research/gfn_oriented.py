"""Field width, carry margin and narrow-field obstruction for the oriented transform."""

from fractions import Fraction as F
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_dither import AXES, DELTA, HIGH, LOW, N, SCALE, TABLE, UNIT


R = 1 << 32


def largest(count, bound, order):
    result = []
    for k in range((bound-2)//order,0,-1):
        q = k*order+1
        if fmpz(q).is_prime():
            result.append(q)
            if len(result) == count:
                return tuple(result)
    raise ValueError("insufficient transform fields")


def arithmetic():
    fields = largest(11, (2*R+6)//7, N)
    q = max(fields)
    assert 7*q < 2*R
    # Forward unweighted word <=q and weighted word <3q/4.
    y = F(1,2)+F(7*q,8*R)
    assert y < F(3,4) and (1+y)*q < R//2
    # Terminal uses two products, followed by one signed Montgomery reduction.
    assert 2*q*q < 1 << 63
    raw = F(1,2)+F(2*q,R)
    assert (raw+F(1,2))*q < R//2
    assert raw+F(1,2) < F(7,4)

    low,high = (LOW<<8)**4,(HIGH<<8)**4
    product = prod(fields)
    mass = sum(q//2 for q in fields)+6
    assert mass < 6_507_000_000
    assert 10_953*high**2 < product < 21_216*low**2
    assert (3*product+high) < 64_000*low*(low-1)
    assert F(mass,SCALE)<DELTA and DELTA+F(64_002,low)<F(1,2*TABLE)
    assert F(3*21_216,min(fields)) < F(1,2048)
    h_error = F(mass+(1<<24),10_953*UNIT)+F(6*64_000*UNIT,1<<57)
    assert h_error < F(4,1000)
    assert 6*64_000*UNIT < 1 << 55
    assert mass*(UNIT//2+UNIT//2048+3)+6*64_000*UNIT+UNIT < 1 << 63
    for p in fields:
        assert mass*(p//2+1)<min(1<<63,F(4,5)*R*p)
    # Keep the previous 144-change limit and its Bernstein exponent.
    threshold = F(19*10_953,20)-2-F(N,TABLE**2)-(2+DELTA+F(64_002,low))*(144+F(N,low))
    assert threshold > 10_115 > 7181
    # The six smallest fields can recover the quotient with the same 2^30 estimate.
    bottom = fields[-6:]
    estimate = sum(F(abs(p-UNIT),2*UNIT) for p in bottom)+F(2*high,prod(bottom))
    assert estimate < F(1,4)
    print("Oriented k", [p//N for p in fields])
    print("Q/B², mass, lift error, guard, refresh error",
          product/high**2,product/low**2,mass,float(h_error),float(threshold),float(estimate))
    return fields


def obstruction():
    # Every terminal pair or quartet needs at least n/2 dividing p-1.
    narrow = largest(11,1 << 30,N//2)
    b = (max(AXES)<<8)**4
    q = prod(narrow)
    assert q+N*(b+1)<2397*b*b
    # Central binomial mass >= 1/sqrt(2m), with m=n/2. Round each step down.
    m = N//2
    assert 1449**2 > 2*m
    scale = 10**47
    term = scale//1449
    total = 0
    for j in range(2909):
        if j >= 2397:
            total += 2*term
        term = term*(m//2-j)//(m//2+j+1)
    assert F(total,scale)>F(252068,10**11)
    print("All-narrow k", [p//(N//2) for p in narrow])
    print("Q/B² and wrap probability lower bound at high trial D",q/b**2,total/scale)


def replay(fields):
    folder = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"oriented"
        run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-Werror",
             "-fsanitize=undefined","-fno-sanitize-recover=all",
             folder/"gfn_oriented_test.cpp","-o",binary],check=True,timeout=25)
        result = run([binary],check=True,capture_output=True,text=True,timeout=45)
        header,count = result.stdout.splitlines()
        assert tuple(map(int,header.split())) == fields
        assert count == f"{N*len(fields)} full-size outputs matched"
        print(count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    selected = arithmetic()
    obstruction()
    replay(selected)
