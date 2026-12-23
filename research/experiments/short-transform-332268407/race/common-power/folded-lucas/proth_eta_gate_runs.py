"""Rational checks for the constraints on the reusable 502-stage schedule."""

from fractions import Fraction

from proth_eta_gates import depths


def main():
    b = depths()
    assert len(b) == 502 and b[0] == 48 and b[-1] == 2**26
    gaps = [b[i]-b[i-1] for i in range(1, len(b))]
    assert all(gap >= j+19 for j, gap in enumerate(gaps, start=2))
    assert min(gaps[49:]) >= 200
    assert all(b[j]-b[j-2] >= b[j+1]-b[j]+50 for j in range(52, len(b)-1))

    error = Fraction(b[-1]+509, 2**48)
    assert error < Fraction(1, 10**6)
    growth = Fraction(81, 50)
    assert 1+1/growth < growth
    assert 128*(growth/2)**22+error < Fraction(13, 10)
    assert 129 < 2**8 and 1+129*2**9 < 2**50
    assert 1+1/growth+Fraction(1, 2**48) < growth
    # The order estimate is 9*2^((gap+20)/4)*2^((2B-gap+10)/2).
    assert 9*2**10*2**26 < 2**(200//4)
    assert (9*2**26)**4 < 2**(191-19)
    blocks = [b[i:i+5] for i in range(50, len(b)-4, 5)]
    assert len(blocks) == 90
    print("Minimum late gap, five-stage blocks, guaranteed mixed products",
          min(gaps[49:]), len(blocks), len(blocks)-21)
    print("Maximum final normalized height with 22 losses", float(128*(growth/2)**22+error))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    main()
