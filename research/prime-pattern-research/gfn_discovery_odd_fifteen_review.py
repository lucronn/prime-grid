"""Matrix recurrence, connected binary evaluation, and updated cost sensitivity."""

from fractions import Fraction
from math import log, log2

import gfn_discovery_odd_fifteen as terminal
import gfn_discovery_odd_fifteen_carry as bridge


def columns(p, t, coeff, imaginary):
    matrix = []
    for position in range(15):
        vector = [0]*15
        vector[position] = pow(t, position, p)
        a, b = terminal.forward(vector, coeff, imaginary)
        matrix.append(a+b)
        back = terminal.inverse(a, b, coeff, imaginary)
        assert all((x-480*y) % p == 0 for x, y in zip(back, vector))
    singletons = 1 if imaginary else 5
    assert 2*len(matrix[0])-singletons == 15
    polarized = traces = 0
    for i, row in enumerate(zip(*matrix)):
        orbit = [(x*pow(8, -1, p) % p, y*pow(8, -1, p) % p) for x, y in row]
        assert orbit[0] == (1, 0)
        a, b = orbit[1]
        assert (b == 0) == (i < singletons)
        orbit += [(2, 0), (2*a % p, 2*b % p)]
        for j in range(2, len(orbit)):
            for z in (0, 1):
                assert (orbit[j][z]-2*a*orbit[j-1][z]+(a*a+3*b*b)*orbit[j-2][z]) % p == 0
                traces += 1
        u, v = orbit[7]
        inputs = [(a, b), (u, v), (a+u, b+v)]
        squares = terminal.square_terms(inputs, p, 3 if not b else 0)
        for j, val in enumerate((a*u-3*b*v, a*v+b*u)):
            assert (squares[2][j]-squares[1][j]-squares[0][j]-2*val) % p == 0
            polarized += 1
    return traces, polarized


def reference(h):
    m = 15*h
    digits = [(-1)**(i//3)*(i**3+13*i+19) for i in range(m)]
    powers = [(8*i+14)//15 for i in range(2*m)]
    square = [0]*m
    for i, x in enumerate(digits):
        for j, y in enumerate(digits):
            degree = i+j
            factor = 1 << (powers[i]+powers[j]-powers[degree])
            square[degree % m] += x*y*factor*(-1 if degree >= m else 1)
    return digits, square


def joined(p, t, coeff, imaginary, h, digits, weighted):
    seed = next(i for i in range(2, p) if pow(i, (p-1)//2, p) == p-1)
    base = pow(seed, (p-1)//(2*h), p)
    roots = [pow(base, 2*k+1, p) for k in range(h)]
    assert len(set(roots)) == h and all(pow(x, h, p) == p-1 for x in roots)
    # Embed in the polynomial directly. The signed permutation is implicit in y^i.
    phase = [(-8*i) % 15 for i in range(len(digits))]
    outputs = []
    for y in roots:
        line = [0]*15
        for i, digit in enumerate(digits):
            line[phase[i]] += digit*pow(y, i, p)
        for j in range(15):
            scale = pow(t, j, p) if weighted else 1
            line[j] = line[j]*scale*pow(bridge.R, -2, p) % p
        a, b = terminal.forward(line, coeff, imaginary)
        a = terminal.square_terms(a, p, 1 if imaginary else 5)
        b = terminal.square_terms(b, p, 0)
        # Account for the single Montgomery reduction in each quadratic output.
        outputs.append([x*pow(bridge.R, -1, p) % p for x in terminal.inverse(a, b, coeff, imaginary)])
    return [sum(x[j]*pow(y, -i, p) for x, y in zip(outputs, roots)) % p
            for i, j in enumerate(phase)]


def check():
    assert terminal.fields() == sorted(bridge.P)
    traces = polarized = words = missed = omitted = 0
    for j, p in enumerate(bridge.P):
        t = bridge.ROOT[j]
        assert t == terminal.twist(p) and pow(t, 15, p) == 2
        assert bridge.RHO[j] == 15*bridge.H*pow(bridge.R, -5, p) % p
        coeff = terminal.constants(terminal.fifth_root(p), p)
        imaginary = p % 5 == 4
        a, b = columns(p, t, coeff, imaginary)
        traces += a
        polarized += b
        for h in (2, 4, 8):
            digits, expected = reference(h)
            good = joined(p, t, coeff, imaginary, h, digits, True)
            bad = joined(p, t, coeff, imaginary, h, digits, False)
            rho = 3840*h*pow(bridge.R, -5, p) % p
            fixture = 15*h*pow(bridge.R, -5, p) % p
            wrong_scale = wrong_twist = 0
            for i, raw in enumerate(good):
                factor = bridge.WEIGHT[i % 15][j]*bridge.M[j]
                correction = bridge.center(bridge.R*pow(rho*factor, -1, p), p)
                old = bridge.center(bridge.R*pow(fixture*factor, -1, p), p)
                target = expected[i]*pow(bridge.M[j], -1, p) % p
                assert bridge.mont(raw*correction, p) % p == target
                wrong_scale += bridge.mont(raw*old, p) % p != target
                wrong_twist += bridge.mont(bad[i]*correction, p) % p != target
                words += 1
            assert wrong_scale and wrong_twist
            missed += wrong_scale
            omitted += wrong_twist
    print("Trace, polarization, CRT words, wrong scale, missing twist",
          traces, polarized, words, missed, omitted)


def prices():
    # Archive phase and nonphase split for a port to the current kernel.
    budget = 93_490.705158
    phases = 73_757.684 + 13_840.382
    late = 2322.592628
    remaining = 93_320.296-phases-late
    base_depth = 80+log2(13)
    margins = []
    for wide in (1, 2):
        old = (2**21)*(11*(1032+83+72*wide)+16*(113*wide+45))//16
        direct = (2**21)*(11*(1008+83+72*wide)+16*(71*wide+80))//16
        # Twelve channels and 15 positions, one shared correction per position.
        digits = 15*2**17
        carry = 7+6+14*7+1+24
        trial = digits*(12*(61+2+wide)+49+carry*wide)+12*2**17*72
        assert trial == (1_986_920_448 if wide == 1 else 2_277_900_288)
        margins.append(direct-trial)
        for reference in (old, direct):
            ratio = trial/reference
            print("Wide cost, reference, trial, product saving percent",
                  wide, reference, trial, 100*(1-ratio))
            for fee in (8/15, 8/15*23856/15364):
                b = 80.
                work = (phases*ratio+remaining)*base_depth
                for _ in range(8):
                    b -= (log(16*fee*late*log(2)/work) + (b-base_depth)*log(2) + 2*log(b))/(log(2)+2/b)
                general = work/b
                screen = late*16*fee*2**(b-base_depth)
                assert 70 < b < base_depth and abs(general/b-screen*log(2)) < 1e-6
                total = general+screen
                print("Fee, depth, conditional T4-years, gap, saving percent, speedup",
                      fee, b, total, total-budget, 100*(1-total/budget), budget/total)
    print("Direct comparison crossover and headroom per field word",
          1+Fraction(margins[0], margins[0]-margins[1]), Fraction(margins[0], 12*digits))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
    prices()
