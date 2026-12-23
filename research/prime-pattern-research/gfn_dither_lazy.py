"""Generate and check a dither carry accepting unreduced narrow inverse words."""

from fractions import Fraction
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import gfn_dither_device as device
from gfn_dither import (AXES, COFACTORS, DELTA, FIELDS, GUARD, N, Plan, Q, SCALE,
                        SPLIT, UNIT, center, dot, nearest, proof)
from gfn_five_sources import _replace
from gfn_packed_schedule import LOW


ROOT = Path(__file__).resolve().parent
R = device.R
HALF = R//2
MAX_LIFT = 7
WEIGHTS = tuple(center(pow(R, 6, q)*pow(m*(N//2), -1, q), q)
                for q, m in zip(FIELDS, COFACTORS, strict=True))
LIMITS = tuple(q if j < 2 else 2*q for j, q in enumerate(FIELDS))


def montgomery(lo, hi, q):
    """Outward integer bounds after subtracting the signed low correction."""
    return -(((HALF-1)*q-lo)//R), (hi+HALF*q)//R


def magnitude(interval):
    return max(map(abs, interval))


def weights():
    bounds = []
    for q, w, limit in zip(FIELDS, WEIGHTS, LIMITS, strict=True):
        assert limit <= HALF and q*(2-q) % R == 1
        edge = (limit-1)*w
        bounds.append(montgomery(min(0, edge), max(0, edge), q))
    total = sum(Fraction(magnitude(t), q) for t, q in zip(bounds, FIELDS, strict=True))
    bounds.append((-MAX_LIFT, MAX_LIFT))
    mass = sum(map(magnitude, bounds))
    assert total < Fraction(6832, 1000) and mass < 7_926_000_000
    # Quantized slopes, the top-word shift and rounded reciprocal.
    error = Fraction(mass+SPLIT, 7864*UNIT)+Fraction(MAX_LIFT*45700*UNIT, 1 << 57)
    assert error < Fraction(4, 1000) < 1-GUARD
    assert total+error+1 < MAX_LIFT+1 and Fraction(mass, SCALE) < DELTA
    assert sum(magnitude(bounds[j])*magnitude(bounds[j+1])
               for j in range(0, 12, 2)) < 1 << 63
    return bounds, mass


def dot_range(bounds, row):
    """Check paired factors and the dense dot including every partial sum."""
    low = high = absolute = 0
    for j, ((left, right), a) in enumerate(zip(bounds, row, strict=True)):
        assert -HALF <= left+row[j ^ 1] <= right+row[j ^ 1] < HALF
        x, y = left*a, right*a
        low += min(x, y)
        high += max(x, y)
        absolute += max(abs(x), abs(y))
    assert absolute < 1 << 63
    return low, high


def recenter(d, multiplier):
    plan = Plan((d << 8)**4, multiplier)
    bounds, mass = weights()
    high, low = map(list, zip(*plan.slope, strict=True))
    frac_high, frac_low = zip(*plan.frac, strict=True)
    exceptional = high[-1]
    high[-1] = 0
    top = magnitude(dot_range(bounds, high))
    assert top < MAX_LIFT*45700*UNIT < 1 << 55
    low_part = magnitude(dot_range(bounds, low))+magnitude(dot_range(bounds, frac_low))
    high_part = magnitude(dot_range(bounds, frac_high))+top+MAX_LIFT*exceptional+UNIT
    assert low_part <= mass*SPLIT < 1 << 63
    assert high_part+mass < 1 << 63
    small = (high_part+mass)//UNIT+1
    flags = []
    for j, q in enumerate(FIELDS):
        lo, hi = dot_range(bounds, plan.matrix[j])
        assert magnitude((lo, hi))+small < 1 << 63
        z = magnitude(montgomery(lo-small, hi+small, q))
        # The previous z is negated at the wrap, so exclude INT_MIN too.
        flags.append(z >= HALF)
        if flags[-1]:
            assert 2*z < 3*q
            z = q//2
        raw = center(multiplier*COFACTORS[j]*pow(R, -1, q), q)
        cancel = center(-plan.base, q)
        outgoing = magnitude(bounds[j])*abs(raw)+z*(1+abs(cancel))
        assert outgoing < HALF*q
    return flags


def sources(d):
    """Return the two replacement sources for the packed device payload."""
    if not __debug__:
        raise RuntimeError("enable the lazy carry range checks")
    header = device.header(d)
    original = device.initializer(["false"]*len(FIELDS))
    for multiplier in (1, 3):
        flags = device.initializer(["true" if b else "false" for b in recenter(d, multiplier)])
        block = device.specialization(d, multiplier)
        header = _replace(header, block, _replace(block, original, flags))
    carry = _replace((ROOT/"gfn_dither_carry.cuh").read_text(),
                     "x.t[j] = recover(src[j*n+i],p.weights[j],p.folded[j],p.q[j]);",
                     """// The nine narrow inverse fields may still be in [0,2q).
        const U word = src[j*n+i];
        x.t[j] = high(S(word),p.weights[j])-high(S(word*p.folded[j]),p.q[j]);""")
    return {"gfn_dither_carry.cuh": carry, "gfn_dither_plan.h": header}


def raw_weight(x, w, q):
    correction = center(x*w*(2-q), R)
    return (x*w-correction*q)//R


def lift_fixture():
    """Find representatives requiring lift -7, outside the old centered range."""
    rng = Random(2026122122)
    words = []
    total = 0
    for q, w, limit, m in zip(FIELDS, WEIGHTS, LIMITS, COFACTORS, strict=True):
        word = min((rng.randrange(limit) for _ in range(2048)), key=lambda x: raw_weight(x, w, q))
        words.append(word)
        total += raw_weight(word, w, q)*m
    coefficient = total+MAX_LIFT*Q
    assert 0 < coefficient < GUARD*Q
    return words, coefficient


def overflow_controls():
    """Exhibit legal inverse words where each added centering flag is necessary."""
    rng = Random(2026122127)
    choices = []
    for q, w, limit in zip(FIELDS, WEIGHTS, LIMITS, strict=True):
        samples = sorted(raw_weight(rng.randrange(limit), w, q) for _ in range(16384))
        choices.append((samples[:12], samples[-12:]))
    for multiplier, field, sign in ((1, 0, 1), (3, 0, 1), (3, 1, -1)):
        assert recenter(LOW, multiplier)[field]
        plan = Plan((LOW << 8)**4, multiplier)
        row = plan.matrix[field]
        q = FIELDS[field]
        for _ in range(2000):
            t = [rng.choice(pair[sign*a > 0]) for pair, a in zip(choices, row[:11], strict=True)]
            total = dot(t, COFACTORS)
            t.append(-nearest(total, Q))
            c = total+t[-1]*Q
            # An even-index coefficient with previous coefficient and draw zero.
            small = sum(v*(hi*SPLIT+lo) for v, (hi, lo) in zip(t, plan.frac, strict=True))//SCALE
            value = dot(t, row)+small
            z = (value-center(value*(2-q), R)*q)//R
            if abs(z) >= HALF:
                assert abs(c) < GUARD*Q and (z*R-dot(t, plan.whole)-small) % q == 0
                assert (center(z, R)-z) % q != 0
                print("Multiplier, field, unsafe quotient before centering", multiplier, field, z)
                break
        else:
            raise AssertionError("missing signed quotient overflow control")


def host_test():
    # Run the existing GMP checks with a mixture of both narrow representatives.
    # At two even slots also force the maximum legal input and a lift of -7.
    test = (ROOT/"gfn_dither_device_test.cpp").read_text()
    test = _replace(test, "words[i] = U(scale*words[i]%q);",
                    "words[i] = U(scale*words[i]%q)+(j>=2 && ((i+j+step)&1) ? q : 0);")
    words, coefficient = lift_fixture()
    test = _replace(test, "if (i&1) c -=", f"""if (i==4) c = Z("{coefficient}");
        if (i==6) c = -(Z(1)<<140); // -R^5/(N/2) maps to -1 in all fields.
        if (i&1) c -=""")
    test = _replace(test, "src.words[j*n+i] = mod(c*factor(primes[j],5),primes[j]);",
                    f"""src.words[j*n+i] = mod(c*factor(primes[j],5),primes[j])
                              + (j>=2 && (i==6 || ((i+j)&1)) ? primes[j] : 0);
        constexpr U hard[] = {device.initializer(words)};
        if (i==4) {{
            for (int j=0; j<fields; ++j) {{
                assert(hard[j]%primes[j] == src.words[j*n+i]%primes[j]);
                src.words[j*n+i] = hard[j];
            }}
        }}""")
    test = _replace(test, "const auto chosen = quotient<true,A>",
                    "if (i==4) assert(x.t[11]==7);\n        const auto chosen = quotient<true,A>")
    return test


def check():
    proof()
    overflow_controls()
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        test = directory/"lazy.cpp"
        test.write_text(host_test())
        binary = directory/"lazy"
        for d in AXES:
            for name, body in sources(d).items():
                (directory/name).write_text(body)
            for multiplier in (1, 3):
                flags = recenter(d, multiplier)
                print("D, multiplier, recentered quotient rows", d, multiplier,
                      [j for j, enabled in enumerate(flags) if enabled])
            run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                 "-fsanitize=undefined", "-fno-sanitize-recover=all", f"-DPACKED_D={d}",
                 "-I", ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
                 test, "-lgmpxx", "-lgmp", "-o", binary], check=True, timeout=35)
            run([binary], check=True, timeout=30)


if __name__ == "__main__":
    check()
