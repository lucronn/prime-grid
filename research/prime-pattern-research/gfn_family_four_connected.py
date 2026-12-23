"""Verify the actual C=4z^4 prefix, staged signed squares and restored images."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz
import gmpy2 as mp
import numpy as np

import gfn_discovery_rotated_checkpoint as checkpoint
from gfn_discovery_rotated_carry import N, S, T, VARIABLE
from gfn_doubled_order import component
from gfn_family_four_even_census import REFERENCE, even, family
from gfn_family_four_even_order import load
from gfn_family_four_twist_cost import height
from gfn_fourth_link import linked, port_data, record
from gfn_fourth_port import rounded, staged_columns


SPAN = 1 << 20
FACTOR = 167_772_161
HEAD = SPAN + 1


def control():
    """Select a timing input already excluded by the public first sieve."""
    q = FACTOR
    assert fmpz(q).is_prime() and q == 10 * (8*N) + 1
    assert S*T % q and q not in checkpoint.ordinary.REPLAY
    xs, ys = even.axes()
    for x in xs:
        if x % 2 == 0:
            continue
        for y in ys:
            z = x*y
            if not (z % 2 and family.MINIMUM <= z <= family.MAXIMUM):
                continue
            radix = 4*z**4
            if pow(radix, N, q) != q-1 or mp.is_power(z):
                continue
            assert (pow(fmpz(4), N, fmpz(q))*pow(fmpz(z), 4*N, fmpz(q))) % q == q-1
            half = pow(radix, N, 2*(q-1))//2
            sign = pow(3, half, q)
            assert sign != q-1 and pow(sign, 5, q) == 1
            print("Public control x, y, z, q, Euler sign modulo q", x, y, z, q, sign)
            return z
    raise ValueError("No public strike on the specified axes")


def interval_counts(bits):
    """Match both the number of triplings and the type of the separate exit."""
    return tuple((bits[i:i+1584].count("1"), int(bits[i+1583])) for i in (29, 1613))


def balanced():
    """Find a naturally matched pair by inspecting previously eliminated inputs."""
    from gfn_discovery_middle_reference import PREFIX, exponent, schedule

    reference = exponent(schedule.plan())
    assert sha256(reference.encode()).hexdigest() == PREFIX
    target = interval_counts(reference)
    first = interval_counts(proof_prefix(control()))
    print("d=484 and initial control, triplings and last bit", target, first)
    q = FACTOR
    xs, ys = even.axes()
    right = {}
    for y in ys:
        right.setdefault(pow(y, 4*N, q), []).append(y)
    powers = {r: component(r, 37) for factors in (*xs.values(), *ys.values())
              for r in factors if r != 2}
    seen = set()
    for x in xs:
        key = -pow(4*x**4, -N, q) % q
        for y in right.get(key, ()):
            z = x*y
            odd = z//(z & -z)
            if not family.MINIMUM <= z <= family.MAXIMUM or z in seen or mp.is_power(odd):
                continue
            if len(seen) == 100_000:
                raise ValueError("No match in the specified public sample")
            seen.add(z)
            radix = 4*z**4
            assert pow(radix, N, q) == q-1
            w = prod(powers[r] for r in set(xs[x]+ys[y]) if r != 2)
            # Compare two rounded powers to locate the leading 3197 bits.
            heads = []
            for direction in (mp.RoundDown, mp.RoundUp):
                with mp.context(precision=3328, round=direction):
                    v, _ = (mp.mpfr(radix)**N/(2*w)).as_mantissa_exp()
                    heads.append(v >> (v.bit_length()-3197))
            assert heads[0] == heads[1]
            bits = heads[0].digits(2)
            if interval_counts(bits) != target:
                continue
            if int(bits[:28], 2)*arb(3).log() >= N*arb(radix).log():
                continue
            assert int(bits[:29], 2)*arb(3).log() > N*arb(radix).log()+1
            sign = pow(3, pow(radix, N, 2*(q-1))//2, q)
            assert sign != q-1 and pow(sign, 5, q) == 1
            assert pow(fmpz(radix), N, fmpz(q)) == q-1
            assert proof_prefix(z).startswith(bits)
            print("Balanced x, y, z, sign, checked", x, y, z, sign, len(seen))
            return z
    raise ValueError("No matched strike on the public axes")


def proof_prefix(z):
    """Enclose C^N/(2W) from the odd part, then independently from C."""
    a = (z & -z).bit_length()-1
    s, odd = 2+4*a, z >> a
    radix = 4*z**4
    assert 0 <= a <= 6 and odd % 2 and odd % 3 and not mp.is_power(odd)
    assert radix == odd**4 << s and radix % 12 == 4
    factors = {int(r): e for r, e in fmpz(odd).factor()}
    assert 1 <= len(factors) <= 9 and prod(r**e for r, e in factors.items()) == odd
    w = prod(component(r, 37) for r in factors)
    assert odd**16 % w == 0 and 2**37 <= w < 2**373
    assert w//prod(factors) < 2**333

    # Track the discarded low bits by an exact common power of two.
    low = high = mp.mpz(odd)
    shift = 0
    assert 4*N == 1 << 23
    for _ in range(23):
        low, high = low*low, high*high
        trim = max(0, high.bit_length() - HEAD - 640)
        low >>= trim
        high = -(-high >> trim)
        shift = 2*shift + trim
    low //= w
    high = -(-high//w)
    drop = low.bit_length()-HEAD
    assert drop > 0 and (low >> drop) == (high >> drop)
    prefix = low >> drop
    plain = s*N-1
    steps = shift + drop + SPAN + plain
    assert height(z)-374 <= steps <= height(z)-38 and steps > plain + SPAN
    for direction in (mp.RoundDown, mp.RoundUp):
        with mp.context(precision=HEAD+160, round=direction):
            value = mp.mpfr(radix)**N/(2*w)
            mantissa, exponent = value.as_mantissa_exp()
            assert mantissa.bit_length() + exponent - 1 == steps
            assert (mantissa >> (mantissa.bit_length()-HEAD)) == prefix
    bits = prefix.digits(2)
    assert len(bits) == HEAD and bits[0] == "1"
    # Find the first prefix for which the unreduced base-three power exceeds P.
    h = N*arb(radix).log()
    warm = next(j for j in range(1, 32) if int(bits[:j+1], 2)*arb(3).log() > h)
    assert int(bits[:warm], 2)*arb(3).log() < h
    assert int(bits[:warm+1], 2)*arb(3).log() > h+1
    print("z, s, digits, steps, plain, first wrap, ones, prefix digest",
          z, s, family.digits(z), steps, plain, warm, bits[1:].count("1"),
          sha256(bits.encode()).hexdigest())
    return bits


def tables(radix):
    p = checkpoint.plan(radix)
    assert p.s == S and 2*(2*S+1) < radix and S*T >= family.RATIO*radix**2
    assert gcd(radix, S*T) == gcd(pow(radix, N, S)+1, S) == 1
    assert tuple(q for q, *_ in p.fields[:5]) == tuple(VARIABLE)
    # The scaled base-three initial image has just one nonzero digit.
    digit = -3*S
    words = [digit*scale % q for q, _, _, scale in p.fields]
    assert abs(digit) < radix and digit & 1 and words[:5] == [0]*5 and all(words[5:])
    for x, (q, _, _, scale) in zip(words, p.fields, strict=True):
        assert x*pow(scale, -1, q) % q == digit % q
    return {
        checkpoint.boundary.TABLES: checkpoint.tables(p),
        checkpoint.CONSTANTS: checkpoint.constants(p),
        checkpoint.WEIGHTS: checkpoint.ordinary.carry_table(radix, from_witness=True),
    }


def check_host(z, bits, constants, dense, timing):
    radix = 4*z**4
    print("Checking z, exact ties, dense", z, radix % (1 << 14) == 0, dense, flush=True)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        data = port_data(radix, False)
        data.update(constants)
        data["replay.hpp"] = staged_columns(data[rounded.LAYOUT])
        for name, text in data.items():
            (folder/name).write_text(text)
        if dense:
            t = checkpoint.DENOMINATOR
            assert gcd(S*radix, t) == gcd(pow(radix, N, t)+1, t) == 1
            checkpoint.device_check(folder)
            if timing:
                schedule = f'constexpr char exponent_bits[] = "{bits[:6365]}";\n'
                checkpoint.reference_schedule(folder, schedule)
            with TemporaryDirectory() as directory:
                launches = Path(directory)
                for name, text in linked(radix, False).items():
                    (launches/name).write_text(text)
                record(launches, bits[1:])
        checkpoint.host(folder, dense)


def run(path, stage):
    live = load(path, "<u8", REFERENCE[40][2])
    assert len(live) == 4_093_353 and np.all(live[1:] > live[:-1])
    _, _, _, fixtures = even.census(live, depth=40)
    test = balanced() if stage == "balanced" else control()
    assert test not in fixtures and not (live == test).any()
    endpoints = {int(live[-1]), fixtures[-3]}
    assert {z & -z for z in endpoints} == {1, 64}
    boundaries = set(fixtures[::3]) | {int(live[0]), int(live[-1])}
    groups = {"control": [test], "balanced": [test], "endpoints": sorted(endpoints),
              "boundaries": sorted(boundaries - endpoints)}
    if stage in ("all", "prefix"):
        choices = [test, *fixtures]
    else:
        choices = groups[stage]
    for z in choices:
        bits = proof_prefix(z)
        constants = tables(4*z**4)
        if stage != "prefix" and (z == test or z in boundaries):
            check_host(z, bits, constants, z in endpoints or z == test, z == test)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the full verification checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    parser.add_argument("--stage", choices=("prefix", "control", "balanced", "endpoints", "boundaries", "all"),
                        default="all")
    args = parser.parse_args()
    with ctx.workprec(224):
        run(args.live, args.stage)
