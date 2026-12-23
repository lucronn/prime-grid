"""Second parity plan and an independent unscaled twelve-field reference."""

from collections import Counter
from hashlib import sha256
from math import prod

from flint import arb, ctx

from gfn_aligned_octet_boundary import REPLAY
from gfn_discovery_parity_check import N, Plan
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_parity_schedule import HEAD, witness
from gfn_dither_device import initializer
from structure import progression_primes


HOLDOUT = (2, 3, 5, 15, 35)
BASE = 574094988618953658392043778029369607617131840026
PREFIX = "1ed162a0a1da709016c4a293ec8ff4894b8f83f1aa9fe5e889f5a903b74c4e8c"


def plan():
    p = Plan([VARIABLE[i] for i in HOLDOUT], list(PRIMES[:6]), 538, Counter())
    assert p.radix == BASE and not set(HOLDOUT).intersection((0, 1, 10, 16, 21))
    assert all(pow(BASE, N, q) != q-1 for q in progression_primes(2*N, (1 << 32)-1))
    return p


def head(p):
    """Use C^N/(2 S² 269⁵) with a terminal run of N−1 binary zeros."""
    assert p.radix == 2*269*p.s and 269**4 < 1 << 37 <= 269**5
    with ctx.workprec(HEAD+192):
        logarithm = N*arb(p.radix).log()-arb(2*p.s**2*269**5).log()
        total = logarithm/arb(2).log()
        steps = int(total.floor().unique_fmpz())
        leading = ((total-steps+HEAD-1)*arb(2).log()).exp().floor().unique_fmpz()
        digits = int((N*arb(p.radix).log()/arb(10).log()).floor().unique_fmpz())+1
    assert (digits, steps, steps-(N-1)) == (100_157_849, 332_716_829, 330_619_678)
    bits = bin(int(leading))[2:]
    assert len(bits) == HEAD and sha256(bits.encode()).hexdigest() == PREFIX
    assert int(bits[:29], 2) == 0x1999FB1F and bits[29:425].count("1") == 196
    return bits


def schedule():
    p = plan()
    words, parity = witness(p)
    assert parity == 1
    return f"""
constexpr char exponent_bits[] = "{head(p)}";
constexpr U witness[] = {initializer(words)};
constexpr uint8_t witness_parity = {parity};
"""


def constants(length=N, *, p=None):
    if p is None:
        p = plan()
    assert 2 <= length <= N and length & (length-1) == 0
    return f"""#pragma once
namespace ordinary_constants {{
inline constexpr unsigned primes[12] = {initializer(REPLAY)};
inline constexpr unsigned fields[11] = {initializer(q for q, *_ in p.fields)};
inline constexpr unsigned scales[11] = {initializer(row[-1] for row in p.fields)};
inline constexpr int length = {length};
inline constexpr int multiplier = {p.d};
inline constexpr char radix[] = "{p.radix}";
}}
"""


def carry_table(base=BASE, *, from_witness=False):
    """Generate the exact radix-C split of each CRT basis weight and of Q."""
    q = prod(REPLAY)
    unit = 1 << 40
    mass = sum(r//2 for r in REPLAY)+6
    # A chain starting at 3 admits the tighter induction |digit| <= 3C/2.
    # Each low or middle remainder costs <= C(1/2 + mass/(2*unit)).
    # Their sum also includes the low quotient and the delayed high digit.
    limit = 2*base
    if from_witness:
        limit = 3*base//2
        assert 3 <= limit
        assert base*(unit+mass) + (mass+1+(1 << 42))*unit < limit*unit
    bound = 3*N*limit**2
    assert 10000*bound < q and 200*mass < unit
    # Each dot uses centered signed CRT coordinates and six radix-2^27 limbs.
    # Each subtracts one rounded radix-C multiple. Joining adds two adjacent
    # residuals and a much smaller contribution delayed by two positions.
    assert 5*mass*(1 << 27) < 1 << 63 and 2*base < 1 << 161
    assert 2*(1 << 42) < base//1000

    def fraction(x):
        value = (x*unit+base//2)//base
        return initializer([value >> 20, value % (1 << 20)])

    def limbs(x):
        assert 0 <= x < 1 << 162
        return initializer([(x >> (27*j)) % (1 << 27) for j in range(6)])

    parts = [q//r for r in REPLAY]+[q]
    rows = []
    for x in parts:
        hi, low = divmod(x, base)
        high, middle = divmod(hi, base)
        rows.append(initializer([limbs(low), limbs(middle), high,
                                 fraction(low), fraction(middle)]))
    # The thirteenth term is the CRT correction (magnitude <= 6).
    # Add mass+1 for the rounded middle column when bounding the high digit.
    # Each centered term is bounded by its own field's half-width. Using
    # the largest cofactor for all twelve overstates the low-radix case.
    high_bound = sum((r//2)*(w//base**2) for r, w in zip(REPLAY, parts[:-1], strict=True))
    assert high_bound+6*(q//base**2)+mass+1 < 1 << 42
    field_rows = []
    for r, w in zip(REPLAY, parts[:-1], strict=True):
        residues = [pow(2, 27*j, r) for j in range(6)]
        assert r < 1 << 30 and 6*(1 << 27)*r < 1 << 63
        field_rows.append(initializer([r, pow(w, -1, r), (unit+r//2)//r, initializer(residues)]))
    return f"""
ORDINARY_TABLE Field moduli[12] = {initializer(field_rows)};
ORDINARY_TABLE Weight weights[13] = {initializer(rows)};
ORDINARY_TABLE unsigned base[6] = {limbs(base)};
"""


def check_selection():
    from gfn_discovery_parity_grid import axis, select, screen

    columns = axis()
    rows = select(columns)
    live = screen(columns, rows)
    counts = Counter()
    best = None
    old = {0, 1, 10, 16, 21}
    for i, (row, mask) in enumerate(zip(rows, live, strict=True)):
        if row.d != 538:
            continue
        while mask:
            bit = mask & -mask
            mask -= bit
            j = bit.bit_length()-1
            product, group = columns[j]
            fields = tuple(sorted(row.pair+group))
            fresh = len(set(fields)-old)
            counts[fresh] += 1
            candidate = fresh, row.key*product, fields, i, j
            if best is None or candidate > best:
                best = candidate
    assert best == (5, BASE, HOLDOUT, 18, 1)
    assert [counts[k] for k in range(6)] == [1, 58, 1308, 13411, 44535, 28876]
    print("538 survivors, disjoint, selected row and column", sum(counts.values()), counts[5], *best[-2:])


def check_host(folder):
    from pathlib import Path
    from subprocess import run
    from gfn_discovery_ordinary_ntt import CHECK

    root = Path(__file__).resolve().parent
    (folder/"gfn_discovery_ordinary_constants.h").write_text(constants())
    (folder/"gfn_discovery_ordinary_weights.h").write_text(carry_table())
    (folder/"parity_schedule.h").write_text(schedule())
    (folder/"ordinary_transform.hpp").write_text(CHECK.split("Image direct(")[0])
    binary = folder/"ordinary"
    run(["/usr/bin/clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", root,
         "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         root/"gfn_discovery_ordinary_host.cpp", "-lgmpxx", "-lgmp", "-o", binary],
        check=True, timeout=40)
    run([binary], check=True, timeout=40)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from pathlib import Path
    from tempfile import TemporaryDirectory

    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--preflight", action="store_true")
    args = cli.parse_args()
    with TemporaryDirectory() as scratch:
        if args.preflight:
            from gfn_discovery_match_preflight import check
            from gfn_discovery_ordinary_t4 import configuration

            check(Path(scratch), "four", driver=configuration, parity_kernels=15)
        else:
            check_selection()
            check_host(Path(scratch))
