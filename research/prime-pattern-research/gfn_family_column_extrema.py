"""Compare the linked K/S PTX and integer carry on the 41- and 42-bit endpoints."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from gfn_discovery_field_forecast import SCREEN42, advance, digest
from gfn_discovery_match_t4 import RENAMES, isolate, manifest
from gfn_discovery_parity_extremes import active, arithmetic, extrema, ordinary, setup, signatures
import gfn_discovery_parity_kernel as parity
from gfn_dither_columns_ptx import kernel_bodies
from gfn_family_column_connected import ENTRY, EXPECTED, Trial
from gfn_family_column_confirm import ORIGINAL


def endpoints():
    columns, rows, first = active()
    second, _ = advance(columns, rows, first, 41)
    assert second.sum() == 3_603_715 and digest(second) == SCREEN42
    records = {}
    for bits, mask, expected in (
        (41, first, "a2f656dc56f9fdbcc74bf08a76b2138f714418de3096370a5bbb07d3f849a4c2"),
        (42, second, "cf214043cd0e527ded56dadbafed1cb194b25c5821182b925d49b406655ba6db"),
    ):
        plans = extrema(columns, rows, mask)
        payload = "".join(f"{p.d} {p.radix}\n" for p in plans)
        assert sha256(payload.encode()).hexdigest() == expected
        records[bits] = plans
    changes = [(p.d, i % 2) for i, (p, q) in enumerate(zip(*records.values(), strict=True))
               if p.radix != q.radix]
    assert changes == [(460, 1), (518, 1)]
    print("New upper endpoints", changes)
    return {p.radix: p for plans in records.values() for p in plans}


def boundary_cases():
    """Known d=512 composites on opposite sides of the 317th full span."""
    from flint import arb, ctx, fmpz
    import gmpy2 as mp

    from gfn_checks import SPAN
    from gfn_discovery_parity_grid import N, PRIMES, VARIABLE, axis, select
    from gfn_discovery_parity_schedule import witness

    columns = axis()
    rows = select(columns)
    cases = [
        (54, 2661, 985_661_441, -4, "8cc26866dd6dc677f04bee6be1237a99f5f03ad21320f50928f48d52493f15dd"),
        (1772, 862, 754_974_721, 9, "4adc6d06514c9e95c4d700f4fa4ecc41869addb7a73aa03352aa1c6217bd1a61"),
    ]
    width = 1 + 28 + 4*1584
    plans = {}
    for i, j, divisor, offset, digest in cases:
        row = rows[i]
        column, triple = columns[j]
        assert row.d == 512 and row.unique >> j & 1
        variable = [VARIABLE[k] for k in sorted(row.pair+triple)]
        plan = parity.Plan(variable, list(PRIMES[:6]), row.d, Counter())
        assert plan.radix == row.key*column and witness(plan)[1] == 1
        assert 1 < divisor < plan.radix and fmpz(divisor).is_prime()
        assert pow(plan.radix, N, divisor) == divisor-1
        # With d=512 the odd part of the proof exponent is S^(N-2).
        mixed = 317*SPAN+offset-(9*N-1)
        with ctx.workprec(width+256):
            bits = (N-2)*arb(plan.s).log()/arb(2).log()
            assert bits.floor().unique_fmpz() == mixed
            head = int((arb(2)**(bits-mixed+width-1)).floor().unique_fmpz())
            digits = int((N*arb(plan.radix).log()/arb(10).log()).floor().unique_fmpz())+1
            warm = head >> (width-29)
            height = N*arb(plan.radix).log()
            assert (warm >> 1)*arb(3).log() < height < warm*arb(3).log()
        for rounding in (mp.RoundDown, mp.RoundUp):
            with mp.context(precision=width+180, round=rounding):
                value, exponent = (mp.mpfr(plan.s)**(N-2)).as_mantissa_exp()
                assert int(value.bit_length()+exponent-1) == mixed
                assert int(value >> (value.bit_length()-width)) == head
        binary = bin(head)[2:]
        assert len(binary) == width and sha256(binary.encode()).hexdigest() == digest
        triples = [binary[k:k+1584].count("1") for k in range(29, width, 1584)]
        print("Radix, divisor, digits, step offset, warm, triples", plan.radix,
              divisor, digits, offset, hex(warm), triples)
        plans[plan.radix] = plan
    return plans


def headers(plan):
    return {
        parity.kernel.PLAN: isolate("".join(parity.parameters(plan, a) for a in (1, 3))),
        RENAMES[parity.rounded.ARITHMETIC]: isolate(parity.arithmetic([q for q, *_ in plan.fields])),
    }


def compile_pair(folder, plan, *, offset=False):
    for name, source in headers(plan).items():
        (folder / name).write_text(source)
    modules = {}
    for symbol, body, ops in kernel_bodies(folder, f"#include <{ENTRY}>\n"):
        stem, suffix = symbol.split("8pipelineILi")
        role = {"_ZN11folded_ring": "K", "_ZN8resident": "S"}[stem] + suffix[0]
        assert role not in modules
        assert ops["ld.global.b8"] == 4 and ops["st.global.b8"] == 1
        if offset:
            assert ops["bar.sync"] == 2
            assert ops["ld.const.b32"] == (0 if role.startswith("S") else 2)
            assert body.count("barrier.sync 3, 256;") == role.startswith("S")
        else:
            assert ops["bar.sync"] == ops["ld.const.b32"] == 1 + role.startswith("S")
        assert body.count("barrier.sync 1, 512;") == 2
        assert body.count("barrier.sync 2, 512;") == 1
        modules[role] = signatures(body, ops)
    assert modules.keys() == EXPECTED.keys()
    return modules


def delta(modules, a):
    diff = Counter(modules["S"+a][2])
    diff.subtract(modules["K"+a][2])
    return tuple(sorted((op, count) for op, count in diff.items() if count))


def audit(folder, plans, *, offset=False):
    data = Trial.payload()
    assert manifest(data) == ORIGINAL
    if offset:
        from gfn_family_column_forty_connected import schedules
        data = schedules(data)
    control = parity.plan()
    assert all(data[name] == text for name, text in headers(control).items())
    setup(folder, data)
    reference = compile_pair(folder, control, offset=offset)
    control_size, trial_size = (2590, 3396) if offset else (2549, 2590)
    assert {role: len(v[2]) for role, v in reference.items()} == {
        "K1": control_size, "K3": control_size, "S1": trial_size, "S3": trial_size}
    counts = {role: Counter() for role in reference}
    changes = {a: Counter() for a in "13"}
    failures = Counter()
    output = sha256()
    for i, plan in enumerate(plans, 1):
        modules = compile_pair(folder, plan, offset=offset)
        for role in sorted(modules):
            details = modules[role]
            sites = len(details[2])
            counts[role][sites] += 1
            if details[:2] != reference[role][:2]:
                failures["flow or memory", role] += 1
            if 100*sites >= 102*len(reference[role][2]):
                failures["size", role] += 1
            output.update(f"{plan.radix} {role} {details}\n".encode())
        for a in "13":
            changes[a][delta(modules, a)] += 1
        if i % 25 == 0:
            print("Plans compiled", i)
    print("PTX site counts", counts)
    print("Combined signature SHA-256", output.hexdigest())
    for a in "13":
        expected = delta(reference, a)
        print("Scalar, matching differences, variants", a, changes[a][expected], len(changes[a]))
        for observed, count in changes[a].items():
            if observed != expected:
                diff = Counter(dict(observed))
                diff.subtract(dict(expected))
                print(count, {op: value for op, value in diff.items() if value})
    assert not failures, failures
    assert all(changes[a][delta(reference, a)] == len(plans) for a in "13")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable endpoint validation")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--boundary", action="store_true", help="check just the two d=512 composites")
    parser.add_argument("--offset", action="store_true", help="compare staged to the 130-round schedule")
    args = parser.parse_args()
    if args.boundary:
        plans = boundary_cases()
    else:
        plans = endpoints()
        assert len(plans) == 124
        second = ordinary.plan()
        plans[second.radix] = second
    arithmetic(list(plans.values()))
    with TemporaryDirectory() as temp:
        audit(Path(temp), list(plans.values()), offset=args.offset)
