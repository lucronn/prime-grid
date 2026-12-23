"""Three corrected and two aligned field planes for square and twice-square radices."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from math import gcd, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_discovery_rotated_carry as carry
import gfn_discovery_rotated_emit as emit
import gfn_discovery_rotated_recover as recovery
from gfn_discovery_parity_kernel import kernel
from gfn_discovery_rotated_joint_bounds import bounds as joint_bounds
from gfn_discovery_rotated_transform import cases
from gfn_discovery_rotated_wings import weights
from gfn_family_square_screen import N, first, geometry, parts, screen
from gfn_family_square_supply import HIGH, LOW, RATIO, T, VARIABLE, rotation
from gfn_five_sources import _replace
from gfn_fourth_link import panels, port_data
from gfn_fourth_port import dense, rounded
from gfn_skip_layers import arithmetic


def fields(row):
    return rotation(row.p, row.q) + (row.p, row.q)


def cover(rows, columns, live):
    """Cover all actual field and valuation classes while retaining both extremes."""
    samples = {}
    shifts = defaultdict(int)
    for j, y in enumerate(columns):
        shifts[parts(y)[0]] |= 1 << j
    seen = set()
    for row, mask in zip(rows, live, strict=True):
        if not mask:
            continue
        v = fields(row)
        if v not in seen:
            sample = row.key*columns[first(mask)]
            p = emit.plan(sample, v)
            assert p.s == prod(v) and p.t == T and p.s*T >= RATIO*sample**2
            assert all((q-1) % (2*N) for q in v[:3])
            assert gcd(p.s, sample) == row.p*row.q
            assert all(q > parts(row.m)[1] for q in v)
            seen.add(v)
        s = parts(row.key)[0]
        for extra, subset in shifts.items():
            group = mask & subset
            if group:
                for j in (first(group), group.bit_length()-1):
                    radix = columns[j]*row.key
                    samples[radix] = (v, s+extra)
    assert len(seen) == 1549
    assert max(parts(y)[1] for y in columns) < min(VARIABLE)
    selected = {min(samples): samples[min(samples)], max(samples): samples[max(samples)]}
    tags = set()
    for radix, (v, s) in sorted(samples.items()):
        items = {("shift", s), ("rotation", v[:3]), ("aligned", v[3]), ("aligned", v[4])}
        if not items <= tags:
            selected[radix] = (v, s)
            tags |= items
    assert {x for k, x in tags if k == "aligned"} == set(VARIABLE)
    assert {x for k, x in tags if k == "shift"} == set(range(1, 33))
    print("Field lists, short fixtures, rotation triples", len(seen), len(selected),
          sum(k == "rotation" for k, x in tags))
    plans = []
    for radix, (v, s) in selected.items():
        assert LOW <= radix <= HIGH and parts(radix)[0] == s
        p = emit.plan(radix, v)
        assert [q for q in v if radix % q] == list(v[:3])
        assert all(pow(radix, N, q) != q-1 for q in v)
        plans.append(p)
    assert parts(plans[0].radix)[0] % 2 == 0 and parts(plans[1].radix)[0] % 2 == 1
    return plans


def short(plans):
    words = carry.ranges()
    for q in VARIABLE[:5]:
        joint_bounds(q)
    stats = Counter()
    rng = Random(20261223673)
    for p in plans:
        carry.replay(p.radix, rng, words, stats, plan=p)
    assert stats["connected squares"] == 16*len(plans)
    assert stats["checkpoint pairs"] == 18*len(plans)
    assert stats["bad root"] == stats["bad inclusive"] == stats["filtered planes"]
    assert stats["filtered planes"] == 3*stats["connected squares"]
    assert stats["ordinary planes"] == 8*stats["connected squares"]
    print("Short replay", dict(stats))
    ends = plans[:2]
    emit.check(ends)
    rejected = 0
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"carry"
        recovery.compile_driver(ends, binary)
        for index, p in enumerate(ends):
            v = tuple(q for q, *_ in p.fields[:5])
            for pair in ((1, 3), (3, 1)):
                rejected += recovery.replay(binary, index, p, pair, rng, recovery.signed_limits(v))
    assert rejected == 8
    print("Connected emitted squares and rejected parity/wrap faults", 8, rejected)


def specialize(template, p):
    """Rebuild both wing and octet tables and all three pieces of the plan."""
    data = template.copy()
    header = data[rounded.LAYOUT]
    primes = tuple(q for q, *_ in p.fields)
    rotated = primes[:3]
    assert all(q in carry.VARIABLE and p.radix % q for q in rotated)
    assert all(not p.radix % q for q in primes[3:5]) and primes[5:] == carry.FIXED
    # The two aligned fields can straddle corrected fields in size.
    rule = "("+" || ".join(f"q=={q}" for q in rotated)+")"
    header = _replace(header, f"constexpr S last_variable = {max(carry.VARIABLE)};\n", "")
    assert header.count("S(q)<=last_variable") == 2
    header = header.replace("S(q)<=last_variable", rule)
    header = _replace(header, "q<=last_variable", rule)
    assert "last_variable" not in header
    wing_cases = []
    root_cases = []
    for q in rotated:
        base, step = weights(q, p.radix)
        wing_cases.append(f"    case {q}u: wings_base = {base}u; wings_step = {step}u; break;")
        root_cases.append(f"        case {q}u: octet_weight = {pow(p.radix,-8,q)}u; break;")
    for marker, replacements in (("U wings_base = 1", wing_cases), ("U octet_weight = 1", root_cases)):
        at = header.index("    switch (q) {\n", header.index(marker))+len("    switch (q) {\n")
        end = header.index("    }", at)
        assert header[at:end].count("case ") == 5
        header = header[:at]+"\n".join(replacements)+"\n"+header[end:]
    data[rounded.LAYOUT] = header
    data[rounded.ARITHMETIC] = arithmetic(primes)
    data[kernel.PLAN] = "".join(emit.parameters(p, a) for a in (1, 3))
    body = emit.carry().replace("namespace short_carry", "namespace direct")
    assert data[kernel.CARRY] == _replace(body, emit.PLAN, kernel.PLAN)
    return data


def full(plans):
    template = port_data(panels()["public"], False)
    for p in plans[:2]:
        print("Radix, fields", p.radix, tuple(q for q, *_ in p.fields), flush=True)
        data = specialize(template, p)
        with TemporaryDirectory() as tmp:
            dense(Path(tmp), p.radix, data, field_cases=cases((p.radix,), plan=p),
                  rotated_test="(q==primes[0] || q==primes[1] || q==primes[2])")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    parser = ArgumentParser()
    parser.add_argument("--dense", action="store_true")
    args = parser.parse_args()
    rows, columns = geometry()
    plans = cover(rows, columns, screen(rows, columns))
    short(plans)
    if args.dense:
        full(plans)
