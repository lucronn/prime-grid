"""Check the double-even carry in the full-length skipped GFN schedule."""

from argparse import ArgumentParser
from collections import Counter
from functools import partial
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import gfn_discovery_parity_kernel as parity
from gfn_discovery_centered_pair import variant
from gfn_discovery_even_pair import carry, even_plan
from gfn_discovery_middle_reuse_chain import checked_chain
from gfn_discovery_parity_bridge import Bridge
from gfn_discovery_parity_chain import compile_staged, stage
from gfn_discovery_parity_check import Plan
from gfn_discovery_parity_dense import constants
from gfn_discovery_parity_grid import PRIMES, VARIABLE, axis, select
from gfn_discovery_parity_schedule import controls, schedule
from gfn_dither_device import initializer
from gfn_five_sources import _replace


def payload(p):
    data = variant(parity.sources(p), "skipped")
    data[parity.kernel.CARRY] = carry()
    return data


def one_payload(original, bits):
    from gfn_discovery_even_one import carry as one_carry, one_plan, parameters

    # Generate the common transform from the same field order. The old
    # two-dot parameters cannot represent the longer fixed cofactors.
    p = one_plan(original, bits=bits)
    data = variant(parity.sources(original), "skipped")
    data[parity.kernel.CARRY] = one_carry(bits=bits)
    data[parity.kernel.PLAN] = "".join(parameters(p, a) for a in (1, 3))
    return p, data


def check_source(bits=None):
    """Change the old tag fault to a harmless alias and inject a real parity fault."""
    source = checked_chain()
    source = _replace(source, "<=13 && std::abs(y.h)<=10800829", "<=25 && std::abs(y.h)<=10801059")
    source = _replace(source, "const auto current = recover(i);", """const auto current = recover(i);
        const int expected = (i&1) && (bits[i/2]^bits[i/2+length/2]);
        assert(current.beta==expected);""")
    start = source.index("            // Move one transmitted word")
    end = source.index("            const auto bit = direct::emit", start)
    source = source[:start]+"""            const int prev = (i+length-1)%length;
            const auto prior = recover((prev+length-1)%length);
            const S h = direct::project<1>(previous,prior.sent,draws[prev]).h;
            U words[fields];
            S& w = previous.sent[0];
            const S old = w;
            w += w<0 ? plan.q[5] : -plan.q[5];
            assert((I(w)-old)%plan.q[5]==0 && ((w^old)&1));
            auto alias = direct::project<1>(current,previous.sent,draws[i]);
            assert(alias.h==y.h);
            const auto alias_bit = direct::emit<1>(alias,i ? h : -h,words,1);
            assert(alias_bit==(ref::first_digit(i)&1));
            for (int j=0; j<fields; ++j)
                assert((ref::first_digit(i)*ref::scale[j]-S(words[j]))%ref::prime[j]==0);

            w = old;
            auto damaged_input = current;
            damaged_input.beta ^= 1;
            auto wrong = direct::project<1>(damaged_input,previous.sent,draws[i]);
            assert(std::abs(y.terms[6]-wrong.terms[6])==1);
"""+source[end:]
    source = _replace(source, "rejected congruent transfers", "preserved aliases / rejected bit faults")
    if bits is not None:
        start = source.index("        const I top = ")
        end = source.index("        if (i==0 ||", start)
        source = source[:start]+f"""        constexpr I modulus = 1L << {bits};
        I full = 0;
        for (int j=0; j<6; ++j) full += I(plan.hi.weight[j])*y.terms[j];
        const I alpha = y.terms[6];
        assert(std::abs(alpha)<modulus && std::abs(y.h)<=10801059);
        assert((alpha-full-modulus*expected)%(2*modulus)==0);
        misses += (alpha&1)!=expected;
"""+source[end:]
        source = _replace(source, "wrong.terms[6])==1", "wrong.terms[6])==modulus")
        source = _replace(source, "misses>=634195", "misses>0")
        source = _replace(source, "Nearest-only misses", "Wrong alpha parity")
    return source


def check_bridges(convert):
    """Round-trip the first distinct geometry cell at each multiplier."""
    columns = axis()
    rng = Random(20261222093)
    stats = Counter()
    seen = set()
    for row in select(columns):
        if row.d in seen:
            continue
        seen.add(row.d)
        index = (row.unique & -row.unique).bit_length()-1
        group = [VARIABLE[i] for i in columns[index][1]+row.pair]
        p = convert(Plan(group, list(PRIMES[:6]), row.d, stats))
        Bridge(p).check(rng, stats)
    assert len(seen) == 61 and stats["imports"] == 36*61 and stats["redraws"] == 64*61
    assert stats["bad wrap"] and stats["missing quotient bit"] and stats["changed redraw"]
    print("Even multipliers and checkpoint checks", len(seen), dict(stats))


def replay(folder, bits=None):
    if bits is None:
        check_bridges(even_plan)
        p = even_plan(parity.plan())
        data = payload(p)
    else:
        from gfn_discovery_even_one import one_plan

        check_bridges(partial(one_plan, bits=bits))
        p, data = one_payload(parity.plan(), bits)
    controls(p)
    stage(folder, data)
    # stage() uses the original fixture for its small-ring controls. Regenerate
    # every scale-dependent input and the independent checkpoint decoder.
    (folder/"parity_constants.hpp").write_text(constants(p))
    (folder/"parity_schedule.h").write_text(schedule(p))
    restart = "gfn_discovery_parity_restart.h"
    text = (parity.ROOT/restart).read_text()
    start = text.index("constexpr I scales[] = ")
    stop = text.index(";", start)
    scales = initializer(scale for *_, scale in p.fields)
    (folder/restart).write_text(text[:start]+"constexpr I scales[] = "+scales+text[stop:])
    source = folder/"double_even.cpp"
    source.write_text(check_source(bits))
    compile_staged(folder, source=source)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable trajectory and compiler assertions")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--bits", type=int, choices=(15, 16), help="Use the single-dot projection")
    args = cli.parse_args()
    with TemporaryDirectory() as tmp:
        replay(Path(tmp), args.bits)
