"""Certify a continuous delay envelope for the linked paired and chained middle."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate, pairwise
from pathlib import Path

from gfn_discovery_middle_reuse_sass import ROW, _profile
from gfn_family_gauge_sass import SYMBOL
from gfn_family_middle_pairs_waits import CASES, delay_class, forward
from gfn_family_ordinal_t4 import sections
from gfn_skip_counts import instructions


DIGESTS = {
    "base": "1228fda584c2faa538ebe43cae818e9e212ee3dba8caf509f985a45f7916cb21",
    "base_chain": "d732156ab76b0c4eccc66041bacb858d99917035e63ad51c9d707bac72a78558",
    "base_chain_pair": "772407d22b99cbd1cce20c31d142774415589c7322f792eed9df1b34ded070ab",
}
# Include changes of active paths even when the difference has the same slope.
KNOTS = (0, Fraction(41, 5), 9, 10, 11, 13, 14, 16)


def linked_middle(folder):
    """Bind the opcodes and schedule bits to the pinned build's text section."""
    first = (folder / "assembly.txt").read_text()
    second = (folder / "second.txt").read_text()
    body = instructions(first, False, kernel_count=7)[SYMBOL]
    assert body == instructions(second, True, kernel_count=7)[SYMBOL]
    block = first.split("Function : " + SYMBOL)[1].split("Function : ")[0]
    profile = _profile(block)
    section = ".text." + SYMBOL
    images = [sections(file.read_bytes()) for file in folder.glob("*.cubin")]
    binary, = [image[section] for image in images if section in image]
    assert sha256(binary).hexdigest() == profile["hash"] == DIGESTS[folder.name]
    words = ROW.findall(block)
    assert len(words) == len(body) == len(binary) // 16
    controls = [int(high, 16) >> 41 for _, _, _, high in words]
    return list(zip(body, controls, strict=True))[:profile["visits"]]


def suffix_forms(rows):
    """Propagate longest paths backwards from exit, allowing release up to 16."""
    spacing = list(accumulate((ctrl & 15 for _, ctrl in rows), initial=0))
    terms = {(0, 0, 0, 0): 0}
    next_wait = {}
    seen = set()
    for index in reversed(range(len(rows))):
        op, ctrl = rows[index]
        # A sequential edge pays this instruction's encoded spacing. A wait
        # edge goes directly from the producer to the consumer instead.
        terms = {counts: cost + (ctrl & 15) for counts, cost in terms.items()}
        for shift in (5, 8):
            slot = (ctrl >> shift) & 7
            if slot == 7:
                continue
            assert slot < 6 and slot in next_wait
            target, suffix = next_wait[slot]
            kind = delay_class(op, read=shift == 8)
            # Of the edges of one kind ending at the same wait, only the
            # latest producer can bind. All earlier issue times are smaller
            # or equal. A release shorter than the fixed gap cannot bind.
            if (target, kind) in seen:
                continue
            seen.add((target, kind))
            if kind == 3 and spacing[target] - spacing[index] >= 16:
                continue
            for counts, cost in suffix.items():
                extended = list(counts)
                extended[kind] += 1
                key = tuple(extended)
                terms[key] = max(cost, terms.get(key, -1))
        # A slot consumed and reset at one instruction is waited on first.
        for slot in range(6):
            if ctrl & (1 << (11 + slot)):
                next_wait[slot] = (index, terms)
    return terms


def cost(forms, delays):
    root, data, shared, release = delays
    return max(r*root + d*data + s*shared + f*release + fixed
               for (r, d, s, f), fixed in forms.items())


def release_margin(limit):
    """Worst B minus paired cost when global delays have room for the witness."""
    if limit <= Fraction(41, 5):
        return 20
    if limit <= 11:
        return 61 - 5*limit
    if limit <= 13:
        return 39 - 3*limit
    return 13 - limit


def covers(control, trial, start, stop):
    """Prove one control term suffices for this trial over the entire segment."""
    (r, d, s, f), fixed = trial
    # At either endpoint (F,m), meet the required margin at G = 602 - m.
    # Integer numerators keep all comparisons exact at the 41/5 breakpoint.
    endpoints = []
    for limit in (start, stop):
        margin = release_margin(limit)
        endpoints.append((limit.numerator, limit.denominator, margin))
    for (br, bd, bs, bf), base_fixed in control.items():
        deficit = max(0, r-br) + max(0, d-bd)
        if deficit > 1:
            continue
        gap = base_fixed - fixed - 64*max(0, s-bs)
        release = max(0, f-bf)
        if all((gap - deficit*(602-margin) - margin)*den >= release*num
               for num, den, margin in endpoints):
            # The inequality is affine between these endpoints. Smaller G
            # can only help. Larger G reduces the claimed margin at unit
            # slope, at least as fast as this term loses ground.
            return True
    return False


def active(forms, delays):
    """Return the slope tuples attaining the maximum at a witness point."""
    maximum = cost(forms, delays)
    return {counts for counts, fixed in forms.items()
            if fixed + sum(a*x for a, x in zip(counts, delays, strict=True)) == maximum}


def certify(base, paired):
    """Prove the exact minimum for caps (G,G,64,F), G >= 128 and 0 <= F <= 16."""
    for start, stop in pairwise(KNOTS):
        for term in paired.items():
            assert covers(base, term, start, stop), (start, stop, term)
        # A common active term at both endpoints remains active throughout
        # a line segment. These feasible delay choices attain the first branch.
        if start == 0:
            points = [(32, 128, 64, 0)] * 2
        else:
            shared = 64 if stop <= 9 else 40
            points = [(32, 128, shared, limit) for limit in (start, stop)]
        for forms in (base, paired):
            assert active(forms, points[0]) & active(forms, points[1])
        for limit, point in zip((start, stop), points, strict=True):
            assert cost(base, point) - cost(paired, point) == release_margin(limit)

    # The other branch can bind only at G >= 582. At (G,32,8,0) both
    # maximizers already have maximal global-root slope at G = 582.
    for forms, root, offset in ((base, 4, 1993), (paired, 5, 1391)):
        key = (root, 0, 0, 0)
        assert max(k[0] for k in forms) == root
        assert forms[key] == offset and key in active(forms, (582, 32, 8, 0))
    print("Exact minimum B minus paired C on [0,G]^2 x [0,64] x [0,F]")
    print("G >= 128, 0 <= F <= 16: min(602-G, m(F))")
    print("Piecewise linear m at knots", [(str(f), release_margin(f)) for f in KNOTS])
    for point in ((32, 128, 64, 1), (602, 32, 8, 1), (603, 32, 8, 1),
                  (32, 128, 40, 13), (32, 128, 40, 14), (32, 128, 40, 16)):
        print("Witness", point, cost(base, point), cost(paired, point))


def replay(folder):
    assert len(set(CASES)) == 400
    forms = {}
    times = {}
    for arm in DIGESTS:
        rows = linked_middle(folder / arm)
        forms[arm] = suffix_forms(rows)
        times[arm], _ = forward(rows)
        for delays, simulated in zip(CASES, times[arm], strict=True):
            assert cost(forms[arm], delays) == simulated
        print(arm, "forms", len(forms[arm]), "verified grid points", len(CASES))
    assert tuple(map(len, forms.values())) == (665, 584, 612)
    for arm, expected in (("base_chain", (320, 0, 80, -14, 66)),
                          ("base_chain_pair", (400, 0, 0, 4, 92))):
        gap = times["base"] - times[arm]
        stats = tuple(int(value) for value in
                      ((gap > 0).sum(), (gap == 0).sum(), (gap < 0).sum(), gap.min(), gap.max()))
        assert stats == expected
        print(arm, "wins ties losses min and max savings", stats)
    certify(forms["base"], forms["base_chain_pair"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run the certificate with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("built", type=Path)
    replay(parser.parse_args().built)
