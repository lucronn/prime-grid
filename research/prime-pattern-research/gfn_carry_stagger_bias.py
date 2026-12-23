"""Move the rounding bias into the negative octet's raw Montgomery finish."""

from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_carry_mid_audit import FIELDS, K, LIMIT, R
from gfn_five_sources import _replace
from gfn_skip_front_map import COMPILER, LAYOUT


def install(layout):
    """Bias only the eight raw words that feed the negative terminal branch."""
    layout = _replace(layout, """template<bool Negative>
PAIR_INLINE void square8(""", """constexpr S terminal_bias = 1<<29;

template<bool Negative, bool Bias=false>
PAIR_INLINE void square8(""")
    layout = _replace(layout, """        const S z = oriented::finish(value,q);
        return z;""", """        const S z = oriented::finish(value,q);
        // The raw bound is below 3*2^29, so this signed addition fits.
        return z+(Bias ? terminal_bias : 0);""")
    layout = _replace(layout, """PAIR_INLINE S prefix(S* v, S quotient, S q, S nq) {
    S total = 0;
    #pragma unroll
    for (int i=0; i<8; ++i) {
        total = wide_fold(S(U(total)+U(v[i])),nq);""", """template<bool Biased=false>
PAIR_INLINE S prefix(S* v, S quotient, S q, S nq) {
    // The biased octet already folded its first word before the field split.
    constexpr U bias = Biased ? U(terminal_bias) : 0u;
    S total = Biased ? S(U(v[0])-bias) : wide_fold(v[0],nq);
    v[0] = total;
    #pragma unroll
    for (int i=1; i<8; ++i) {
        total = wide_fold(S(U(total)+U(v[i])-bias),nq);""")
    layout = _replace(layout, "    square8<true>(x+8,w,q,nq);",
                      """    square8<true,true>(x+8,w,q,nq);
    x[8] = fold(x[8],nq);""")
    layout = _replace(layout, "    S common = 0, difference = 0;",
                      "    S common, difference;")
    layout = _replace(layout, "prefix(x+8,pair.minus,q,nq)",
                      "prefix<true>(x+8,pair.minus,q,nq)")
    return _replace(layout, """        for (int i=8; i<16; ++i) x[i] = half_fold(x[i],nq);""",
                    """        for (int i=9; i<16; ++i) x[i] = fold(x[i],nq);
        // Each negative result is offset by the bias until the two joins.
        common = -terminal_bias;
        difference = terminal_bias;""")


def bounds(q):
    """Test every bin endpoint of the signed input and the biased raw output."""
    bias = K//2
    plain = 0
    for d in range(-2, 3):
        lo, hi = max(-LIMIT, d*K-bias), min(LIMIT-1, d*K+bias-1)
        plain = max(plain, abs(lo-d*q), abs(hi-d*q))
    weighted = (q*LIMIT+plain*(q//2))//R
    # At most seven terms use a wrapped factor. All partial sums obey this cap.
    total = max(8*plain**2, plain**2+7*plain*weighted)
    assert max(2*plain, 2*weighted) < LIMIT
    assert total+LIMIT*q < 1 << 63 and q*(2-q) % R == 1
    raw = (total+LIMIT*q)//R
    assert raw+bias < LIMIT and raw+plain < LIMIT
    assert max(3*plain, 2*weighted) < LIMIT
    for d in range(-1, 2):
        lo, hi = max(-raw, d*K-bias), min(raw, d*K+bias-1)
        assert lo <= hi
        for word in (lo, hi):
            shifted = word+bias
            assert shifted//K == (4*word+LIMIT)//R == d
            assert shifted-q*d-bias == word-q*d
    return raw, raw+bias, raw+plain


def overflow():
    """First stripe, start two. Reach the unsafe positive tie at depth three."""
    from gfn_skip_middle_cut import root

    q = 1_085_276_161
    order = 1 << 19
    generator = root(q, order)

    def times(value, degree):
        w = (pow(generator, order//degree, q)+q//2) % q-q//2
        t = (w*R+q//2)//q
        return value*w-q*((value*t+LIMIT)//R)

    # Registers 0, 4, 8 and 12 hold 527612781, 398, 512 and 0.
    x = 527_612_781+times(512, 8)+times(398, 16)
    assert x == 3*K//2
    exact = x-q*((x+K//2)//K)
    wrapped = x-q*((x+K//2-R)//K)-R
    assert (exact, wrapped) == (-559_939_586, -513_802_238)
    print("Depth three input, true and wrapped folds", x, exact, wrapped)


def host(point):
    from gfn_carry_stagger import sources

    data = sources("stagger", point)
    data[LAYOUT] = install(data[LAYOUT])
    assert data == sources("combined", point)
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        for name, content in data.items():
            (folder/name).write_text(content)
        binary = folder/"bias"
        run([*COMPILER, "-I", folder, Path(__file__).with_suffix(".cpp"), "-o", binary],
            check=True, timeout=30)
        print("Shift", point, flush=True)
        run([binary], check=True, timeout=30)


def profile(folder):
    from gfn_carry_mid_cost import audit, kernels, middle, opcode

    counts = audit(folder)
    code, = [body for name, body, _ in kernels(folder) if "6middle" in name]
    visits, repeats = middle(code)
    scale = Counter()
    for pc, copies in visits.items():
        if opcode(code[pc]) == "IMAD.WIDE":
            multiplier = code[pc].split(", ")[2]
            scale[multiplier if multiplier.startswith("0x") else "register"] += copies*repeats
    assert sum(scale.values()) == counts["middle"]["count", "IMAD.WIDE"]
    return counts, scale


def native(root):
    """Isolate the bias on both schedules, matching the two returned builds."""
    for old, new in (("both", "bias"), ("stagger", "combined")):
        checks = []
        for tree, point in (("pilot", "one"), ("replica", "four")):
            a, b = (root/tree/f"{arm}_{point}" for arm in (old, new))
            assert install((a/LAYOUT).read_text()) == (b/LAYOUT).read_text()
            checks.append((profile(a), profile(b)))
        assert checks[0] == checks[1]
        (before, old_scale), (after, scale) = checks[0]
        assert all(before[key] == after[key] for key in ("carry", "forward", "inverse"))
        change = after["middle"].copy()
        change.subtract(before["middle"])
        scale.subtract(old_scale)
        assert scale["register"] == 0
        print(old, new, "visits, distances, waits", change["visits"], change["distance"], change["wait"])
        for key in ("IMAD.HI", "IMAD", "SHF.R.S32.HI", "IADD3", "IMAD.WIDE"):
            print(key, change["count", key])
        print("Changed wide counts by multiplier", {k: n for k, n in scale.items() if n})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable signed range checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, help="compare pilot and replica binaries")
    args = parser.parse_args()
    if args.native:
        native(args.native)
    else:
        maxima = tuple(map(max, zip(*(bounds(1+(k << 19)) for k in FIELDS), strict=True)))
        assert maxima == (1_245_826_610, 1_782_697_522, 1_842_466_356)
        print("Absolute caps on raw, shifted and prefix input", *maxima)
        overflow()
        for shift in ("one", "four"):
            host(shift)
