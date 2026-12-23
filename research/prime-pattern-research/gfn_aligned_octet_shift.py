"""Use power-of-two fold divisors and verify the physical octet transposes."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_axes import POOL, fixed_grid
from gfn_aligned_octet_carry import FIXED, R, choose, ranges
from gfn_aligned_octet_supply import N, axes, fields
from gfn_aligned_octet_transform import (EXTRA, RUNTIME, WARP, arithmetic, counts, layout,
                                         rounded, shorter, variable_floor)
from gfn_five_sources import _replace
from gfn_floor_masks import verify_pairing
from gfn_warp_floor import octet, vector


LIMIT = 1 << 31
HALF = F(1, 2)
QUARTER = F(1, 4)


def fold_bits(q):
    return (13*q // 8).bit_length() - 1


def reduced_axes():
    left, right, _ = fixed_grid()
    return tuple([(v, tuple(POOL[j] for j in indices)) for v, indices, *_ in axis]
                 for axis in (left, right))


def range_checks():
    endpoints = unrestricted = changed = 0
    peak = (0, 0)
    for q in fields():
        bits = fold_bits(q)
        k = 1 << bits
        assert 13*q < 16*k <= 26*q
        strong = 5*q >= R
        r = F(5, 4) if strong else F(13, 8)
        if strong:
            assert bits == 30 and 7*q < 2*R
        # Exact integer envelope, clipped at signed-word boundaries.
        high = int((r+1)*q)
        low, high = max(-high, -LIMIT), min(high, LIMIT-1)
        for d in range(low >> bits, (high >> bits)+1):
            for x in (max(low, d*k), min(high, (d+1)*k-1)):
                u = x - (x >> bits)*q
                assert (1-r)*q <= u <= r*q
                endpoints += 1
        unrestricted += (LIMIT-1) - ((LIMIT-1) >> bits)*q > r*q
        changed += k-1 > F(3, 2)*q and k-1 < high
        # Two consecutive initial cheap levels, then ordinary/cheap pairs.
        assert F(3, 2) <= r+QUARTER
        assert (r+HALF)*q < LIMIT and 2*r-3*QUARTER < r+1
        assert (2*r-3*QUARTER)*q < LIMIT and r+QUARTER < 2

        # Include weighted factors and check every partial sum by magnitude.
        c = max(HALF, r-3*QUARTER)
        weighted = HALF + c*q/(2*R)
        assert 2*c*q < LIMIT
        raw = HALF
        for index in range(8):
            total = sum((1 if i == j else 2)*c*(weighted if wrap else c)
                        for i, j, wrap in octet.terms(index))
            assert total*q*q < 1 << 63
            raw = max(raw, HALF+total*q/R)
        pair = raw+max(HALF, raw-1)
        assert raw*q < LIMIT and pair*q < LIMIT and pair < r+1
        assert pair < (F(23, 14) if strong else F(49, 20))
        peak = max(peak, (pair, q))
    assert unrestricted and changed
    # In the last column exchange both selected registers have parity h.
    for h in (0, 1):
        for j in range(8):
            assert (2*j+h)//8 != (2*(j ^ 4)+h)//8
    print("Field shifts and endpoints", Counter(map(fold_bits, fields())), endpoints)
    print("Unrestricted failures, wider terminals, peak sibling sum and q",
          unrestricted, changed, float(peak[0]), peak[1])
    print("Pairing checks, including final register parity variants", verify_pairing()+16)


def source(dynamic):
    if not dynamic:
        return shorter(layout(forward=True, inverse=True))
    code = _replace(variable_floor(), "U(oriented::high(a,k))", "U(a>>k)")
    return _replace(code, "out[0] = {S(q),S(((W(1)<<32)+q/2)/q)};", """
    S shift = 0;
    for (W x=13*W(q)/8; x>1; x>>=1) ++shift;
    out[0] = {S(q),shift};""")


HOST = r"""
int main() {
    using namespace pair_transform;
    verify_vector<256,16>();
    verify_vector<16,1>();
    verify_vector<1,16>();
    verify_vector<16,256>();
    std::vector<Bank> bank(1);
    std::vector<U> data(size), original(size), geometric(size);
    std::mt19937 rng(2026122194);
    for (U q : std::vector<U>ACTIVE) {
        Bank* w = bank.data();
        detail::make_roots(w,q);
        assert(w->first[0].value==S(q));
        CHECK_SHIFT
        const W ratio = 17;
        W term = 1;
        for (int i=0; i<size; ++i) {
            geometric[i] = U(term);
            term = term*ratio%q;
        }
        const W power = term;
        const int positions[] = {0,17,size-1};
        const W delta[] = {3,11,29};
        data = geometric;
        for (int j=0; j<3; ++j) {
            const int p = positions[j];
            data[p] = U((data[p]+delta[j])%q);
        }
        for (U& item : data) if (rng()&1) item -= q;
        original = data;
        replay(data.data(),w);
        const W scale = W(length)*dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q)%q;
        int bad_scale = 0;
        for (int i=0; i<size; ++i) {
            oriented::I coefficient = (oriented::I(i+1)-oriented::I(size-i-1)*power%q+q)%q;
            coefficient = coefficient*geometric[i]%q;
            for (int j=0; j<3; ++j) {
                const int at = i-positions[j];
                const auto value = oriented::I(2*delta[j]*geometric[(at+size)%size]);
                coefficient += at<0 ? -value : value;
                for (int m=0; m<3; ++m) {
                    const int index = positions[j]+positions[m];
                    if (index%size == i) {
                        const auto v = oriented::I(delta[j]*delta[m]);
                        coefficient += index<size ? v : -v;
                    }
                }
            }
            const W expected = W((coefficient%q+q)%q)*scale%q;
            const S out = S(data[i]);
            assert(-S(q)<=out && out<=S(q));
            assert(W((oriented::I(out)+q)%q)==expected);
            bad_scale += expected != 4*expected%q;
        }
        assert(bad_scale>0);
        w->tail[deep+7] = w->tail[deep+6];
        replay(original.data(),w);
        int damaged = 0;
        for (int i=0; i<size; ++i)
            damaged += (oriented::I(S(data[i]))-S(original[i]))%q != 0;
        assert(damaged>0);
        std::cout << "q, outputs, bad scale, bad root " << q << " " << size << " "
                  << bad_scale << " " << damaged << std::endl;
    }
}
"""


def replay(folder, dynamic, group):
    host = vector.host_source(octet.host_source()).split("#ifdef DITHER_COMBINED")[0]
    checks = ""
    if dynamic:
        checks = """const W k = W(1)<<w->first[0].quotient;
        assert(13*W(q)<16*k && 8*k<=13*W(q));"""
        lines = []
        for line in host.splitlines():
            if any(name in line for name in ("detail::run<", "detail::terminal(", "detail::column_run<")):
                line = _replace(line, ",q,w,", ",q,w->first[0].quotient,w,")
            lines.append(line)
        host = "\n".join(lines)
    panel = "{" + ",".join(map(str, group)) + "}"
    body = _replace(_replace(HOST, "ACTIVE", panel), "CHECK_SHIFT", checks)
    (folder / rounded.LAYOUT).write_text(source(dynamic))
    src = folder / "shift.cpp"
    src.write_text(host + body)
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder, "-I", rounded.ROOT,
         src, "-o", folder / "shift"], check=True, timeout=30)
    run([folder / "shift"], check=True, timeout=30)


def study(folder):
    range_checks()
    left, right = reduced_axes()
    narrow = {p for _, group in left+right for p in group} | set(FIXED)
    wide = {p for axis in axes() for _, group in axis for p in group} | set(FIXED)
    print("Narrow and wide shift counts", *(Counter(map(fold_bits, pool)) for pool in (narrow, wide)))
    assert set(map(fold_bits, narrow)) == {30} and set(map(fold_bits, wide)) == {29, 30}
    ranges(reduced_axes)
    choose(reduced_axes)
    (folder / "cuda_runtime.h").write_text(RUNTIME+WARP+EXTRA)
    (folder / rounded.ARITHMETIC).write_text(arithmetic(tuple(sorted(narrow, reverse=True))[:11]))
    previous = counts(folder, variable_floor())
    constant = counts(folder, source(False))
    dynamic = counts(folder, source(True))
    for phase in constant:
        fixed, new, old = constant[phase], dynamic[phase], previous[phase]
        print("Phase, fixed, dynamic, added vs high, removed vs high", phase, sum(fixed.values()),
              sum(new.values()), dict(new-old), dict(old-new))
        assert sum(fixed.values()) == sum(new.values()) == sum(old.values())
        assert fixed["mul.hi.s32"] == new["mul.hi.s32"] < old["mul.hi.s32"]
        assert fixed["bar.sync"] == new["bar.sync"] == old["bar.sync"]
    print("Recovered shift count per step",
          sum(previous[key]["mul.hi.s32"]-dynamic[key]["mul.hi.s32"] for key in previous)*11*(N//16))
    replay(folder, False, (max(narrow), min(narrow)))
    replay(folder, True, (min(wide), min(fields())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable range checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
