"""Physical-length signed octets with the parity grid's field scales and final fold."""

from collections import Counter
from math import prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_discovery_parity_check import CELLS, Plan, field_bounds
from gfn_discovery_parity_grid import N, PRIMES
from gfn_five_sources import _replace
from gfn_skip_layers import HOST, arithmetic, layout, padded_host, rounded


LOWEST = 482742300438604755457103995239914241366712910426


def parity_layout():
    # Round the quotient by 2^30 without adding 2^29 to a near-limit signed sum.
    return _replace(layout(), "Last ? oriented::reduce(sum,q)",
                    "Last ? S(U(sum)+U(((sum>>29)+1)>>1)*U(nq))")


def panel():
    pool, fixed, words = field_bounds()
    assert tuple(fixed+pool[::-1]) == PRIMES
    selected = [q for q in pool if LOWEST % q == 0]
    assert len(selected) == 5 and 602*prod(selected) == LOWEST
    stats = Counter()
    primary = Plan(selected, fixed, 602, stats)
    extra = Plan([pool[i] for i in CELLS[448]], fixed, 448, stats)
    fields = primary.fields+[next(item for item in extra.fields if item[0] == min(pool))]
    assert len({q for q, *_ in fields}) == 12 and stats["omitted nonsquare"]
    result = []
    for q, denominator, target, scale in fields:
        expected = target*pow(denominator, -1, q) % q
        assert (scale**2*(N//8)-expected*(1 << 32)) % q == 0
        result.append((q, scale, expected, words[q]))
    return result


def host_source(records):
    host = padded_host(True, row=True).split("#ifdef DITHER_COMBINED")[0]
    table = ",\n".join("{" + ",".join(map(str, entry)) + "}" for entry in records)
    body = _replace(HOST, "for (U q : std::vector<U>ACTIVE) {", """
    const U plans[][4] = {""" + table + """};
    for (const auto& plan : plans) {
        const U q = plan[0];
        const W sigma = plan[1], scale = plan[2];
        const W inv = dither_ntt::detail::power(U(sigma),q-2,q);""")
    body = _replace(body, "CHECK_SHIFT", "assert(w->first[0].quotient == -S(q));")
    body = _replace(body, "const W delta[] = {3,11,29};", """
        const W delta[] = {(q-inv+q-geometric[0])%q, (inv+q-geometric[17])%q, 29};""")
    body = _replace(body, "for (U& item : data) if (rng()&1) item -= q;", """
        for (U& item : data) {
            item = U(item*sigma%q);
            if (item && (rng()&1)) item -= q;
        }
        assert((data[0]==q-1 || S(data[0])==-1) && (data[17]==1 || S(data[17])==1-S(q)));
        data[0] = q-1;
        data[17] = 1u-q;""")
    body = _replace(body, "const W scale = W(length)*dither_ntt::detail::power(U((W(1)<<32)%q),q-2,q)%q;",
                    "int64_t peak = 0;")
    body = _replace(body, "coefficient += at<0 ? -value : value;",
                    "coefficient += (at<0 ? -value : value)%int64_t(q);")
    body = _replace(body, "coefficient += index<size ? v : -v;",
                    "coefficient += (index<size ? v : -v)%int64_t(q);")
    body = _replace(body, "assert(-S(q)<=out && out<=S(q));", """
            peak = std::max(peak, std::abs(int64_t(out)));
            assert(peak <= int64_t(plan[3]));""")
    body = _replace(body, "assert(bad_scale>0);", """
        assert(bad_scale>0);
        std::cout << "peak and bound " << peak << " " << plan[3] << " ";""")
    return "#include <algorithm>\n#include <cassert>\n#include <cstdlib>\n"+host+body


def replay(folder):
    records = panel()
    (folder/rounded.ARITHMETIC).write_text(arithmetic([entry[0] for entry in records[:11]]))
    (folder/rounded.LAYOUT).write_text(parity_layout())
    source = folder/"parity.cpp"
    source.write_text(host_source(records))
    binary = folder/"parity"
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", rounded.ROOT, source, "-o", binary], check=True, timeout=90)
    run([binary], check=True, timeout=180)
    print("Physical signed coefficients checked", N*len(records))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable transform checks")
    with TemporaryDirectory() as tmp:
        replay(Path(tmp))
