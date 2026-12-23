"""Cross-check old and centered signed aliases without relaxing the exact grid test."""

from pathlib import Path

from gfn_five_sources import _replace
import gfn_skip_both_join as joined


SETUP = r"""
    std::vector<U> legacy(fields*length);
    std::vector<std::int8_t> change(length), correction(length);
    std::vector<std::uint8_t> prior_bits(length);
    int changed_inverse = 0, changed_lift = 0;
"""

PREPARE = r"""
        emit(legacy,prior_bits,true);
        {
            std::vector<U> current(length);
            for (int j=0; j<fields; ++j) {
                auto row = inverse.data()+j*length;
                std::copy_n(work.data()+j*length,length,current.data());
                reference::centered_inverse(current.data(),roots+j);
                const std::int64_t q = scale_oracle::primes[j];
                for (int i=0; i<length; ++i) {
                    int diff = aliases::difference(row[i],current[i],q,3*q/4);
                    changed_inverse += diff!=0;
                    if (j<6) change[i] += diff;
                    row[i] = current[i];
                }
            }
        }
        emit(expected,bits,false);
        assert(bits==prior_bits && changed_inverse>0 && changed_lift>0);
        int before = aliases::compare(legacy,expected,true);
        std::cout << "Inverse aliases " << changed_inverse << ", changed lifts " << changed_lift
                  << ", emission aliases " << before << std::endl;
"""

CORRECTION = r"""
                if (old) {
                    assert(std::abs(h)<=14);
                    correction[i] = std::int8_t(h);
                } else {
                    assert(h-correction[i]==-A*change[i]);
                    if (k>=0) changed_lift += change[i]!=0;
                }
"""


def harness(folder):
    original = Path(joined.__file__).with_suffix(".cpp").read_text()
    header = Path(__file__).with_suffix(".h")
    (folder/header.name).write_text(header.read_text())
    source = _replace(original, '#include "gfn_skip_scale_oracle.h"',
                      '#include "gfn_skip_scale_oracle.h"\n#include <gfn_carry_mid_join.h>')
    source = _replace(source, "    {\n        auto inverse = work;", SETUP+"    {\n        auto inverse = work;")
    start = source.index("        Residues prior{};")
    stop = source.index("        scale_oracle::verify(", start)
    insert = "                if (k>=0) dc::emit_at"
    loop = _replace(source[start:stop], insert, CORRECTION+insert)
    signature = "        auto emit = [&](std::vector<U>& expected, std::vector<uint8_t>& bits, bool old) {\n"
    source = source[:start]+signature+loop+"        };\n"+PREPARE+source[stop:]
    source = _replace(source, "    std::vector<U> scratch(",
                      """    for (int j=0; j<fields; ++j) reference::columns<false>(legacy.data()+j*length,roots+j);
    int after = aliases::compare(legacy,expected,false);
    std::cout << "Forward aliases " << after << std::endl;
    std::vector<U> scratch(""")
    return _replace(source, "    assert(work==expected);",
                    """    assert(work==expected);
    assert(aliases::compare(legacy,work,false)==after);""")
