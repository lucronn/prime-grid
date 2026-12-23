"""Replay the exact two-dispatch boundary exchange on CPU at real lane count."""

from pathlib import Path
import re

import prime_norm_window_reciprocal_unitcolumn as column


TRACK = r"""
// Check each transfer before allowing the next operation on that word.
struct Tracked {
    uint data = 0;
    mutable uint visits = 0;
    void operator=(uint value) {
        assert(visits == 0);
        data = value;
        ++visits;
    }
    operator uint() const {
        assert(visits == 1);
        ++visits;
        return data;
    }
};
"""


COMPARE = r"""
    assert(!failed);
    constexpr uint groups = width/(2*UNIT_STRIP);
    constexpr uint recordWords = 1024*111;
    std::vector<Tracked> records(groups*recordWords);
    auto expected = result;
    std::fill(result.begin(), result.end(), INT64_MAX);
    std::fill_n(inverseVisits, width, 0);
    for (auto& correction : edge) correction = long4(777);
    for (uint g = groups; g-- > 0; ) {
        dispatch([&](uint tid) {
            return unitLead(planes[0].data(), planes[1].data(), planes[2].data(), table.data(),
                            result.data(), &failed, args, u, edge, nullptr, nullptr, nullptr,
                            records.data(), g, tid);
        });
    }
    for (uint i = 0; i < records.size(); ++i)
        assert(records[i].visits == uint(i%1024 < 1014));
    for (uint i = 0; i < n; ++i) {
        uint b = (i/4)%width;
        bool owned = b/UNIT_STRIP%2 && b%UNIT_STRIP >= 13;
        assert(result[i] == (owned ? expected[i] : INT64_MAX));
    }
    for (uint b = 0; b < width; ++b)
        assert(inverseVisits[b] == 3*(b/UNIT_STRIP%2));
    for (uint g = 0; g < groups; ++g) {
        dispatch([&](uint tid) {
            return unitFollow(planes[0].data(), planes[1].data(), planes[2].data(), table.data(),
                              result.data(), &failed, args, u, edge, nullptr, nullptr, nullptr,
                              records.data(), g, tid);
        });
    }
    assert(!failed && result == expected);
    for (uint i = 0; i < records.size(); ++i)
        assert(records[i].visits == 2*uint(i%1024 < 1014));
    for (uint count : inverseVisits) assert(count == 3);
    printf("matched %u digits, %u single-write single-read words, %u inverse columns\n",
           n, groups*1014*111, 3*width);
    if (mode == RandomResidues) return;
    if (mode == ZeroPrefix || mode == NegativePrefix) {
        // Column 76 is local index 12. Both inputs give the same four
        // raw blocks over this entire strip. The pending shift differs.
        assert(result[4*76] == (mode == ZeroPrefix ? -1 : 0));
        printf("sparse prefix %d, digit 76 %ld\n", mode == ZeroPrefix ? 0 : -1, result[4*76]);
    }
"""


STRESS = r"""
    if (mode == RandomResidues) {
        // Every CRT triple denotes a valid centered coefficient, though
        // the whole row need not be the square of an integer.
        std::mt19937_64 rng(seed);
        for (uint i = 0; i < 2*n-1; ++i)
            for (uint j = 0; j < 3; ++j) planes[j][i] = rng()%moduli[j];
    } else if (mode == ZeroPrefix || mode == NegativePrefix) {
        const long theta = 32*((63l<<24)+7);
        std::fill(input.row.begin(), input.row.end(), 0);
        input.row[0] = 1;
        input.row[31] = mode == ZeroPrefix ? 0 : -1;
        input.row[32] = 7*B/8;
        input.row[75] = theta/10;
        input.row[106] = -input.row[31]*input.row[75];
        input.taps = {5, 0, 0, 0, 0, 0, 0, 0, 718048409977ull};
        std::fill(input.table.begin(), input.table.end(), 0);
        for (uint i = 0; i < input.table.size(); i += 34)
            input.table[i+32] = input.table[i+33] = 3;
        Wide square[213]{};
        for (uint i = 0; i <= 106; ++i)
            for (uint j = 0; j <= 106; ++j)
                square[i+j] += Wide(input.row[i])*input.row[j];
        for (uint j = 0; j < 3; ++j) {
            std::fill(planes[j].begin(), planes[j].end(), 0);
            for (uint i = 0; i <= 212; ++i) {
                Wide reduced = (square[i]%moduli[j]+moduli[j])*scales[j];
                planes[j][i] = uint(reduced%moduli[j]);
            }
        }
    }
"""


PACKING = r"""
    const long bounds[] = {-32768, -1, 0, B-1, B, 2*B-1, 2*B, 2*B+32765};
    for (uint index = 0; index < 13; ++index) {
        for (uint k = 0; k < 8; ++k) {
            std::vector<Tracked> record(111*1024);
            Roll state{};
            long4 sample;
            for (uint j = 0; j < 4; ++j) sample[j] = bounds[(k+j)%8];
            saveHead(record.data(), index, sample);
            long4 decoded = loadHead(record.data(), index, state);
            for (uint j = 0; j < 4; ++j) assert(sample[j] == decoded[j]);
        }
    }
    replay(166133760, 3, true, RandomResidues);
    replay(166133760, 1, false, ZeroPrefix);
    replay(166133760, 1, false, NegativePrefix);
"""


def source():
    path = Path(__file__).with_suffix(".metal")
    # Instrument the device-record words only. Keep the inverse and output
    # planes in the original integer types used in unitcolumn.py.
    extra = re.sub(r"uint \*(record|records|slot)\b", r"Tracked *\1", path.read_text())
    driver = "enum Mode { Dense, RandomResidues, ZeroPrefix, NegativePrefix };\n"
    driver += column.DRIVER.replace("bool alternating)", "bool alternating, Mode mode = Dense)")
    driver = driver.replace("    long u[9];", STRESS+"\n    long u[9];")
    driver = driver.replace("    assert(!failed);", COMPARE)
    driver = driver.replace("    checkPadding();", "    checkPadding();\n"+PACKING)
    code = column.source(TRACK+extra, driver)
    code = code.replace("namespace field0 {", "uint inverseVisits[width]{};\nnamespace field0 {")
    code = code.replace("    for (uint t = 0; t < 4; ++t) {",
                        "    if (!tid) ++inverseVisits[b];\n    for (uint t = 0; t < 4; ++t) {", 1)
    return code


if __name__ == "__main__":
    column.check(source())
