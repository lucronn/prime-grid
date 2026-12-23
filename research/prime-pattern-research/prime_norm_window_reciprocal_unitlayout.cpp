// Reduced checks for the logical-to-device conversion, C++20 and -lgmp.
#include "prime_norm_window_reciprocal_unitlayout.hpp"
#include "prime_norm_window_reciprocal_unitinput.hpp"
#include <cstdio>

namespace {
using Row = std::vector<std::int64_t>;
using Table = std::vector<std::uint32_t>;
constexpr std::int64_t B = 1ll << 40, H = B/2;
unsigned digits = 0, levels = 0, predecessors = 0, seams = 0;

void require(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}

std::uint32_t metadata(const Table& table, unsigned i) {
    const auto* tile = table.data()+34*(i/256);
    auto nibble = (tile[(i/8)%32] >> (4*(i%8))) & 15;
    return tile[32] | (nibble << 24);
}

std::int64_t threshold(std::uint32_t packed) {
    const auto t = packed >> 24;
    const auto s = packed & 0xffffff;
    return (2*t+1)*(1ll << 35)+(2*s+1)*32ll-(1ll << 29);
}

template<unsigned Width, unsigned Rows, unsigned Lanes>
void replay(unsigned seed) {
    using Layout = paired::unit_layout::Layout<Width, Rows, Lanes>;
    constexpr unsigned m = Width*Rows;
    const paired::unit_detail::Fixture<m> input(seed);
    Row stored(2*m+2, INT64_MAX), restored;
    Layout::storeRow(stored.data()+1, input.row);
    require(stored.front() == INT64_MAX && stored.back() == INT64_MAX, "digit overrun");
    for (unsigned i = 0; i < 2*m; ++i) {
        const auto a = i/Width, b = i%Width;
        const auto device = ((a/4)*Width+b)*4+a%4;
        require(stored[1+device] == input.row[i], "incorrect four-row swizzle");
        ++digits;
    }
    Layout::loadRow(restored, stored.data()+1);
    require(restored == input.row, "row round trip");
    input.check(restored.data(), 1, 0);
    Layout::storeRow(restored.data(), restored);
    require(std::equal(restored.begin(), restored.end(), stored.begin()+1), "in-place swizzle");
    Layout::loadRow(restored, restored.data());
    require(restored == input.row, "in-place inverse");

    for (unsigned strip : {32u, 64u, 128u, 256u}) {
        const auto slots = 2+strip/8;
        const auto words = (Width/strip)*slots*Lanes*2;
        require(Layout::tableWords(strip) == words, "wrong table size");
        Table output(words+2, UINT32_MAX);
        Layout::storeTable(output.data()+1, input.table, strip);
        require(output.front() == UINT32_MAX && output.back() == UINT32_MAX, "table overrun");
        auto read = [&](unsigned group, unsigned slot, unsigned lane, unsigned half) {
            return output[1+2*((group*slots+slot)*Lanes+lane)+half];
        };
        for (unsigned half = 0; half < 2; ++half) {
            for (unsigned i = 0; i < m; ++i) {
                const unsigned lane = i/Width, group = (i%Width)/strip;
                const auto word = read(group, 2+(i%strip)/8, lane, half);
                const auto t = (word >> (4*(i%8))) & 15;
                const auto s = read(group, 0, lane, half);
                require(((t << 24) | s) == metadata(input.table, half*m+i), "bad level");
                ++levels;
                if (i%strip == 0) {
                    const auto prev = half*m+(i+m-1)%m;
                    require(read(group, 1, lane, half) == metadata(input.table, prev), "bad predecessor");
                    ++predecessors;
                }
            }
            for (unsigned lane = Rows; lane < Lanes; ++lane)
                for (unsigned g = 0; g < Width/strip; ++g)
                    for (unsigned slot = 0; slot < slots; ++slot)
                        require(read(g, slot, lane, half) == 0, "padding lane contains metadata");
        }

        // The lower predecessor at the origin becomes the midpoint carry.
        // The sampled upper metadata would give a nonzero outgoing shift.
        const auto low = read(0, 1, 0, 0), high = read(0, 1, 0, 1);
        require(low == input.table[34*(m/256)+33] && high == input.table[33], "wrong origin tails");
        const auto diagonal = B-threshold(metadata(input.table, m-1));
        require((diagonal+threshold(low)) >> 40 == 1, "missed exact lower tie");
        const auto last = threshold(high) > H ? H-1 : -H;
        require((last+threshold(high)) >> 40 != 0 && (last+H) >> 40 == 0, "upper override control");
        ++seams;
    }
}
} // namespace

int main() {
    for (unsigned strip : {32u, 64u, 128u, 256u})
        require(paired::unitTableWords(strip) == (4096/strip)*(2+strip/8)*1024*2, "production count");
    for (unsigned strip : {0u, 16u, 48u, 512u}) {
        try {
            paired::unitTableWords(strip);
            throw std::logic_error("invalid strip accepted");
        } catch (const std::invalid_argument&) {}
    }
    replay<512, 6, 8>(360002079u);
    replay<4096, 6, 8>(207800361u);
    replay<256, 1014, 1024>(166133760u);
    std::printf("Unit layout digits %u levels %u predecessors %u origin handoffs %u\n",
                digits, levels, predecessors, seams);
}
