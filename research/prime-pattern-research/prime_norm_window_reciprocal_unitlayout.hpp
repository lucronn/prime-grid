#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace paired::unit_layout {

template<unsigned Width, unsigned Rows, unsigned Lanes>
struct Layout {
    static_assert(Width % 256 == 0 && Rows % 2 == 0 && Rows <= Lanes);
    static constexpr unsigned count = 2*Width*Rows;
    static constexpr unsigned tableHalf = 34*(Width/256)*Rows;

    // A four-row group can straddle the midpoint. Keep the digit index
    // global across both halves and walk four contiguous input streams.
    template<bool Pack>
    static void transpose(std::int64_t* dest, const std::int64_t* src) {
        if (!dest || !src) throw std::invalid_argument("null unit digit buffer");
        std::vector<std::int64_t> temporary;
        if (dest == src) temporary.resize(4*Width);
        for (unsigned base = 0; base < count; base += 4*Width) {
            const auto* in = src+base;
            auto* out = dest+base;
            if (!temporary.empty()) {
                std::copy_n(in, 4*Width, temporary.data());
                in = temporary.data();
            }
            for (unsigned b = 0; b < Width; ++b) {
                for (unsigned j = 0; j < 4; ++j) {
                    if constexpr (Pack) out[4*b+j] = in[j*Width+b];
                    else out[j*Width+b] = in[4*b+j];
                }
            }
        }
    }

    static void storeRow(std::int64_t* dest, const std::vector<std::int64_t>& row) {
        if (row.size() != count) throw std::invalid_argument("incorrect unit digit count");
        transpose<true>(dest, row.data());
    }

    static void loadRow(std::vector<std::int64_t>& row, const std::int64_t* src) {
        if (!src) throw std::invalid_argument("null unit input");
        row.resize(count);
        transpose<false>(row.data(), src);
    }

    static std::size_t tableWords(unsigned strip) {
        if (strip < 32 || strip > 256 || (strip & (strip-1)))
            throw std::invalid_argument("invalid unit strip width");
        return std::size_t(Width/strip)*(2+strip/8)*Lanes*2;
    }

    static void storeTable(std::uint32_t* dest, const std::vector<std::uint32_t>& table,
                           unsigned strip) {
        if (!dest || table.size() != 2*tableHalf)
            throw std::invalid_argument("invalid unit threshold buffer");
        const auto words = tableWords(strip);
        constexpr unsigned stride = 2*Lanes;  // one uint2 per lane
        for (unsigned slot = 0; slot < words; slot += stride)
            std::fill(dest+slot+2*Rows, dest+slot+stride, 0u);

        // Every strip sits inside a single 256-site source tile. A strip
        // interior uses the preceding word's most significant nibble.
        for (unsigned b = 0; b < Width; b += strip) {
            const unsigned start = (b%256)/8;
            auto previous = [start](const std::uint32_t* tile) {
                if (start == 0) return tile[33];
                return ((tile[start-1] >> 28) << 24) | tile[32];
            };
            auto* group = dest+(b/strip)*(2+strip/8)*stride;
            for (unsigned a = 0; a < Rows; ++a) {
                const auto* lower = table.data()+34*((a*Width+b)/256);
                const auto* upper = lower+tableHalf;
                auto* pair = group+2*a;
                pair[0] = lower[32];
                pair[1] = upper[32];
                pair[stride] = previous(lower);
                pair[stride+1] = previous(upper);
                for (unsigned k = 0; k < strip/8; ++k) {
                    pair[(k+2)*stride] = lower[start+k];
                    pair[(k+2)*stride+1] = upper[start+k];
                }
            }
        }
        // The origin first consumes both half tails. Feed it the last lower
        // level and sampled last upper level. The kernel forces upper to H.
        std::swap(dest[stride], dest[stride+1]);
    }
};

using Production = Layout<4096, 1014, 1024>;

} // namespace paired::unit_layout

namespace paired {
inline void storeUnitRow(std::int64_t* dest, const std::vector<std::int64_t>& row) {
    unit_layout::Production::storeRow(dest, row);
}

inline void loadUnitRow(std::vector<std::int64_t>& row, const std::int64_t* src) {
    unit_layout::Production::loadRow(row, src);
}

inline void storeUnitTable(std::uint32_t* dest, const std::vector<std::uint32_t>& table, unsigned strip) {
    unit_layout::Production::storeTable(dest, table, strip);
}

inline std::size_t unitTableWords(unsigned strip) {
    return unit_layout::Production::tableWords(strip);
}
} // namespace paired
