#pragma once

#include "gfn_family_four_sign_radix4.h"

namespace sign_radix4 {

// The carry may already have supplied the opening pair, or may consume
// the final pair itself. Both interfaces use the same four quarter rows.
template<bool entered, bool delayed>
void tile_field(const Plan& plan, Words& data, bool weighted, const Fold* fold, U tile_words) {
    assert(plan.m >= 8 && data.size() == width*plan.m);
    if constexpr (!entered) split_pair<false>(plan, data, 1, fold);

    // Cut only between paired layers. Retain at least four octets per
    // subtree so all four lanes of each terminal lie in the same tile.
    U tiles = 1;
    if (tile_words) {
        while (tiles <= plan.m/16 && data.size()/tiles > tile_words) tiles *= 4;
    }
    for (U groups = 4; groups < tiles; groups *= 4)
        split_pair<false>(plan, data, groups, fold);

    const U octets = plan.m/tiles;
    const U initial = tiles == 1 ? 4 : 1;
    for (U tile = 0; tile < tiles; ++tile) {
        // Each split quadruples the number of groups inside this tile.
        U span = initial;
        while (span <= octets/4) {
            split_pair<false>(plan, data, tiles*span, fold, tile*span, (tile+1)*span);
            span *= 4;
        }
        const U begin = tile*octets, end = begin+octets;
        const bool binary = span == octets/2;
        if (binary) binary_edge<false, true>(plan, data, weighted, fold, begin/2, end/2);
        if (fold) sign_lanes::terminal<true>(plan, data, fold, begin, end);
        else sign_lanes::terminal<false>(plan, data, nullptr, begin, end);
        if (binary) binary_edge<true, true>(plan, data, weighted, fold, begin/2, end/2);
        while (span > initial) {
            span /= 4;
            join_pair<false>(plan, data, tiles*span, weighted, fold, tile*span, (tile+1)*span);
        }
    }

    for (U groups = tiles/4; groups > 1; groups /= 4)
        join_pair<false>(plan, data, groups, weighted, fold);
    if constexpr (!delayed) finish_pair<true>(plan, data);
}

} // namespace sign_radix4
