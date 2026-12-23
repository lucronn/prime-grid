// Common host root construction for the packed CPU replay and T4 comparison.
#pragma once
#include "gfn_dither_ntt.h"
#include "gfn_discovery_float_transform.cuh"

namespace float_ntt {
using dither_ntt::detail::power;
using dither_ntt::detail::root_of_order;

inline int centered(I x, int q) {
    int a = int(x%q);
    if (a > q/2) a -= q;
    if (a < -q/2) a += q;
    return a;
}

inline std::vector<Root> roots(int q, int count) {
    const U base = root_of_order(2*count,q);
    std::vector<Root> table(count);
    table[0] = {1,1.0f/q};
    for (int m=1; m<count; m*=2) {
        const I factor = power(base,count/(2*m),q);
        for (int j=0; j<m; ++j) {
            const float w = float(centered(I(table[j].w)*factor,q));
            table[m+j] = {w,w/q};
        }
    }
    return table;
}

template<int Base>
void fill_level(Level<Base>& level, const std::vector<Root>& table) {
    for (int start=0; start<Base; ++start) {
        const int row = Base==512 ? (start%32)*16+start/32 : start;
        for (int inv=0; inv<2; ++inv) {
            Root packet[16];
            packet[0] = table[1];
            for (int group=1; group<=8; group*=2) {
                const int m = Base*group;
                for (int j=0; j<group; ++j) {
                    const int node = group*row+j;
                    packet[group+j] = table[inv ? 2*m-1-node : m+node];
                }
            }
            for (int i=0; i<8; ++i)
                level.packets[inv][i][start] = {packet[2*i],packet[2*i+1]};
        }
    }
}

inline void fill_bank(Bank& bank, const std::vector<Root>& table, Field f) {
    constexpr int groups = 1<<18;
    assert(int(table.size())==groups);
    bank.field = f;
    fill_level(bank.first,table);
    fill_level(bank.second,table);
    fill_level(bank.third,table);
    fill_level(bank.fourth,table);
    for (int i=0; i<groups/2; ++i) {
        const Root w = table[groups/2+i];
        bank.terminal[i] = w.ratio;
        assert(Root::from_ratio(bank.terminal[i],f.q).w==w.w);
    }
}
} // namespace float_ntt
