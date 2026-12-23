#pragma once

namespace guard {
constexpr u64 field = (1ull << 32) - 17;
constexpr u64 root = 2749435716;
constexpr u32 n = 10u << 20;

constexpr u64 power(u64 base, u32 exp) {
    u64 value = 1;
    while (exp) {
        if (exp & 1) value = value * base % field;
        base = base * base % field;
        exp >>= 1;
    }
    return value;
}
static_assert(power(root, n) == 2);

Words weights() {
    // w_j = root^((-p*j) mod n). The phase adds n - p%n per digit.
    // On a wrap divide by root^n = 2. A native pair t lies on line
    // t mod 5 and t mod 1024, with the binary column floor(t/1024) mod 1024.
    constexpr u32 increment = n - exponent % n;
    constexpr u64 step = power(root, increment);
    constexpr u64 wrap = step * ((field+1)/2) % field;
    Words table(n);
    u64 w = 1;
    u32 phase = 0;
    for (u32 j = 0; j < n; ++j) {
        const u32 pair = j / 2;
        const u32 line = pair % 5120;
        const u32 col = (pair / 1024) % 1024;
        table[2*(line*1024 + col) + j%2] = u32(w);
        phase += increment;
        const bool wrapped = phase >= n;
        if (wrapped) phase -= n;
        w = w * (wrapped ? wrap : step) % field;
    }
    if (phase || w != 1 || std::find(table.begin(), table.end(), 0) != table.end())
        throw std::runtime_error("incomplete guard weight table");
    return table;
}
} // namespace guard
