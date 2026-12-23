#include "gfn_position.h"

#include <vector>

static Digits read(const W*& src) {
    const Big x = (Big(src[1]) << 64) | src[0];
    src += 2;
    return Digits(x);
}

static void put(W*& out, Big x) {
    *out++ = W(x);
    *out++ = W(x >> 64);
}

extern "C" void products(W k, U count, const W* src, W* out) {
    const Position p(k);
    for (U i = 0; i < count; ++i) {
        const Digits x = read(src);
        const Digits y = read(src);
        put(out, p.multiply(x, y).value());
    }
}

static void emit_keys(const Position& p, const std::vector<Digits>& xs, const std::vector<Digits>& ys,
                      const Digits* factor, W* out) {
    const U cols = U(ys.size());
    assert(cols >= 2);
    std::vector<Digits> prefix(cols);
    prefix[0] = ys[0];
    for (U j = 1; j < cols; ++j) prefix[j] = p.multiply(prefix[j-1], ys[j]);
    const Digits total = prefix.back();
    put(out, total.value());
    const Digits weight = factor ? p.multiply(total, *factor) : total;
    for (const auto& x : xs) {
        put(out, x.value());
        put(out, p.multiply(x, weight).value());
    }
    // Walk backwards and emit each negative complementary product.
    Digits suffix = ys.back();
    for (U j = cols; j-- > 0;) {
        const Digits other = j == cols-1 ? prefix[j-1] :
                             j == 0 ? suffix : p.multiply(prefix[j-1], suffix);
        if (j > 0 && j < cols-1) suffix = p.multiply(ys[j], suffix);
        put(out, ys[j].value());
        put(out, other.value() ? p.q-other.value() : 0);
    }
}

extern "C" void keys(W k, U shift, U rows, U cols, const W* src, W* out) {
    const Position p(k);
    const Digits left_scale = p.shifted_scale(shift);
    std::vector<Digits> xs(rows), ys(cols);
    for (auto& x : xs) x = p.power(read(src), left_scale);
    for (auto& y : ys) y = p.power(read(src), p.scale);
    emit_keys(p, xs, ys, nullptr, out);
}

// Layout: seed integers, ordered pairs of earlier node indices, then axis indices.
extern "C" void seed_keys(W k, U shift, U rows, U cols, U seeds, U products,
                           const U* src, W* out) {
    const Position p(k);
    const Digits factor = p.power(Digits(1), p.shifted_scale(shift));
    std::vector<Digits> values(seeds+products);
    for (U i = 0; i < seeds; ++i) values[i] = p.power(Digits(*src++), p.scale);
    for (U i = seeds; i < seeds+products; ++i) {
        const U a = *src++;
        const U b = *src++;
        assert(a < i && b < i);
        values[i] = p.multiply(values[a], values[b]);
    }
    std::vector<Digits> xs(rows), ys(cols);
    for (auto& x : xs) x = values.at(*src++);
    for (auto& y : ys) y = values.at(*src++);
    emit_keys(p, xs, ys, &factor, out);
}
