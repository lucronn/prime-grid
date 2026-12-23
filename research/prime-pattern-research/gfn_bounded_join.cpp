// Single-thread mirror of a clipped GFN position with a bounded shared workspace.
#include "gfn_position.h"
#include <type_traits>

#ifdef GFN_DOUBLED
constexpr bool doubled = true;
#else
constexpr bool doubled = false;
#endif
constexpr U rows = 3700, cols = 2926, internal = doubled ? 1205 : 830, tile = 128;
constexpr U shift_bits = doubled ? 8 : 48;
constexpr U max_seed = doubled ? 68299 : 63550;
using Head = std::conditional_t<doubled, uint16_t, U>;
constexpr U buckets = 1024, end = 4095;
constexpr U capacity = 64;

struct Index {
    static constexpr W prime = (W(1) << 31)-1;
    U c[4];

    void prepare(W k, const U* params) {
        const W low = k % prime, high = k / prime;
        for (U i = 0; i < 4; ++i) {
            c[i] = U((params[0]+low*params[1]+high*params[2]) % prime);
            params += 3;
        }
    }

    U tag(Big key) const {
        const Digits d(key);
        return U((W(c[0])*d.a+W(c[1])*d.b+W(c[2])*d.c+c[3]) % prime);
    }
};

struct Table {
    Head heads[buckets];
    U links[cols];

    void clear() {
        for (Head& head : heads) head = end;
    }

    void insert(U j, Big key) {
        const U slot = U(key) & (buckets-1);
        const U tag = (U(key) >> 10) << 12;
        links[j] = tag | heads[slot];
        heads[slot] = j;
    }

    template<class Confirm>
    U probe(Big key, Confirm confirm) const {
        const U tag = (U(key) >> 10) << 12;
        U walked = 0;
        U j = heads[U(key) & (buckets-1)];
        while (j != end) {
            assert(j < cols && walked < cols);
            ++walked;
            const U link = links[j];
            if ((link & ~end) == tag) confirm(j);
            j = link & end;
        }
        return walked;
    }
};

struct Workspace {
    Digits values[internal], tree[2*tile];
    Table table;
    Index index;
    U reserve[252];
};
static_assert(sizeof(Digits) == 12 && sizeof(Workspace) <= 32768);

struct Counter {
    Position p;
    W calls = 0, reads = 0;

    // Position constructs 1 + 2^23 times its argument.
    explicit Counter(W k) : p(doubled ? 2*k : k) {}

    Digits multiply(Digits x, Digits y) {
        ++calls;
        return p.multiply(x, y);
    }

    Digits seed(U value) {
        assert(value && value <= max_seed);
        const W square = W(value)*value;
        Digits x = multiply(Digits(Big(square)*square), p.scale);
        for (U j = 0; j < (doubled ? 21u : 20u); ++j) x = multiply(x, x);
        return x;
    }

    Digits two_power() {
        Digits x = multiply(Digits(Big(1) << 64), p.scale);
        for (U j = 0; j < (doubled ? 17u : 16u); ++j) x = multiply(x, x);
        return x;
    }

    Digits shifted_scale() const {
        if constexpr (doubled) return Digits((p.scale.value() << shift_bits) % p.q);
        return p.shifted_scale(shift_bits);
    }

    Digits direct(Big input, Digits factor) {
        Digits x = p.power(Digits(input), factor);
        calls += 23;
        if constexpr (doubled) x = multiply(x, x);
        return x;
    }

    Digits execute(U code, const Digits* values, U limit) {
        const U a = code & 65535, b = code >> 16;
        if constexpr (doubled) {
            if (code >> 31) return seed(code & 0x7fffffff);
        } else if (b == 65535) return seed(a);
        assert(a < limit && b < limit);
        reads += 2;
        return multiply(values[a], values[b]);
    }

    Digits power(Digits base, W exponent) {
        assert(exponent > 0);
        Digits value = base;
        for (int i = 62-__builtin_clzll(exponent); i >= 0; --i) {
            value = multiply(value, value);
            if ((exponent >> i) & 1) value = multiply(value, base);
        }
        return value;
    }

    // Leaves are slots n through 2n-1. In the descent each sibling pair
    // consumes both original products before overwriting those two slots.
    bool invert(Digits* tree, U n, W k, Digits shift) {
        for (U i = n-1; i > 0; --i) tree[i] = multiply(tree[2*i], tree[2*i+1]);
        const Digits root = multiply(tree[1], shift);
        const Digits inverse = power(root, 2*k-1);
        if (multiply(inverse, root).value() != p.one.value()) return false;
        tree[1] = Digits(p.q-inverse.value());
        for (U i = 1; i < n; ++i) {
            const Digits parent = tree[i], left = tree[2*i], right = tree[2*i+1];
            tree[2*i] = multiply(parent, right);
            tree[2*i+1] = multiply(parent, left);
        }
        return true;
    }
};

static void write_key(W* keys, U index, Big key) {
    keys[2*index] = W(key);
    keys[2*index+1] = W(key >> 64);
}

// Versions 0, 1 and 2 select the original, matched and Euler-gated schedules.
static U evaluate(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits, U version,
                  const U* params = nullptr, U active_rows = rows, U active_cols = cols) {
    if (active_rows > rows || active_cols > cols) return 4;
    Workspace w;
    Counter c(k);
    const Digits shift = version == 0 ? c.seed(2) : c.two_power();
    if (version == 2 && c.power(shift, k).value() != c.p.one.value()) {
        stats[1] = c.calls;
        return 3;
    }
    const Digits factor = c.power(shift, shift_bits);
    if (params) w.index.prepare(k, params);
    w.table.clear();
    if constexpr (doubled) {
        assert(codes[0] == ((1u << 31) | 2u));
        w.values[0] = shift;
    }
    for (U i = doubled ? 1 : 0; i < internal; ++i)
        w.values[i] = c.execute(codes[i], w.values, i);
    const U* output = codes+internal;
    for (U start = 0; start < active_cols; start += tile) {
        const U n = active_cols-start < tile ? active_cols-start : tile;
        for (U i = 0; i < n; ++i)
            w.tree[n+i] = c.execute(output[rows+start+i], w.values, internal);
        if (!c.invert(w.tree, n, k, factor)) {
            stats[1] = c.calls;
            return 1;
        }
        for (U i = 0; i < n; ++i) {
            const Big key = w.tree[n+i].value();
            write_key(keys, rows+start+i, key);
            w.table.insert(start+i, params ? w.index.tag(key) : U(key));
        }
    }
    W walked = 0, candidates = 0, confirmed = 0;
    for (U i = 0; i < active_rows; ++i) {
        const Big key = c.execute(output[i], w.values, internal).value();
        write_key(keys, i, key);
        walked += w.table.probe(params ? w.index.tag(key) : U(key), [&](U j) {
            ++candidates;
            const W d = W(axes[i])*axes[rows+j];
            const Digits residue = c.direct(d, c.shifted_scale());
            if (residue.value() == c.p.q-c.p.one.value()) {
                if (confirmed < capacity) hits[confirmed] = i*cols+j;
                ++confirmed;
            }
        });
    }
    stats[0] = sizeof(Workspace);
    stats[1] = c.calls;
    stats[2] = c.reads;
    stats[3] = walked;
    stats[4] = candidates;
    stats[5] = confirmed;
    return confirmed > capacity ? 2 : 0;
}

extern "C" U bounded(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits) {
    return evaluate(k, codes, axes, keys, stats, hits, 0);
}

extern "C" U gate_join(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits, U gate) {
    return evaluate(k, codes, axes, keys, stats, hits, gate ? 2 : 1);
}

extern "C" U indexed_join(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits,
                           const U* params) {
    return evaluate(k, codes, axes, keys, stats, hits, 2, params);
}

// Dropped terminal rows occupy an unused suffix. Right entries keep their offsets.
extern "C" U trimmed_join(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits,
                          const U* params, U active_rows) {
    return evaluate(k, codes, axes, keys, stats, hits, 2, params, active_rows);
}

// Compact each axis separately. Keep the original right offset and hit stride.
extern "C" U joint_trimmed_join(W k, const U* codes, const U* axes, W* keys, W* stats, U* hits,
                                const U* params, U active_rows, U active_cols) {
    return evaluate(k, codes, axes, keys, stats, hits, 2, params, active_rows, active_cols);
}

extern "C" void gate_block(W start, const U* primes, U count, uint8_t* flags) {
    constexpr U width = 8192;
    for (U i = 0; i < width; ++i) flags[i] = 1;
    for (U i = 0; i < count; ++i) {
        const U p = primes[2*i], origin = primes[2*i+1];
        const U first = U((origin+p-start%p)%p);
        for (U j = first; j < width; j += p) flags[j] = 0;
    }
    for (U j = 0; j < width; ++j) {
        if (!flags[j]) continue;
        const W k = start+j;
        Counter c(k);
        if (c.power(c.two_power(), k).value() == c.p.one.value()) flags[j] = 2;
    }
}

static void check_table(W k, W lo, W hi, W* stats, const U* params) {
    Counter c(k);
    Index index;
    if (params) index.prepare(k, params);
    auto tag = [&](Big key) { return params ? index.tag(key) : U(key); };
    const Big root = (Big(hi) << 64) | lo;
    const Big q = c.p.q;
    Digits tree[4];
    tree[2] = c.direct(1, c.p.scale);
    tree[3] = c.direct(q-1, c.p.scale);
    if (!c.invert(tree, 2, k, c.power(c.seed(2), shift_bits))) return;
    Table table;
    table.clear();
    for (U j = 0; j < 2; ++j) table.insert(j, tag(tree[j+2].value()));
    U mask = 0;
    for (U i = 0; i < 3; ++i) {
        const Big x = i == 0 ? root : i == 1 ? q-root : 1;
        const Big key = c.direct(x, c.p.scale).value();
        table.probe(tag(key), [&](U j) {
            const Digits check = c.direct(j ? q-x : x, c.shifted_scale());
            if (check.value() == q-c.p.one.value()) mask |= 1u << (2*i+j);
        });
    }
    table.clear();
    const Big key = c.direct(1, c.p.scale).value();
    for (U j = 0; j < cols; ++j) table.insert(j, Big(tag(key))^(Big(j+1) << 30));
    U aliases = 0, true_hits = 0;
    const U walked = table.probe(tag(key), [&](U j) {
        assert(j == cols-1-aliases);
        ++aliases;
        const Digits check = c.direct(j+1, c.shifted_scale());
        true_hits += check.value() == q-c.p.one.value();
    });
    stats[0] = mask;
    stats[1] = walked;
    stats[2] = aliases;
    stats[3] = true_hits;
    const Big largest = c.seed(max_seed).value();
    stats[4] = W(largest);
    stats[5] = W(largest >> 64);
}

extern "C" void controls(W k, W lo, W hi, W* stats) {
    check_table(k, lo, hi, stats, nullptr);
}

extern "C" void indexed_controls(W k, W lo, W hi, W* stats, const U* params) {
    check_table(k, lo, hi, stats, params);
}
