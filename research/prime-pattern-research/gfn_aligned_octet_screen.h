// Host inputs for the same masked windows and confirmation path as the anchor.
#if PARITY_GRID
constexpr U triples = 2675, pairs = 2675, seeds = 119, internal = 1079, slot_bits = 11;
constexpr U scale_bits = 0, positive_band = 18;
constexpr U prefix_size = 220;
static_assert(SMALL_GRID, "Parity requires the ownership mask");
#else
constexpr U scale_bits = 9, positive_band = 19;
#if SMALL_GRID
constexpr U triples = 3350, pairs = 1950, seeds = 116, internal = 980, slot_bits = 11;
#else
constexpr U triples = 4600, pairs = 2400, seeds = 139, internal = 394, slot_bits = 10;
#endif
#endif
template<bool New>
constexpr U columns = New ? triples : axes;
template<bool New>
constexpr U rows = New ? pairs : axes;
template<bool New>
using Records = std::array<Digits,columns<New>+rows<New>>;

struct Octet {
    W bases[seeds];
    U graph[internal], output[triples+pairs];
#if PARITY_GRID
    U direct[triples+pairs];
#endif
#if SMALL_GRID
    unsigned char bounds[pairs][(triples+7)/8];
#else
    U bounds[pairs][2];
#endif
    Big values[triples+pairs];

    void load() {
        read(bases);
        read(graph);
        read(output);
        read(bounds);
        read(values);
#if PARITY_GRID
        // The comparison arm expands each cached pair once during setup.
        constexpr U mask = (1u<<slot_bits)-1, last = seeds+prefix_size;
        static_assert(last < 1024);
        for (U i=0; i<triples+pairs; ++i) {
            const U pair = output[i]&mask;
            assert(pair > last && pair <= seeds+internal);
            const U code = graph[pair-seeds-1];
            const U a = code&mask, b = code>>slot_bits, c = output[i]>>slot_bits;
            assert(a && b && c && a <= last && b <= last && c <= last);
            direct[i] = a | (b<<10) | (c<<20);
        }
#endif
    }

    bool inside(U i, U j) const {
#if SMALL_GRID
        return (bounds[j][i/8] >> (i%8))&1;
#else
        return bounds[j][0] <= i && i < bounds[j][1];
#endif
    }

    void exclude(U i, U j) {
#if SMALL_GRID
        bounds[j][i/8] &= ~(1u << (i%8));
#else
        bounds[j][1] = i;
#endif
    }
};

template<bool Audit>
Digits squares(const Position&, Digits, U);

template<bool Audit, bool Direct=false>
void build_keys(W k, const Octet& data, Records<true>& keys) {
    const Position pos(k,22);
#if PARITY_GRID
    constexpr U count = Direct ? prefix_size : internal;
#else
    constexpr U count = internal;
    static_assert(!Direct);
#endif
    Digits cache[1+seeds+count];
    U slot = 1;
    for (W base : data.bases) {
        const Big start = Big(base)*base;
        assert(start < radix);
        cache[slot++] = squares<Audit>(pos,pos.multiply(Digits(start),pos.scale),20);
    }
    auto product = [&](U code) {
        const U a = code&((1u<<slot_bits)-1), b = code>>slot_bits;
        if constexpr (Audit) assert(a && b && a < slot && b < slot);
        return pos.multiply(cache[a],cache[b]);
    };
    for (U i=0; i<count; ++i) cache[slot++] = product(data.graph[i]);
    assert(slot == 1+seeds+count);
    for (U i=0; i<keys.size(); ++i) {
        Digits key;
#if PARITY_GRID
        if constexpr (Direct) key = pos.assemble(data.direct[i],cache);
        else
#endif
            key = product(data.output[i]);
        if (i >= triples && key.value()) key = Digits(pos.q-key.value());
        keys[i] = key;
    }
#if PARITY_GRID
    if constexpr (Audit && !Direct) {
        Records<true> check;
        build_keys<true,true>(k,data,check);
        for (U i=0; i<keys.size(); ++i) assert(check[i].value()==keys[i].value());
    }
#endif
}
