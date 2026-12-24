// The driver prepends the original direct arithmetic, the chain arithmetic
// with transposed parity reads, and the same step used by the GPU kernel.
#include <algorithm>
#include <array>
#include <vector>

namespace {
using direct::S;
using direct::U;

constexpr U digits = 1u << 21;
constexpr U fields = 11, span = 128, owners = digits/span;
constexpr U words = digits*fields;
static_assert(chain::plane == owners && chain::stride == fields*owners);

void check(bool ok, const char* what, U i) {
    if (!ok) {
        std::fprintf(stderr, "Failed %s at digit %u\n", what, i);
        std::abort();
    }
}

// Decode natural positions independently, using the row and its local column.
U original(U i) {
    const U row = i/4096, col = i%4096;
    return (col/32)*fields*owners + 32*row + col%32;
}

U mapped(U i) {
    const U row = i/4096, col = i%4096;
    const U lane = (col/span)%8;
    const U slot = 8*(col/(8*span)) + 4*(lane%2) + lane/2;
    return (col%span)*fields*owners + 32*row + slot;
}

U auxiliary(U i) {
    return (i%span)*owners + i/span;
}

U random_word(U& seed) {
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed;
}

struct Inputs {
    std::vector<U> plain, packed;
    std::vector<uint16_t> draws, transposed;
    std::vector<uint8_t> parity, bits, next;

    Inputs() : plain(words), packed(words), draws(digits), transposed(digits),
               parity(digits), bits(digits), next(digits, 255) {}
};

template<int A>
void fill(Inputs& data) {
    constexpr auto plan = direct::parameters<A>();
    U seed = 0x4b8ea321u + A;
    for (U i=0; i<digits; ++i) {
        const U old = original(i), pos = mapped(i), aux = auxiliary(i);
        check(chain::ordinary(i) == old && chain::work_index(i) == pos &&
              chain::auxiliary(i) == aux, "coefficient layout", i);
        for (U j=0; j<fields; ++j) {
            const S value = S(random_word(seed)%U(plan.q[j])) - plan.q[j]/2;
            data.plain[old+j*owners] = U(value);
            data.packed[pos+j*owners] = U(value);
        }
        data.draws[i] = data.transposed[aux] = uint16_t(random_word(seed));
        data.parity[i] = uint8_t(random_word(seed)>>31);
    }
    // For odd owner one, omitting the owner's contribution in the half
    // index would read the parity pair for 0 instead of the pair for 64.
    data.parity[0] = data.parity[digits/2] = 0;
    data.parity[64] = 1;
    data.parity[64+digits/2] = 0;
    for (U i=0; i<digits; ++i) data.bits[auxiliary(i)] = data.parity[i];
}

// Simulate a physical predecessor in the ordinary image. For the very
// first digit only, the negacyclic sign applies AFTER computing the slope.
template<int A>
chain::History predecessor(const Inputs& data, U i) {
    const U a = (i+digits-2)%digits, b = (i+digits-1)%digits;
    const auto x = direct::recover<A>(&data.plain[original(a)], owners, data.parity.data(), a);
    const auto y = direct::recover<A>(&data.plain[original(b)], owners, data.parity.data(), b);
    const auto projected = direct::project<A>(y, x.sent, data.draws[b]);
    const S sign = i ? 1 : -1;
    chain::History state{};
    for (U j=0; j<6; ++j) state.words[j] = sign*y.sent[j];
    state.slope = sign*projected.h;
    return state;
}

template<int A>
void advance(Inputs& data, chain::History& state, U owner, U phase) {
    chain::step<A>(data.packed.data(), data.transposed.data(), data.bits.data(),
                   data.next.data(), owner, phase, state);
}

template<int A>
void replay() {
    Inputs data;
    fill<A>(data);
    std::vector<chain::History> history(owners);
    for (U phase : {128u,129u}) {
        for (U owner=0; owner<owners; ++owner) advance<A>(data, history[owner], owner, phase);
    }
    for (U owner=0; owner<owners; ++owner) {
        const auto seed = predecessor<A>(data, owner*span);
        for (U j=0; j<6; ++j)
            check(history[owner].words[j] == seed.words[j], "seed word", owner*span);
        check(history[owner].slope == seed.slope, "seed slope", owner*span);
    }
    check(std::count(data.next.begin(), data.next.end(), 255) == digits, "seed write", 0);

    // One uninterrupted natural-order scan. No lane boundaries occur in
    // the reference once both signed predecessors have been loaded.
    auto prior = predecessor<A>(data, 0);
    std::vector<uint8_t> expected(digits);
    for (U i=0; i<digits; ++i) {
        U* current = &data.plain[original(i)];
        const auto x = direct::recover<A>(current, owners, data.parity.data(), i);
        auto y = direct::project<A>(x, prior.words, data.draws[i]);
        expected[i] = direct::emit<A>(y, prior.slope, current, owners);
        std::copy_n(x.sent, 6, prior.words);
        prior.slope = y.h;
    }

    // Exercise each wrong input against the real kernel on a saved digit.
    // Restore it before the clean sweep, including the parity destination.
    auto damage = [&](U owner, U phase, chain::History state) {
        const U i = span*owner+phase;
        std::array<U, fields> backup{};
        for (U j=0; j<fields; ++j) backup[j] = data.packed[mapped(i)+j*owners];
        advance<A>(data, state, owner, phase);
        bool changed = data.next[auxiliary(i)] != expected[i];
        for (U j=0; j<fields; ++j) {
            U& word = data.packed[mapped(i)+j*owners];
            changed |= word != data.plain[original(i)+j*owners];
            word = backup[j];
        }
        data.next[auxiliary(i)] = 255;
        check(changed, "undetected damage", i);
    };
    auto wrong = history[0];
    for (S& word : wrong.words) word = -word;
    damage(0, 0, wrong);
    wrong = history[0];
    wrong.slope = -wrong.slope;
    damage(0, 0, wrong);
    damage(1, 0, history[2]);

    for (U phase=0; phase<span; ++phase) {
        if (phase == 1) {
            data.bits[auxiliary(64)] ^= 1;
            damage(1, 1, history[1]);
            data.bits[auxiliary(64)] ^= 1;
        }
        for (U owner=0; owner<owners; ++owner) {
            const U i = owner*span+phase;
            advance<A>(data, history[owner], owner, phase);
            check(data.next[auxiliary(i)] == expected[i], "parity", i);
            for (U j=0; j<fields; ++j)
                check(data.packed[mapped(i)+j*owners] == data.plain[original(i)+j*owners],
                      "emitted word", i);
        }
    }
    std::printf("Chain multiplier %d, seeds %u, field words %u, parity bits %u, faults 4\n",
                A, owners, words, digits);
}
} // namespace

int main() {
    replay<1>();
    replay<3>();
}
