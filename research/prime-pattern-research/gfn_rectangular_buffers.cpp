// Reduced-ring replay of the ordered wide operations and the signed export.
#include <gfn_dither_export.cuh>
#include "gfn_rectangular_rows.h"
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <vector>

namespace {
namespace ex = dither_export;
using namespace rectangular;
using Z = __int128;
using Source = std::array<uint32_t,22>;
using Digits = std::array<Z,4>;
constexpr Z C = ex::C;
constexpr size_t image_bytes = 6u*(1u<<22)*sizeof(uint32_t);

mpz_class integer(Z x) {
    const Z magnitude = x < 0 ? -x : x;
    mpz_class value;
    mpz_import(value.get_mpz_t(),1,1,sizeof(Z),0,0,&magnitude);
    return x < 0 ? -value : value;
}

const mpz_class radix = integer(C);
const mpz_class modulus = radix*radix*radix*radix + 1;

Digits ordinary(mpz_class value) {
    if (value == modulus-1) return {-1,0,0,0};
    Digits digits{};
    mpz_class rem;
    for (Z& digit : digits) {
        mpz_fdiv_qr(value.get_mpz_t(),rem.get_mpz_t(),value.get_mpz_t(),radix.get_mpz_t());
        size_t count = 0;
        mpz_export(&digit,&count,1,sizeof(Z),0,0,rem.get_mpz_t());
        assert(count <= 1);
    }
    assert(value == 0);
    return digits;
}

// A redundant whole-image equality. At shift one C is only 4 mod 8.
bool equivalent(const Digits& left, const Digits& right) {
    constexpr Z limit = C+(1<<24);
    Digits delta{};
    int carry[5];
    for (int i = 0; i < 4; ++i) {
        if (left[i] < -limit || left[i] > limit || right[i] < -limit || right[i] > limit)
            return false;
        delta[i] = left[i]-right[i];
    }
    for (int i = 0; i < 4; ++i) {
        const Z next = i == 3 ? -delta[0] : delta[i+1];
        // Reduce first, since the full product of two 80-bit digits could overflow.
        carry[i] = int((4-delta[i]-(C&7)*(next&7))&7)-4;
        if (carry[i] < -2 || carry[i] > 2) return false;
    }
    carry[4] = -carry[0];
    for (int i = 0; i < 4; ++i)
        if (delta[i]+carry[i] != C*carry[i+1]) return false;
    return true;
}

void require_disjoint(std::vector<size_t> addresses) {
    std::sort(addresses.begin(),addresses.end());
    for (size_t i = 1; i < addresses.size(); ++i)
        if (addresses[i]-addresses[i-1] < image_bytes)
            throw std::invalid_argument("overlapping wide images");
}

enum class Damage { none, input, field, witness, zero, odd, dyadic };
struct Interrupted {};
struct Rejected {};

struct Replay {
    const Plan plan;
    const std::vector<Source>& samples;
    std::array<mpz_class,22> slots;
    std::array<bool,22> valid{};
    Digits current{};
    int owner = 0, ordinal = 0, events = 0, stop = 0;
    int squares = 0, products = 0, heads = 0, comparisons = 0;
    int right_alias = 0, left_alias = 0;
    Damage damage = Damage::none;
    bool committed = false;

    Replay(Plan p, const std::vector<Source>& input) : plan(p), samples(input) {
        plan.check();
        assert(samples.size() == size_t(plan.interiors()+2));
        std::vector<size_t> addresses;
        for (int i = 0; i < plan.buckets+9; ++i) addresses.push_back(i*image_bytes);
        require_disjoint(addresses);
        for (size_t offset : {size_t(0), image_bytes-sizeof(uint32_t)}) {
            addresses[1] = offset;
            try {
                require_disjoint(addresses);
                assert(false);
            } catch (const std::invalid_argument&) {}
        }
    }

    void event() {
        if (++events == stop) throw Interrupted{};
    }

    void row(bool dyadic) { owner = int(dyadic); }

    const mpz_class& read(int slot) const {
        assert(slot >= 0 && slot <= plan.sample() && valid[slot]);
        if (slot < plan.seed()) assert(int(slot >= plan.buckets) == owner);
        return slots[slot];
    }

    void write(int slot, mpz_class value) {
        assert(slot >= 0 && slot < plan.seed() && int(slot >= plan.buckets) == owner);
        slots[slot] = std::move(value);
        valid[slot] = true;
        event();
    }

    void copy(int dst, int src) {
        assert(dst != src);
        write(dst, read(src));
        ++heads;
    }

    void three(int dst) {
        write(dst,3);
        ++heads;
    }

    void square(int dst, bool triple) {
        const auto& x = read(dst);
        write(dst, (x*x*(triple ? 3 : 1)) % modulus);
        ++squares;
    }

    void multiply(int dst, int left, int right) {
        // Both inputs are consumed before the carry writes its destination.
        mpz_class value = (read(left)*read(right)) % modulus;
        left_alias += dst == left;
        right_alias += dst == right;
        write(dst,std::move(value));
        ++products;
    }

    void capture(int dst, int index) {
        assert(index == ordinal++ && dst == (index ? plan.sample() : plan.seed()));
        valid[dst] = false;
        auto source = samples.at(index);
        const bool end = index == plan.interiors()+1;
        if (end && damage == Damage::zero) source.fill(0);
        std::array<uint32_t,24> staged{};
        int shared[ex::threads]{};
        int8_t witness[2]{};
        for (unsigned lane = 0; lane < ex::halo+2; ++lane) {
            ex::convert_lane<2>(source.data(), staged.data(), witness, 0, lane, shared);
            if (lane == ex::halo) event(); // only half the wide digits exist
        }
        if (end && damage == Damage::input) source[1] ^= 1;
        if (end && damage == Damage::field) staged.back() ^= 1;
        if (end && damage == Damage::witness) witness[1] = 2;
        bool alarm = false;
        for (unsigned i = 0; i < 2; ++i)
            alarm |= !ex::verify<2>(source.data(),nullptr,staged.data(),witness,i);
        event(); // finish validation before the image becomes readable
        if (alarm) throw Rejected{};
        mpz_class value = 0;
        for (int i = 3; i >= 0; --i) {
            if (!ex::read_wide<2>(staged.data()+i,current[i])) throw Rejected{};
            value = value*radix + integer(current[i]);
        }
        mpz_mod(slots[dst].get_mpz_t(),value.get_mpz_t(),modulus.get_mpz_t());
        valid[dst] = true;
        if (end && damage == Damage::odd) slots[0] = 0;
        if (end && damage == Damage::dyadic) slots[plan.buckets] = 0;
        event();
    }

    bool zero(int sample) {
        ++comparisons;
        const bool result = equivalent({},current);
        assert(result == (read(sample) == 0));
        event();
        return result;
    }

    bool same(int output, int sample) {
        ++comparisons;
        const bool result = equivalent(ordinary(read(output)),current);
        assert(result == (read(output) == read(sample)));
        event();
        return result;
    }

    Result attempt(const Bits& data, int cut = 0, Damage mode = Damage::none) {
        committed = false;
        // Preserve backing storage but invalidate every previous generation.
        valid.fill(false);
        ordinal = events = squares = products = heads = comparisons = 0;
        left_alias = right_alias = 0;
        stop = cut;
        damage = mode;
        Result result = evaluate(*this,plan,data);
        assert(ordinal == plan.interiors()+2 && comparisons == 3);
        assert(left_alias > 0 && right_alias > 0);
        committed = result.mask == 0;
        return result;
    }
};

mpz_class value(const Word& word) {
    mpz_class x;
    mpz_import(x.get_mpz_t(),word.limbs.size(),-1,sizeof(uint32_t),0,0,word.limbs.data());
    return x;
}

void local_controls() {
    Word high, one;
    one.limbs[0] = 1;
    high.limbs.back() = 1u<<31;
    assert(high.top() == 2111);
    try {
        high.accumulate(2,one,1);
        assert(false);
    } catch (const std::overflow_error&) {}
    for (int bit : {0,31,32,63,64,65,2047,2048,2049,2097,2111}) {
        Bits bits{};
        const int pos = span-1-bit;
        bits[pos/8] = uint8_t(1u << (7-pos%8));
        const auto word = Word::read(bits,span-2112,2112);
        assert(word.bit(bit) && word.top() == bit && value(word) == (mpz_class(1)<<bit));
    }
    int good = 0, wrong = 0;
    for (int code = 0; code < 625; ++code) {
        int k = code;
        int carry[5];
        for (int j = 0; j < 4; ++j, k /= 5) carry[j] = k%5-2;
        carry[4] = -carry[0];
        Digits x{}, y{};
        for (int j = 0; j < 4; ++j) {
            const Z delta = C*carry[j+1]-carry[j];
            x[j] = delta/2;
            y[j] = x[j]-delta;
        }
        assert(equivalent(x,y));
        ++good;
        if (carry[0]) {
            x[3] += C*carry[0];
            y[3] -= C*carry[0];
            assert(!equivalent(x,y));
            ++wrong;
        }
    }
    assert(good == 625 && wrong == 500);
}

void controls(Replay& ops, const Bits& data, const Result& expected) {
    const auto endpoint = ops.slots[ops.plan.sample()];
    const int last = ops.events;
    // Three capture events then two row writes for the first transition.
    for (int cut : {1,2,3,4,5,6,7,8,last/2,last-1,last}) {
        try {
            ops.attempt(data,cut);
            assert(false);
        } catch (const Interrupted&) {
            assert(!ops.committed);
        }
        const auto retry = ops.attempt(data);
        assert(ops.committed && ops.slots[ops.plan.sample()] == endpoint);
        assert(retry.odd.limbs == expected.odd.limbs && retry.dyadic.limbs == expected.dyadic.limbs);
    }
    for (Damage mode : {Damage::input, Damage::field, Damage::witness}) {
        try {
            ops.attempt(data,0,mode);
            assert(false);
        } catch (const Rejected&) {
            assert(!ops.committed);
        }
    }
    for (Damage mode : {Damage::zero, Damage::odd, Damage::dyadic}) {
        const unsigned mask = ops.attempt(data,0,mode).mask;
        const unsigned expected_mask = mode == Damage::zero ? 7 : mode == Damage::odd ? 1 : 2;
        assert(mask == expected_mask && !ops.committed);
    }
    Bits changed = data;
    changed.back() ^= 1;
    assert(ops.attempt(changed).mask == 3 && !ops.committed);
    assert(ops.attempt(data).mask == 0 && ops.committed);
}
} // namespace

int main() {
    local_controls();
    Plan plan;
    int adversarial;
    while (std::cin >> plan.buckets >> plan.block >> plan.odd_run >> plan.dyadic_run >> adversarial) {
        if (std::cin.get() != '\n') return 2;
        plan.check();
        Bits data;
        std::vector<Source> samples(plan.interiors()+2);
        if (!std::cin.read(reinterpret_cast<char*>(data.data()),data.size()) ||
            !std::cin.read(reinterpret_cast<char*>(samples.data()),samples.size()*sizeof(Source)))
            return 2;
        Replay ops(plan,samples);
        const auto result = ops.attempt(data);
        if (!ops.committed) return 3;
        const int last = ops.events;
        if (adversarial) controls(ops,data,result);
        std::cout << ops.ordinal << ' ' << ops.squares << ' ' << ops.products << ' '
                  << ops.heads << ' ' << last << ' ' << ops.left_alias << ' ' << ops.right_alias
                  << ' ' << value(result.odd).get_str(16) << ' ' << value(result.dyadic).get_str(16)
                  << ' ' << ops.slots[plan.sample()].get_str(16) << '\n';
    }
    return std::cin.eof() ? 0 : 2;
}
