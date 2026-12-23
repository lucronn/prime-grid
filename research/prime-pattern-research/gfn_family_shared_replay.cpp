// Host replay of the real tiled carry and the four-span scheduler.
// Use a short ordinary NTT and restore the physical fold's private scale.
#include "gfn_family_shared_backend.cuh"
#include "gfn_family_shared_compare.h"
#include "gfn_discovery_ordinary_ntt.cuh"
#include "gfn_family_shared_rows.h"
#include <cassert>
#include <iostream>
#include <vector>

namespace {
using namespace shared_rows;
namespace wide = shared_wide;
namespace crt = ordinary_carry;
namespace ref = ordinary_ntt::detail;
namespace plan = ordinary_constants;
using ref::U;
using ref::W;
using Big = mpz_class;
using Image = std::vector<U>;
constexpr int n = 8;
const Big base(plan::radix);
const Big bound = 3*base/2;
const ordinary_compare::detail::Lift lift(plan::primes, nullptr, bound);

Big modulus(int count) {
    Big power;
    mpz_pow_ui(power.get_mpz_t(), base.get_mpz_t(), count);
    return power+1;
}
const Big ring = modulus(n);

void set_digit(Image& out, int pos, const Big& value) {
    const auto count = out.size()/12;
    for (int j = 0; j < 12; ++j)
        out[j*count+pos] = mpz_fdiv_ui(value.get_mpz_t(), plan::primes[j]);
}

Image encode(Big x) {
    assert(0 <= x && x < ring);
    Image out(n*12);
    if (x == ring-1) {
        set_digit(out, 0, -1);
        return out;
    }
    for (int i = 0; i < n; ++i) {
        set_digit(out, i, x%base);
        x /= base;
    }
    assert(x == 0);
    return out;
}

Big evaluate(const Image& data, const Big& mod = ring) {
    const int count = int(data.size()/12);
    Big x, digit;
    for (int i = count-1; i >= 0; --i) {
        lift.read(digit, data.data()+i, count);
        x = x*base+digit;
    }
    mpz_mod(x.get_mpz_t(), x.get_mpz_t(), mod.get_mpz_t());
    return x;
}

std::array<U,12> scales;
long coefficients = 0;

Image carry(const Image& raw, U factor, bool negative_controls = false) {
    const int count = int(raw.size()/12);
    Image scaled(raw.size()), expected(raw.size()), actual(raw.size());
    for (int j = 0; j < 12; ++j)
        for (int i = j*count; i < (j+1)*count; ++i)
            scaled[i] = U(W(raw[i])*scales[j]%plan::primes[j]);
    std::vector<crt::I> scratch(crt::stride*count);
    for (int i = 0; i < count; ++i)
        crt::split(raw.data(), scratch.data(), count, i, factor);
    for (int i = 0; i < count; ++i)
        crt::join(scratch.data(), expected.data(), count, i);

    std::array<crt::I, crt::stride*wide::pitch> tile;
    for (int start = 0; start < count; start += wide::lanes) {
        const int active = std::min(wide::lanes, count-start);
        for (int slot = 0; slot < active+2; ++slot) {
            const int pos = (start+slot+count-2)%count;
            wide::split(scaled.data(), count, pos, factor, tile.data(), slot);
            for (int k = 0; k < crt::stride; ++k)
                assert(tile[k*wide::pitch+slot] == scratch[k*count+pos]);
        }
        for (int lane = 0; lane < active; ++lane)
            wide::join(tile.data(), lane, actual.data(), count, start+lane);
        if (negative_controls) {
            for (int offset : {2*crt::limbs*wide::pitch, crt::limbs*wide::pitch+1}) {
                ++tile[offset];
                wide::join(tile.data(), 0, actual.data(), count, start);
                assert(actual[start] != expected[start]);
                --tile[offset];
            }
            wide::join(tile.data(), 0, actual.data(), count, start);
            wide::split(raw.data(), count, start, factor, tile.data(), 2);
            wide::join(tile.data(), 0, actual.data(), count, start);
            assert(actual[start] != expected[start]);
            wide::split(scaled.data(), count, start, factor, tile.data(), 2);
            wide::join(tile.data(), 0, actual.data(), count, start);
        }
    }
    assert(expected == actual);
    coefficients += count;
    return actual;
}

void extremes() {
    constexpr int count = 3*wide::lanes;
    const Big limit = plan::length*bound*bound;
    const Big half = base/2, middle = base*half;
    const std::vector<Big> values = {
        limit, limit-1, half-1, half, half+1, middle-1, middle, middle+1,
        1, 0, -limit, 1-limit, -half-1, -half, 1-half, -middle-1, -middle, 1-middle, -1
    };
    Image raw(count*12);
    Big polynomial;
    for (int i = count-1; i >= 0; --i) {
        const Big& x = i%wide::lanes == 0 ? values[8] : values[i%values.size()];
        set_digit(raw, i, x);
        polynomial = polynomial*base+x;
    }
    const Big mod = modulus(count);
    for (U factor : {1u, 3u}) {
        Big wanted = polynomial*factor;
        mpz_mod(wanted.get_mpz_t(), wanted.get_mpz_t(), mod.get_mpz_t());
        assert(evaluate(carry(raw, factor, true), mod) == wanted);
    }
}

void equality_controls() {
    const Image zero = encode(0);
    for (int i = 0; i < n; ++i) {
        for (int sign : {-1, 1}) {
            Image alt = zero;
            set_digit(alt, i, sign*base);
            set_digit(alt, (i+1)%n, i == n-1 ? sign : -sign);
            assert(evaluate(alt) == 0 && shared_equality::same(zero.data(), alt.data(), n));
        }
    }
    // Incoming carry 1, then 3 until the last digit sends -1 back.
    Image x = zero, y = zero;
    for (int i = 0; i < n-1; ++i) {
        set_digit(x, i, bound);
        set_digit(y, i, (i ? 3 : 1)-bound);
    }
    set_digit(x, n-1, -base);
    set_digit(y, n-1, 3);
    assert(evaluate(x) == evaluate(y));
    assert(shared_equality::same(x.data(), y.data(), n));
    assert(shared_equality::same(y.data(), x.data(), n));
    Image minus = encode(ring-1);
    Image other = zero;
    set_digit(other, n-1, base);
    assert(shared_equality::same(minus.data(), other.data(), n));
    assert(!shared_equality::same(minus.data(), zero.data(), n));
    auto invalid = [&](const Image& bad) {
        try {
            shared_equality::same(zero.data(), bad.data(), n);
            assert(false);
        } catch (const std::runtime_error&) {}
    };
    for (int j = 0; j < 12; ++j) {
        Image bad = encode(5);
        bad[(j+1)*n-1] = plan::primes[j];
        invalid(bad);
        bad[(j+1)*n-1] = 1;
        invalid(bad);
    }
    for (int sign : {-1, 1}) {
        Image bad = encode(5);
        set_digit(bad, n-1, sign*(bound+1));
        invalid(bad);
    }
    invalid(zero);
}

std::array<ref::Roots<n>, 12> tables;
Image convolution(Image x, Image y) {
    for (int j = 0; j < 12; ++j) {
        const auto& t = tables[j];
        auto* a = x.data()+j*n;
        auto* b = y.data()+j*n;
        for (auto* plane : {a, b}) {
            for (int i = 0; i < n/2; ++i) t.twist<false>(plane, i);
            for (int h = n/2; h; h /= 2)
                for (int i = 0; i < n/2; ++i) t.butterfly<false>(plane, h, i);
        }
        for (int i = 0; i < n; ++i) a[i] = U(W(a[i])*b[i]%t.q);
        for (int h = 1; h < n; h *= 2)
            for (int i = 0; i < n/2; ++i) t.butterfly<true>(a, h, i);
        for (int i = 0; i < n/2; ++i) t.twist<true>(a, i);
    }
    return x;
}

struct Interrupted {};
struct Engine {
    std::array<Image, slots> images;
    std::array<Big, slots> values;
    int squares = 0, products = 0, copies = 0, stop = 0;
    bool decided = false;

    void write(int dst, Image data, const Big& reference) {
        assert(dst >= joint && dst < slots);
        assert(evaluate(data) == reference);
        values[dst] = reference;
        images[dst] = std::move(data);
        if (squares+products+copies == stop) {
            images[dst][0] ^= 1;
            throw Interrupted{};
        }
    }
    void multiply(int dst, int a, int b) {
        ++products;
        write(dst, carry(convolution(images[a], images[b]), 1), values[a]*values[b]%ring);
    }
    void square(int dst, bool triple) {
        ++squares;
        const U factor = triple ? 3 : 1;
        write(dst, carry(convolution(images[dst], images[dst]), factor),
              factor*values[dst]*values[dst]%ring);
    }
    void copy(int dst, int src) {
        ++copies;
        write(dst, images[src], values[src]);
    }
    void three(int dst) {
        ++copies;
        write(dst, encode(3), 3);
    }
    bool same(int a, int b) {
        assert(a == result && b == end4 && !decided);
        bool equal = shared_equality::same(images[a].data(), images[b].data(), n);
        assert(equal == (values[a] == values[b]));
        decided = true;
        return equal;
    }
    void restart(int cut) {
        squares = products = copies = 0;
        stop = cut;
        decided = false;
        // Stale scratch must be overwritten without an initial clear.
        for (int i = joint; i < slots; ++i) {
            images[i].assign(12*n, UINT32_MAX);
            values[i] = -1;
        }
    }
};

Big integer(const Word& word) {
    Big value;
    mpz_import(value.get_mpz_t(), word.limbs.size(), -1, sizeof(uint32_t), 0, 0, word.limbs.data());
    return value;
}

void replay(int scenario) {
    std::array<Word,4> terms;
    for (auto& term : terms) {
        Bits bits;
        if (!std::cin.read(reinterpret_cast<char*>(bits.data()), bits.size()))
            throw std::runtime_error("truncated correction");
        term = corrections(bits).weighted;
    }
    auto number = []() -> Big {
        std::string line;
        if (!std::getline(std::cin, line)) throw std::runtime_error("truncated fixture");
        return Big(line, 16);
    };
    for (const auto& term : terms) assert(integer(term) == number());
    Engine ops;
    for (int i = 0; i < joint; ++i) {
        ops.values[i] = number();
        assert(ops.values[i] != 0);
        ops.images[i] = encode(ops.values[i]);
    }
    const auto original = ops.images;
    auto frozen = [&] {
        assert(std::equal(original.begin(), original.begin()+joint, ops.images.begin()));
    };
    if (scenario == 0) {
        ops.restart(0);
        ops.copy(low, record1);
        ops.multiply(low, record2, low);
        ops.multiply(high, record2, record1);
        assert(ops.images[low] == ops.images[high]);
        ops.restart(1700);
        try {
            compare(ops, terms);
            assert(false);
        } catch (const Interrupted&) {
            assert(!ops.decided);
            frozen();
        }
    }
    ops.restart(0);
    assert(compare(ops, terms) && ops.decided);
    assert(ops.squares == (scenario == 2 ? 3123 : 3534));
    assert(ops.products == (scenario == 2 ? 77 : 78) && ops.copies == 11);
    frozen();
    if (scenario == 0) {
        ops.restart(0);
        ops.values[end4] = (ops.values[end4]+1)%ring;
        ops.images[end4] = encode(ops.values[end4]);
        assert(!compare(ops, terms) && ops.decided);
        ops.images[end4] = original[end4];
        frozen();
    }
}
} // namespace

int main() {
    for (int j = 0; j < 12; ++j) {
        tables[j].prepare(plan::primes[j]);
        scales[j] = ref::power(4096, plan::primes[j]-2, plan::primes[j]);
    }
    extremes();
    equality_controls();
    for (int i = 0; i < 3; ++i) replay(i);
    assert(std::cin.peek() == EOF);
    std::cout << plan::multiplier << ' ' << base << ' ' << coefficients << '\n';
}
