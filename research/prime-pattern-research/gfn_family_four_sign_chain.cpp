// A single sign, all eleven fields, and a coefficient-wise certificate for dense walks.
#include "gfn_family_four_sign_inverse.h"
#include "gfn_family_four_sign_packed.h"
#include <algorithm>
#include <chrono>
#include <ctime>
#include <iostream>
#include <random>
#include <string>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
using namespace sign_radix;
using namespace sign_inverse;
using Column = std::array<Z, 4>;
using Clock = std::chrono::steady_clock;
constexpr Word denominator = 1000003;

// Evaluate at Y=J^8 in bit-reversed order. The eight coefficients at
// each terminal represent a polynomial modulo J^8 minus that root.
void forward(const Plan& plan, Words& data) {
    for (Word groups = 1; groups < plan.m; groups *= 2) {
        const Word half = data.size()/(2*groups);
        for (Word j = 0; j < groups; ++j) {
            const auto twiddle = plan.normal[groups+j];
            Word *p = data.data()+2*half*j;
            for (Word i = 0; i < half; ++i) {
                const Word a = p[i], b = twiddle.multiply(p[i+half], plan.q);
                p[i] = add(a, b, plan.q);
                p[i+half] = subtract(a, b, plan.q);
            }
        }
    }
}

void terminal(const Plan& plan, Words& data) {
    const Word q = plan.q;
    assert(q < 1104000000); // Eight unreduced products fit in 64 bits.
    for (Word t = 0; t < plan.m; ++t) {
        Word *p = data.data()+width*t;
        uint64_t sums[2*width] = {};
        for (Word i = 0; i < width; ++i) {
            sums[2*i] += uint64_t(p[i])*p[i];
            for (Word j = i+1; j < width; ++j)
                sums[i+j] += 2ULL*p[i]*p[j];
        }
        const auto root = plan.normal[plan.m/2+t/2];
        for (Word i = 0; i < width; ++i) {
            const Word lo = sums[i] % q;
            const Word hi = root.multiply(sums[i+width] % q, q);
            p[i] = (t&1) ? subtract(lo, hi, q) : add(lo, hi, q);
        }
    }
}

Column action(const Column& v) {
    return {v[1]-v[3], v[0]+v[2], v[1]+v[3], v[2]-v[0]};
}

void wrap(Column& v) {
    std::rotate(v.begin(), v.end()-1, v.end());
    v.front() = -v.front();
}

struct Fraction {
    Z p = 1, d = denominator;

    void advance(bool bit) {
        p *= p;
        if (bit) p *= 3;
        d *= d;
    }
};

Element reduce(const Element& value) {
    return {residue(value.real, denominator), residue(value.radical, denominator)};
}

// Solve (Delta-J)z = seed modulo d by a finite geometric series.
// Center the solution and emit (seed-(Delta-J)z)/d in the integer ring.
Vec start(const Label& label, int n, int sign) {
    const int j = n/4;
    const Element radix = reduce(label.radix);
    Element den = radix;
    for (int step = 1; step < n; step *= 2)
        den = reduce(product(den, den));
    den.real += 1;
    const Word scalar = residue(norm(den), denominator);
    const Word inverse_norm = power(scalar, denominator-2, denominator);
    assert(uint64_t(scalar)*inverse_norm % denominator == 1);
    Element value = reduce(product(label.seed, {den.real*inverse_norm, -den.radical*inverse_norm}));
    std::vector<int> z(n);
    for (int i = n-1; i >= 0; --i) {
        z[i] += value.real.get_si();
        const int b = sign*value.radical.get_si();
        z[(i+j)%n] += i+j < n ? b : -b;
        z[(i+3*j)%n] += i+3*j < n ? -b : b;
        value = reduce(product(value, radix));
    }
    const int d = denominator;
    for (int& v : z) {
        v %= d;
        if (v > d/2) v -= d;
        if (v < -d/2) v += d;
    }
    Vec result(n);
    int dense = 0;
    for (int i = 0; i < n; ++i) {
        const int w = (i < j ? -z[i+3*j] : z[i-j])-(i < 3*j ? -z[i+j] : z[i-3*j]);
        const int prev = i ? z[i-1] : -z.back();
        Z v = prev-label.radix.real*z[i]-label.radix.radical*(sign*w);
        if (i == 0) v += label.seed.real;
        if (i == j) v += sign*label.seed.radical;
        if (i == 3*j) v -= sign*label.seed.radical;
        assert(v % d == 0);
        result[i] = v/d;
        dense += abs(result[i]) >= (Z(1) << 140);
    }
    assert(10*dense > 9*n);
    return result;
}

// Construct a witness to D*digits-p*seed = (Delta-J)w. Rounding only
// proposes w. The subsequent exact polynomial identity decides acceptance.
bool certificate(const Label& label, int sign, const Vec& digits, const Fraction& f) {
    const int n = digits.size(), j = n/4;
    const auto& delta = label.radix;
    const Z den = norm(delta);
    const Z half = den/2;
    const Z bound = delta.real+2*delta.radical+2;
    Vec w(n);
    Z s, numerator;
    const Z a = f.p*label.seed.real, b = f.p*label.seed.radical;
    for (int i = 0; i < n; ++i) {
        if (abs(digits[i]) > bound) return false;
        root(s, digits, i, j);
        numerator = f.d*(delta.real*digits[i]-sign*delta.radical*s);
        if (i == 0) numerator -= delta.real*a-2*delta.radical*b;
        if (i == j || i == 3*j)
            numerator -= (i == j ? sign : -sign)*(delta.real*b-delta.radical*a);
        numerator += half;
        mpz_fdiv_q(w[i].get_mpz_t(), numerator.get_mpz_t(), den.get_mpz_t());
    }
    for (int i = 0; i < n; ++i) {
        root(s, w, i, j);
        Z check = delta.real*w[i]+sign*delta.radical*s-f.d*digits[i];
        if (i) check -= w[i-1];
        else check += w.back();
        if (i == 0) check += a;
        if (i == j) check += sign*b;
        if (i == 3*j) check -= sign*b;
        if (check != 0) return false;
    }
    return true;
}

Vec direct_square(const Label& label, int sign, const Vec& digits) {
    const int n = digits.size();
    Vec square(n), weighted(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (i+j < n) square[i+j] += digits[i]*digits[j];
            else square[i+j-n] -= digits[i]*digits[j];
        }
    }
    Z s;
    for (int i = 0; i < n; ++i) {
        root(s, square, i, n/4);
        weighted[i] = label.weight.real*square[i]+sign*label.weight.radical*s;
    }
    return weighted;
}

class Kernel {
    const Lift& lift;
    const int n, j, sign;
    const Label& weighted;
    Reciprocal recip;
    std::vector<Plan> plans;
    Packed conversion;
    std::array<Twiddle, 11> regular_scale, packed_scale;
    bool packed = false;
    Images fields;
    std::vector<uint16_t> draws;
    std::vector<uint8_t> parity;

    void recover(Z& value, int i, int k) const {
        bool bit = parity[i];
        if (k == 1) bit ^= parity[(i+j)%n] ^ parity[(i+3*j)%n];
        if (packed) {
            conversion.recover(value, fields, i, bit);
        } else {
            value = 0;
            for (size_t h = 0; h < fields.size(); ++h)
                mpz_addmul_ui(value.get_mpz_t(), lift.idempotent[h].get_mpz_t(), fields[h][i]);
            mpz_mod(value.get_mpz_t(), value.get_mpz_t(), lift.modulus.get_mpz_t());
            if (odd(value) != bit) value -= lift.modulus;
        }
        assert(abs(value) <= lift.limit);
    }

public:
    Z peak = 0;

    Kernel(const Lift& lift, int n, int sign, const Label& label) :
        lift(lift), n(n), j(n/4), sign(sign), weighted(label), recip(label.radix, lift.bits),
        conversion(lift), draws(n), parity(n) {
        for (size_t h = 0; h < fields.size(); ++h) {
            Word q = lift.fields[h];
            plans.emplace_back(q, n, sign, label.k);
            regular_scale[h] = plans.back().normalization;
            packed_scale[h] = Twiddle::make(regular_scale[h].multiply(conversion.scales[h], q), q);
        }
        for (auto& f : fields) f.resize(n);
        std::mt19937 gen(202612240u+n);
        for (auto& x : draws) x = gen() & 65535;
    }

    void use_packed(bool enabled) {
        packed = enabled;
        for (size_t h = 0; h < plans.size(); ++h)
            plans[h].normalization = packed ? packed_scale[h] : regular_scale[h];
    }

    void step(Vec& digits, Method arm, bool multiply, const Vec* direct = nullptr) {
        const int k = arm == plain ? 0 : weighted.k;
        for (int i = 0; i < n; i += 2)
            parity[i] = odd(digits[i/2]) ^ odd(digits[i/2+n/2]);
        if (packed) {
            for (int i = 0; i < n; ++i) conversion.project(digits[i], fields, i);
        }
        for (size_t h = 0; h < fields.size(); ++h) {
            const Plan& plan = plans[h];
            Words& data = fields[h];
            if (!packed) {
                for (int i = 0; i < n; ++i) data[i] = residue(digits[i], plan.q);
            }
            forward(plan, data);
            terminal(plan, data);
            const Word extra = apply(arm, plan, data);
            assert(extra == (arm == plain ? 0u : arm == immediate ? Word(n/2) : 32u));
        }

        // Each column contains all the positions mixed by W. Only a
        // delayed reciprocal and one preceding carry cross a column edge.
        Column x, z, previous, delayed;
        Z offset;
        const auto& radix = weighted.radix;
        for (int t = -2; t < j; ++t) {
            const int column = t < 0 ? j+t : t;
            if (t == 0) {
                wrap(previous);
                wrap(delayed);
            }
            for (int r = 0; r < 4; ++r) {
                const int i = column+r*j;
                recover(x[r], i, k);
                if (direct) assert(x[r] == (*direct)[i]);
                if (mpz_cmpabs(x[r].get_mpz_t(), peak.get_mpz_t()) > 0) peak = abs(x[r]);
                if (multiply) x[r] *= 3;
            }
            Column w = action(x);
            for (int r = 0; r < 4; ++r) {
                if (sign < 0) w[r] = -w[r];
                offset = 2u*draws[column+r*j]+1;
                offset <<= lift.bits-17;
                z[r] = recip.first*x[r]+recip.root_first*w[r]+offset+delayed[r];
                z[r] >>= lift.bits;
                delayed[r] = recip.second*x[r]+recip.root_second*w[r];
            }
            if (t >= 0) {
                const Column u = action(z);
                for (int r = 0; r < 4; ++r)
                    digits[column+r*j] = x[r]-radix.real*z[r]-sign*radix.radical*u[r]+previous[r];
            }
            previous.swap(z);
        }
    }
};

constexpr std::array<int, 2> bits = {1, 0};

void boundaries(const Lift& lift) {
    Packed conversion(lift);
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(202612241u);
    Images images;
    for (auto& f : images) f.resize(1);
    const Z cap = (Z(1) << 162)-1;
    Vec examples{0, 1, -1, cap, -cap};
    for (int j = 27; j < 162; j += 27) {
        for (int offset : {-1, 0, 1}) {
            const Z value = (Z(1) << j)+offset;
            examples.push_back(value);
            examples.push_back(-value);
        }
    }
    for (int j = 0; j < 4096; ++j) examples.push_back(rng.get_z_range(2*cap+1)-cap);
    for (const auto& value : examples) {
        conversion.project(value, images, 0);
        for (size_t h = 0; h < images.size(); ++h)
            assert(images[h][0] == residue(value, lift.fields[h]));
    }

    const Z& limit = lift.limit;
    examples = {0, 1, -1, limit, -limit, limit-1, 1-limit};
    for (int j = 0; j < 4096; ++j) examples.push_back(rng.get_z_range(2*limit+1)-limit);
    size_t aliases = 0;
    for (const auto& value : examples) {
        for (size_t h = 0; h < images.size(); ++h)
            images[h][0] = residue(value*conversion.scales[h], lift.fields[h]);
        Z decoded;
        conversion.recover(decoded, images, 0, odd(value));
        assert(decoded == value);
        conversion.recover(decoded, images, 0, !odd(value));
        // The wrong parity gives an adjacent lift. Its magnitude alone
        // can pass the guard, so compare it to the exact coefficient.
        assert(abs(decoded-value) == lift.modulus);
        aliases += abs(decoded) <= limit;
    }
    assert(aliases > 0 && aliases < examples.size());
    std::cout << "aliases " << aliases << " " << examples.size() << std::endl;
}

struct Timing {
    std::clock_t cpu = 0;
    int64_t wall = 0;
};

void verify_walk(Kernel& kernel, const Label& label, int sign, Method arm,
                 Vec& digits, Timing* timing = nullptr) {
    Fraction f;
    assert(certificate(label, sign, digits, f));
    for (int bit : bits) {
        Vec direct;
        if (digits.size() <= 256) direct = direct_square(label, sign, digits);
        const auto cpu = std::clock();
        const auto begin = Clock::now();
        kernel.step(digits, arm, bit, direct.empty() ? nullptr : &direct);
        const auto end = Clock::now();
        if (timing) {
            timing->cpu += std::clock()-cpu;
            timing->wall += std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count();
        }
        f.advance(bit);
        assert(certificate(label, sign, digits, f));
        // A corrupt word must fail the full identity.
        const size_t position = bit ? digits.size()/3 : digits.size()-1;
        ++digits[position];
        assert(!certificate(label, sign, digits, f));
        --digits[position];
        if (timing)
            std::cout << "verified " << digits.size() << " " << label.x << " " << sign << " "
                      << label.k << " " << bit << " " << f.p << " " << f.d << std::endl;
    }
}

void compare(const Lift& lift, const Label& label, int n, int sign, bool time) {
    const Label control(label.x, label.y, 0);
    Kernel kernel(lift, n, sign, label);
    const Vec origin = start(control, n, sign);
    const Vec scaled = start(label, n, sign);
    Vec reference = origin, expected = scaled, test = scaled;
    verify_walk(kernel, control, sign, plain, reference);
    verify_walk(kernel, label, sign, immediate, expected);
    verify_walk(kernel, label, sign, deferred, test);
    assert(test == expected);
    kernel.use_packed(true);
    for (auto arm : {plain, immediate, deferred}) {
        test = arm == plain ? origin : scaled;
        verify_walk(kernel, arm == plain ? control : label, sign, arm, test);
        assert(test == (arm == plain ? reference : expected));
    }
    if (!time) return;
    std::array<Method, 3> order = {plain, immediate, deferred};
    int trial = 0;
    do {
        for (auto arm : order) {
            for (int i = 0; i < 2; ++i) {
                bool packed = (trial+i+(sign < 0)) % 2;
                kernel.use_packed(packed);
                test = arm == plain ? origin : scaled;
                auto cpu = std::clock();
                auto begin = Clock::now();
                for (int bit : bits) kernel.step(test, arm, bit);
                auto end = Clock::now();
                auto elapsed = std::clock()-cpu;
                assert(test == (arm == plain ? reference : expected));
                auto wall = std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count();
                std::cout << "sample " << n << " " << label.x << " " << sign << " " << trial
                          << " " << arm << " " << packed << " " << elapsed << " " << wall << '\n';
            }
        }
        ++trial;
    } while (std::next_permutation(order.begin(), order.end()));
    assert(trial == 6);
}

void physical(const Lift& lift, const Label& label, int sign, bool reversed) {
    const auto cpu = std::clock();
    const auto begin = Clock::now();
    Kernel kernel(lift, target, sign, label);
    const auto end = Clock::now();
    const auto setup = std::clock()-cpu;
    std::cout << "setup " << setup << " "
              << std::chrono::duration_cast<std::chrono::nanoseconds>(end-begin).count() << std::endl;
    std::vector<Stored> expected;
    for (int trial = 0; trial < 4; ++trial) {
        const bool packed = (trial == 1 || trial == 2) != reversed;
        kernel.use_packed(packed);
        Vec digits = start(label, target, sign);
        Timing elapsed;
        verify_walk(kernel, label, sign, deferred, digits, &elapsed);
        if (trial == 0) {
            expected.reserve(target);
            for (const auto& digit : digits) expected.push_back(save(digit));
        } else {
            for (Word i = 0; i < target; ++i) assert(expected[i] == save(digits[i]));
        }
        std::cout << "target " << trial << " " << packed << " " << elapsed.cpu
                  << " " << elapsed.wall << std::endl;
    }
    std::cout << "peak " << kernel.peak << " " << lift.modulus << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    const bool check = argc == 2;
    assert(argc == 1 || (check && std::string(argv[1]) == "--check"));
    Fields fields;
    for (auto& q : fields) std::cin >> q;
    Lift lift(fields, false);
    boundaries(lift);
    int tx, ts, reverse, secondary;
    std::cin >> tx >> ts >> reverse >> secondary;
    assert(std::cin && (ts == -1 || ts == 1));
    assert((reverse == 0 || reverse == 1) && (secondary == 0 || secondary == 1));
    std::vector<Label> cases;
    int x, y, k, both;
    int tests = 0;
    while (std::cin >> x >> y >> k >> both) {
        // k=0 labels also supply a synthetic weighted short control.
        Label label(x, y, std::max(k, 1));
        for (int sign : {1, -1}) {
            for (int n : {64, 128, 256}) {
                compare(lift, label, n, sign, false);
                ++tests;
            }
        }
        if (k > 0 && both) cases.push_back(label);
    }
    assert(tests == 48 && cases.size() == 4);
    std::cout << "short " << tests << " " << CLOCKS_PER_SEC << std::endl;
    if (check) return 0;
    if (!secondary) {
        for (int n : {4096, 32768})
            for (const auto& label : cases)
                for (int sign : {1, -1})
                    compare(lift, label, n, sign, true);
    }
    auto selected = std::find_if(cases.begin(), cases.end(), [tx](const Label& a){ return a.x == tx; });
    assert(selected != cases.end() && selected->k == (secondary ? 1 : 2));
    physical(lift, *selected, ts, reverse);
}
