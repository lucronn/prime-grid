// Two sign projections of the same public prime search. Use a single host thread.
#include "gfn_dither_ntt.h"
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This replay requires assertions.
#endif

namespace {
using Z = mpz_class;
using Vec = std::vector<Z>;
using U = uint32_t;
using Fields = std::array<U, 11>;
using Clock = std::chrono::steady_clock;

struct Planes {
    std::array<Vec, 2> data;
    explicit Planes(int n) : data{Vec(n), Vec(n)} {}
    Vec& operator[](int i) { return data[i]; }
    const Vec& operator[](int i) const { return data[i]; }
};

struct Element {
    Z real, radical;
};

Element product(const Element& a, const Element& b) {
    return {a.real*b.real+2*a.radical*b.radical, a.real*b.radical+a.radical*b.real};
}

Element repeated_square(Element value, int exponent) {
    assert(exponent > 0 && !(exponent & (exponent-1)));
    for (; exponent > 1; exponent /= 2)
        value = product(value, value);
    return value;
}

Z norm(const Element& v) {
    return v.real*v.real-2*v.radical*v.radical;
}

struct Label {
    int x, y, k;
    Element radix, weight{1, 0}, seed{1, 0};

    Label(int x, int y, int k) : x(x), y(y), k(k), radix(repeated_square({x, y}, 8)) {
        for (int i = 0; i < k; ++i) {
            weight = product(weight, {-1, 1});
            seed = product(seed, {1, 1});
        }
        Element check = product(weight, seed);
        assert(check.real == 1 && check.radical == 0 && norm(radix) > 0);
    }
};

// Return W f where W=J^j-J^(3j), at one position, including the negative wrap.
void root(Z& out, const Vec& f, int i, int j) {
    const Z& a = f[i >= j ? i-j : i+3*j];
    const Z& b = f[i >= 3*j ? i-3*j : i+j];
    if (i < j)
        out = b-a;
    else if (i < 3*j)
        out = a+b;
    else
        out = a-b;
}

U residue(const Z& a, U q) {
    return U(mpz_fdiv_ui(a.get_mpz_t(), q));
}

bool odd(const Z& a) {
    return mpz_odd_p(a.get_mpz_t());
}

struct Lift {
    Fields fields;
    Z modulus = 1;
    std::array<Z, 11> idempotent;
    int bits;
    Z limit;

    Lift(const Fields& primes, bool coupled) : fields(primes) {
        for (U q : fields) modulus *= q;
        for (size_t i = 0; i < fields.size(); ++i) {
            const U q = fields[i];
            Z cofactor = modulus / q;
            U scale = residue(cofactor, q);
            if (coupled) scale = (2ULL*scale)%q;
            idempotent[i] = cofactor*dither_ntt::detail::power(scale, q-2, q);
            assert(residue(idempotent[i]*(coupled ? 2 : 1), q) == 1);
        }
        bits = int(mpz_sizeinbase(modulus.get_mpz_t(), 2))+24;
        limit = (995*modulus-1)/1000;
    }
};

// The reciprocal projection uses the same four fixed-point constants on both paths.
struct Reciprocal {
    Z first, root_first, second, root_second;

    Reciprocal(const Element& radix, int bits) {
        Z den = norm(radix);
        auto nearest = [bits](const Z& value, const Z& divisor) -> Z {
            Z shifted = (value << bits)+divisor/2;
            Z result;
            mpz_fdiv_q(result.get_mpz_t(), shifted.get_mpz_t(), divisor.get_mpz_t());
            assert(2*abs(result*divisor-(value << bits)) <= divisor);
            return result;
        };
        first = nearest(radix.real, den);
        root_first = nearest(-radix.radical, den);
        Element twice = product(radix, radix);
        second = nearest(twice.real, den*den);
        root_second = nearest(-twice.radical, den*den);
    }
};

template<bool Coupled>
class Walk {
    int level, n, j;
    const Label& label;
    const Lift& lift;
    Reciprocal inverse;
    Planes digits, lifted, raw, pending, delayed, offset, source;
    std::vector<U> buffer;
    std::array<std::vector<U>, 2> parity;

    void s_action(Z& value, const Planes& f, int lane, int i) const {
        root(value, f[Coupled ? 1-lane : lane], i, j);
        if (!Coupled && lane == 1)
            value = -value;
    }

    void encode() {
        // In characteristic two only the two diagonal terms contribute at even slots.
        for (int i = 0; i < n; ++i) {
            if constexpr (Coupled) {
                source[0][i] = digits[0][i]+digits[1][i];
                source[1][i] = digits[0][i]-digits[1][i];
            }
        }
        const Planes& input = Coupled ? source : digits;
        for (int lane = 0; lane < 2; ++lane) {
            for (int i = 0; i < n; i += 2) {
                parity[lane][i] = (Coupled && lane == 1) ? 0 :
                    odd(input[lane][i/2]) ^ odd(input[lane][i/2+n/2]);
            }
        }
    }

    void transform() {
        const Planes& input = Coupled ? source : digits;
        for (int lane = 0; lane < 2; ++lane) {
            Vec& total = lifted[lane];
            for (auto& value : total) value = 0;
            for (size_t field = 0; field < lift.fields.size(); ++field) {
                const U q = lift.fields[field];
                for (int i = 0; i < n; ++i)
                    buffer[i] = residue(input[lane][i], q);
                dither_ntt::square(buffer.data(), q, level);
                for (int i = 0; i < n; ++i)
                    mpz_addmul_ui(total[i].get_mpz_t(), lift.idempotent[field].get_mpz_t(), buffer[i]);
            }
        }
        if constexpr (Coupled) {
            for (int i = 0; i < n; ++i) {
                Z& x = lifted[0][i];
                Z& y = lifted[1][i];
                x += y;
                y = x-2*y;
            }
        }
    }

    void recover() {
        Z value, w;
        for (int lane = 0; lane < 2; ++lane) {
            const auto& other = parity[Coupled ? 1-lane : lane];
            for (int i = 0; i < n; ++i) {
                bool bit = parity[lane][i];
                if (label.k == 0) {
                    value = lifted[lane][i];
                } else {
                    s_action(w, lifted, lane, i);
                    if (label.k == 1) {
                        value = w-lifted[lane][i];
                        bit ^= other[(i+j)%n] ^ other[(i+3*j)%n];
                    } else {
                        assert(label.k == 2);
                        value = 3*lifted[lane][i]-2*w;
                    }
                }
                Z& out = raw[lane][i];
                mpz_mod(out.get_mpz_t(), value.get_mpz_t(), lift.modulus.get_mpz_t());
                if (odd(out) != bit) out -= lift.modulus;
                assert(abs(out) <= lift.limit);
            }
        }
    }

    void apply_bits(int flags) {
        const int minus = flags&1;
        const int plus = flags>>1;
        if (flags == 0) return;
        if (Coupled && minus != plus) {
            for (int i = 0; i < n; ++i) {
                Z& a = raw[0][i];
                Z& b = raw[1][i];
                Z& original = source[0][i];
                original = a;
                if (minus) {
                    a = 2*a+b;
                    b = 2*b+original;
                } else {
                    a = 2*a-b;
                    b = 2*b-original;
                }
            }
        } else {
            if (minus) for (Z& z : raw[0]) z *= 3;
            if (plus) for (Z& z : raw[1]) z *= 3;
        }
    }

    void carry() {
        Z w;
        for (int lane = 0; lane < 2; ++lane) {
            for (int i = 0; i < n; ++i) {
                s_action(w, raw, lane, i);
                const Z& x = raw[lane][i];
                pending[lane][i] = inverse.first*x+inverse.root_first*w+offset[lane][i];
                delayed[lane][i] = inverse.second*x+inverse.root_second*w;
            }
        }
        for (int lane = 0; lane < 2; ++lane) {
            auto& z = pending[lane];
            z.front() -= delayed[lane].back();
            for (int i = 1; i < n; ++i) z[i] += delayed[lane][i-1];
            for (Z& value : z) value >>= lift.bits;
        }
        const auto& radix = label.radix;
        for (int lane = 0; lane < 2; ++lane) {
            const auto& z = pending[lane];
            for (int i = 0; i < n; ++i) {
                s_action(w, pending, lane, i);
                Z& digit = digits[lane][i];
                digit = raw[lane][i]-radix.real*z[i]-radix.radical*w;
                if (i) digit += z[i-1];
                else digit -= z.back();
            }
        }
    }

public:
    Walk(int level, const Label& label, const Lift& lift) :
        level(level), n(1 << level), j(n/4), label(label), lift(lift),
        inverse(label.radix, lift.bits), digits(n), lifted(n), raw(n), pending(n),
        delayed(n), offset(n), source(n), buffer(n), parity{std::vector<U>(n), std::vector<U>(n)} {
        assert(level >= 2 && level <= 19);
        std::mt19937 rng(202612234u+level);
        for (int lane = 0; lane < 2; ++lane) {
            for (auto& draw : offset[lane]) {
                draw = (2*(rng()&65535u)+1);
                draw <<= lift.bits-17;
            }
        }
    }

    void enter(const Planes& initial) {
        if constexpr (Coupled) {
            for (int i = 0; i < n; ++i) {
                digits[0][i] = (initial[0][i]+initial[1][i]) >> 1;
                digits[1][i] = (initial[0][i]-initial[1][i]) >> 1;
            }
        } else {
            digits = initial;
        }
    }

    void step(int flags) {
        encode();
        transform();
        recover();
        apply_bits(flags);
        carry();
    }

    void leave(Planes& out) const {
        if constexpr (Coupled) {
            for (int i = 0; i < n; ++i) {
                out[0][i] = digits[0][i]+digits[1][i];
                out[1][i] = digits[0][i]-digits[1][i];
            }
        } else {
            out = digits;
        }
    }
};

// Independent verification in Z[sqrt(2)]. General ideal membership also works
// when a sign quotient has smaller characteristic than its integer norm.
Element evaluate(const Vec& data, Element radix) {
    std::vector<Element> terms(data.size());
    for (size_t i = 0; i < data.size(); ++i)
        terms[i].real = data[i];
    for (size_t width = data.size(); width > 1; width /= 2) {
        for (size_t i = 0; i < width/2; ++i) {
            Element right = product(terms[2*i+1], radix);
            terms[i].real = terms[2*i].real+right.real;
            terms[i].radical = terms[2*i].radical+right.radical;
        }
        if (width > 2) radix = product(radix, radix);
    }
    return terms.front();
}

struct Oracle {
    Element generator, correct;
    Z p, exponent;

    Oracle(const Label& label, int n, int sign, const Vec& initial) {
        Element x = repeated_square(label.radix, n/4);
        generator = product(x, x);
        generator.real += 1+2*sign*x.radical;
        generator.radical += sign*x.real;
        p = norm(generator);
        assert(p > 1 && residue(p, 16*n) == 1);
        exponent = (p-1)/2;
        correct = product(label.weight, evaluate(initial, label.radix));
        reduce();
    }

    void reduce() {
        correct.real %= p;
        correct.radical %= p;
    }

    void advance(int bit) {
        correct = product(correct, correct);
        if (bit) {
            correct.real *= 3;
            correct.radical *= 3;
        }
        reduce();
    }

    bool agrees(const Label& label, const Vec& result) const {
        Element diff = product(label.weight, evaluate(result, label.radix));
        diff.real -= correct.real;
        diff.radical -= correct.radical;
        Element check = product(diff, {generator.real, -generator.radical});
        return check.real%p == 0 && check.radical%p == 0;
    }
};

Planes seed(const Label& label, int n) {
    Planes start(n);
    for (int lane = 0; lane < 2; ++lane) {
        start[lane][0] = label.seed.real;
        start[lane][n/4] = (1-2*lane)*label.seed.radical;
        start[lane][3*n/4] = -start[lane][n/4];
    }
    return start;
}

Planes dense(int n) {
    Planes initial(n);
    gmp_randclass rng(gmp_randinit_mt);
    rng.seed(202612235u+n);
    for (int i = 0; i < n; ++i) {
        Z a = rng.get_z_bits(155), b = rng.get_z_bits(155);
        a -= Z(1) << 154;
        b -= Z(1) << 154;
        initial[0][i] = a+b;
        initial[1][i] = a-b;
    }
    return initial;
}

using Oracles = std::array<Oracle, 2>;

Oracles references(const Label& label, int n, const Planes& start) {
    return {Oracle(label, n, -1, start[0]), Oracle(label, n, 1, start[1])};
}

void check_result(const Label& label, const Oracles& refs, Planes& result) {
    for (int lane = 0; lane < 2; ++lane) {
        assert(refs[lane].agrees(label, result[lane]));
        result[lane][0] += 1;
        assert(!refs[lane].agrees(label, result[lane]));
        result[lane][0] -= 1;
    }
}

struct ControlCount {
    long steps = 0;
    long endpoints = 0;
    long mixed = 0;
};

void complete(int level, const Label& label, const Lift& separate, const Lift& coupled,
              bool both, ControlCount& count) {
    const int n = 1 << level;
    Planes initial = seed(label, n);
    Planes out(n);
    Oracles refs = references(label, n, initial);
    Walk<false> single(level, label, separate);
    Walk<true> pair(level, label, coupled);
    single.enter(initial);
    if (both) pair.enter(initial);
    int bits = 0;
    for (int lane = 0; lane < 2; ++lane) {
        auto& ref = refs[lane];
        ref.correct = {1, 0};
        assert(ref.agrees(label, initial[lane]));
        bits = std::max(bits, int(mpz_sizeinbase(ref.exponent.get_mpz_t(), 2)));
    }
    for (int j = bits-1; j >= 0; --j) {
        int flags = 0;
        for (int lane = 0; lane < 2; ++lane) {
            int bit = mpz_tstbit(refs[lane].exponent.get_mpz_t(), j);
            flags |= bit << lane;
            refs[lane].advance(bit);
        }
        single.step(flags);
        single.leave(out);
        for (int lane = 0; lane < 2; ++lane)
            assert(refs[lane].agrees(label, out[lane]));
        if (both) {
            pair.step(flags);
            pair.leave(out);
            for (int lane = 0; lane < 2; ++lane)
                assert(refs[lane].agrees(label, out[lane]));
            count.mixed += flags == 1 || flags == 2;
        }
        count.steps += both ? 4 : 2;
    }
    for (const auto& ref : refs) {
        Z target = 3;
        mpz_powm(target.get_mpz_t(), target.get_mpz_t(), ref.exponent.get_mpz_t(), ref.p.get_mpz_t());
        assert(ref.correct.radical == 0 && ref.correct.real == target);
    }
    single.leave(out);
    check_result(label, refs, out);
    if (both) {
        pair.leave(out);
        check_result(label, refs, out);
    }
    count.endpoints += both ? 4 : 2;
}

struct Timing {
    std::clock_t core_cpu, all_cpu;
    int64_t core_wall, all_wall;
};

constexpr std::array<int, 4> schedule = {3, 1, 2, 0};

template<bool Coupled>
Timing measure(Walk<Coupled>& arm, const Planes& start, Planes& finish) {
    auto cpu_start = std::clock();
    auto wall_start = Clock::now();
    arm.enter(start);
    auto cpu_entered = std::clock();
    auto wall_entered = Clock::now();
    for (int flags : schedule) arm.step(flags);
    auto wall_done = Clock::now();
    auto cpu_done = std::clock();
    arm.leave(finish);
    auto wall_end = Clock::now();
    auto cpu_end = std::clock();
    using Ns = std::chrono::nanoseconds;
    return {cpu_done-cpu_entered, cpu_end-cpu_start,
            std::chrono::duration_cast<Ns>(wall_done-wall_entered).count(),
            std::chrono::duration_cast<Ns>(wall_end-wall_start).count()};
}

void benchmark(int level, const Label& label, const Lift& separate, const Lift& coupled, int order) {
    int n = 1 << level;
    Planes initial = dense(n);
    Oracles refs = references(label, n, initial);
    for (int flags : schedule) {
        refs[0].advance(flags&1);
        refs[1].advance(flags>>1);
    }
    Walk<false> single(level, label, separate);
    Walk<true> pair(level, label, coupled);
    Planes results(n), baseline(n), paired(n);
    measure(single, initial, baseline);
    measure(pair, initial, paired);
    check_result(label, refs, baseline);
    check_result(label, refs, paired);
    for (int trial = 0; trial < 6; ++trial) {
        for (int pos = 0; pos < 2; ++pos) {
            bool grouping = (trial+order+pos) % 2;
            Timing sample = grouping ? measure(pair, initial, results) : measure(single, initial, results);
            assert(results.data == (grouping ? paired.data : baseline.data));
            std::cout << "sample " << n << " " << label.x << " " << trial << " " << grouping
                      << " " << sample.core_cpu << " " << sample.all_cpu << " "
                      << sample.core_wall << " " << sample.all_wall << '\n';
        }
    }
    std::cout.flush();
}
} // namespace

int main(int argc, char** argv) {
    Fields fields;
    for (U& q : fields) std::cin >> q;
    Lift separate(fields, false), coupled(fields, true);
    ControlCount checks;
    std::vector<Label> inputs;
    int x, y, k, both;
    while (std::cin >> x >> y >> k >> both) {
        Label label(x, y, k);
        if (both) inputs.push_back(label);
        for (int level : {2, 3, 4})
            complete(level, label, separate, coupled, both, checks);
    }
    assert(inputs.size() == 6 && checks.mixed > 0);
    std::cout << "walks " << checks.steps << " " << checks.endpoints << " " << checks.mixed
              << " " << CLOCKS_PER_SEC << std::endl;
    if (argc == 2) {
        assert(std::string(argv[1]) == "--check");
        return 0;
    }
    assert(argc == 1);
    for (int level : {8, 11, 14}) {
        int order = 0;
        for (const auto& label : inputs) {
            benchmark(level, label, separate, coupled, order);
            order ^= 1;
        }
    }
}
