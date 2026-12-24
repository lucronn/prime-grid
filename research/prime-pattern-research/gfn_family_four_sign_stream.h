#pragma once

#include "gfn_family_four_sign_engine.h"
#include <ctime>
#include <iostream>

namespace sign_stream {
using namespace sign_engine;
using I = int64_t;
using Wide = __int128;
using Four = std::array<int, 4>;
using Six = std::array<int, 6>;
using Rows = std::array<Six, 4>;
constexpr int level_scale = 1 << 18;
constexpr int precision = 52;
static_assert((Wide(-1) >> 1) == -1);

struct Field {
    U q;
    uint64_t reciprocal, offset;

    explicit Field(U q) : q(q), reciprocal(UINT64_MAX/q), offset(((1ULL<<62)/q)*q) {
        assert(1000000000 < q && q < 1104000000 && (q-1) % (2*level_scale) == 0);
    }

    U positive(uint64_t x) const {
        const uint64_t quotient = (static_cast<unsigned __int128>(x)*reciprocal) >> 64;
        U r = x-quotient*q;
        return r >= q ? r-q : r;
    }

    int center(U x) const {
        return x > q/2 ? int(x)-int(q) : int(x);
    }

    int dot(I x) const {
        return center(positive(offset+x));
    }

    int constant(const Z& value) const {
        return center(residue(value, q));
    }

    U inv(const Z& value) const {
        const U a = residue(value, q);
        assert(a);
        return power(a, q-2, q);
    }
};

struct Filter {
    std::array<std::array<U, 8>, 4> powers;
    std::array<Twiddle, 4> delta;
    std::vector<Twiddle> first;

    // At each terminal J^8=t, filter C by J/(J-Delta).
    // All denominators in one quarter use the same delta.
    Filter(const Plan& plan, const Element& radix, int sign) : first(plan.m) {
        const U q = plan.q;
        const U z = power(plan.root, plan.m/4, q);
        const U w = subtract(z, power(z, 3, q), q);
        for (U block = 0; block < 4; ++block) {
            const int orientation = (block == 0 || block == 3) ? sign : -sign;
            const U a = residue(radix.real+orientation*Z(w)*radix.radical, q);
            delta[block] = Twiddle::make(a, q);
            auto& row = powers[block];
            row[0] = 1;
            for (int i = 1; i < 8; ++i) row[i] = delta[block].multiply(row[i-1], q);
            const U eighth = delta[block].multiply(row[7], q);
            const U start = block*(plan.m/4);
            const U end = start+plan.m/4;
            Words prefix(end-start);
            U product = 1;
            for (U t = start; t < end; ++t) {
                const U root = plan.normal[plan.m/2+t/2].value;
                const U denom = subtract((t&1) ? q-root : root, eighth, q);
                assert(denom);
                prefix[t-start] = product;
                first[t] = Twiddle::make(denom, q);
                product = first[t].multiply(product, q);
            }
            U back = delta[block].multiply(power(product, q-2, q), q);
            for (U t = end; t-- > start;) {
                const U factor = uint64_t(back)*prefix[t-start] % q;
                back = first[t].multiply(back, q);
                assert(first[t].multiply(factor, q) == a);
                first[t] = Twiddle::make(factor, q);
            }
        }
    }

    void apply(Words& data, const Field& field) const {
        const U size = first.size()/4;
        for (U block = 0; block < 4; ++block) {
            const auto& row = powers[block];
            for (U t = block*size; t < (block+1)*size; ++t) {
                U* p = data.data()+8*t;
                uint64_t sum = 0;
                for (int i = 0; i < 8; ++i) sum += uint64_t(row[i])*p[i];
                p[7] = add(p[7], first[t].multiply(field.positive(sum), field.q), field.q);
                for (int i = 6; i >= 0; --i)
                    p[i] = add(p[i], delta[block].multiply(p[i+1], field.q), field.q);
            }
        }
    }
};

template<class T>
std::array<T, 4> root_times(const std::array<T, 4>& x) {
    return {x[1]-x[3], x[0]+x[2], x[1]+x[3], x[2]-x[0]};
}

template<size_t length>
I dot(const std::array<int, length>& a, const std::array<int, length>& b) {
    I result = 0;
    for (size_t k = 0; k < length; ++k) result += I(a[k])*b[k];
    return result;
}

struct Projection {
    I head;
    Six terms;

    Projection(const Z& coefficient, const Z& v, const Z& den, const Lift& lift) {
        const Z divisor = den*level_scale;
        auto round = [&](const Z& value) {
            Z encoded;
            const Z scaled = (coefficient*value << precision)+divisor/2;
            mpz_fdiv_q(encoded.get_mpz_t(), scaled.get_mpz_t(), divisor.get_mpz_t());
            assert(mpz_fits_slong_p(encoded.get_mpz_t()));
            return I(encoded.get_si());
        };
        head = round(v);
        for (int j = 0; j < 6; ++j) {
            const I entry = round(-v/lift.fields[5+j]);
            assert(entry > INT32_MIN && entry <= INT32_MAX);
            terms[j] = int(entry);
        }
    }

    Wide operator()(int level, const Six& v) const {
        return Wide(head)*level+dot(terms, v);
    }
};

struct Emit {
    int level;
    Six weights;
};

struct Multiplier {
    Projection local, shifted;
    std::array<Emit, 5> first;
    Six last;

    Multiplier(int a, const Z& v, const Element& radix, int sign, const Lift& lift) :
        local(a*radix.real, v, norm(radix), lift),
        shifted(-sign*a*radix.radical, v, norm(radix), lift) {
        for (int j = 0; j < 11; ++j) {
            const Field field(lift.fields[j]);
            const Z scale = a*Z(field.inv(level_scale));
            if (j < 5) {
                first[j].level = field.constant(scale*v);
                for (int t = 0; t < 6; ++t)
                    first[j].weights[t] = field.constant(-scale*(v/lift.fields[5+t]));
            } else {
                last[j-5] = field.constant(-scale*(v/field.q));
            }
        }
    }
};

inline Z first_product(const Lift& lift) {
    Z product = 1;
    for (int i = 0; i < 5; ++i) product *= lift.fields[i];
    return product;
}

// The short reference retains the three integer arrays for independent checks.
struct Trace {
    Vec k, d, projected;
    std::vector<int> h;
    explicit Trace(int n) : k(n), d(n), projected(n), h(n) {}
};

struct Bridge {
    std::array<int, 5> weights;
};

template<bool scalar = false>
struct Stream {
    const Lift& lift;
    const int n, j, sign;
    const Label& label;
    const Z u, v;
    Packed converter;
    std::array<Multiplier, 2> multiplier;
    std::vector<Field> mod;
    std::vector<Plan> plan;
    std::vector<Filter> filters;
    std::array<Bridge, 6> bridge;
    std::array<int, 11> real, radical;
    Images images;
    std::vector<uint8_t> parity, diagonal;
    std::vector<uint16_t> draws;

    Stream(const Lift& lift, int n, int sign, const Label& label) :
        lift(lift), n(n), j(n/4), sign(sign), label(label), u(first_product(lift)),
        v(lift.modulus/u), converter(lift),
        multiplier{Multiplier(1, v, label.radix, sign, lift), Multiplier(3, v, label.radix, sign, lift)},
        parity(n), diagonal(n), draws(n) {
        if constexpr (scalar) assert(label.radix.radical == 0 && label.k == 0);
        for (int h = 0; h < 11; ++h) {
            const U q = lift.fields[h];
            mod.emplace_back(q);
            const auto& field = mod.back();
            plan.emplace_back(q, n, sign, std::max(label.k, 1));
            auto& p = plan.back();
            real[h] = field.constant(label.radix.real);
            radical[h] = field.constant(sign*label.radix.radical);
            images[h].resize(n);
            U scale;
            if (h < 5) {
                filters.emplace_back(p, label.radix, sign);
                scale = field.inv(2*(u/q));
            } else {
                scale = residue(-Z(level_scale)*field.inv(u*(v/q)), q);
                for (int t = 0; t < 5; ++t)
                    bridge[h-5].weights[t] = field.constant(scale*Z(2)*(u/lift.fields[t]));
            }
            p.normalization = Twiddle::make(p.normalization.multiply(scale, q), q);
        }
        std::mt19937 gen(202612240u+n);
        for (auto& x : draws) x = gen() & 65535;
    }

    void enter(const Vec& data) {
        for (int i = 0; i < n; ++i) {
            converter.project(data[i], images, i);
            parity[i] = odd(data[i]);
        }
    }

    void leave(Vec& result) const {
        Images temp;
        for (auto& row : temp) row.resize(1);
        const Z limit = label.radix.real+2*label.radix.radical+2;
        for (int i = 0; i < n; ++i) {
            for (int h = 0; h < 11; ++h)
                temp[h][0] = uint64_t(images[h][i])*converter.scales[h] % mod[h].q;
            converter.recover(result[i], temp, 0, parity[i]);
            assert(abs(result[i]) <= limit);
        }
    }

    // Convert the five filtered images of K into the other six fields
    // and form -M*d/(V/q) by combining the current and preceding columns.
    void transfer(int col, Rows& previous, Rows& digits, Trace* trace) const {
        std::array<std::array<int, 5>, 4> k;
        for (int r = 0; r < 4; ++r) {
            int i = col+r*j;
            for (int h = 0; h < 5; ++h) k[r][h] = mod[h].center(images[h][i]);
            if (trace) {
                trace->k[i] = 0;
                for (int h = 0; h < 5; ++h)
                    trace->k[i] += 2*Z(k[r][h])*(u/mod[h].q);
            }
        }
        for (int t = 0; t < 6; ++t) {
            const int h = 5+t;
            Four lifted;
            for (int r = 0; r < 4; ++r)
                lifted[r] = mod[h].dot(dot(k[r], bridge[t].weights));
            Four w{};
            if constexpr (!scalar) w = root_times(lifted);
            for (int r = 0; r < 4; ++r) {
                I x = I(real[h])*lifted[r]+previous[r][t];
                if constexpr (!scalar) x += I(radical[h])*w[r];
                digits[r][t] = mod[h].dot(x);
                previous[r][t] = int(images[h][col+r*j])-lifted[r];
            }
        }
    }

    void carry(bool triple, Trace* trace) {
        const auto& mult = multiplier[triple];
        Rows delay{}, row;
        Four previous{};
        for (int t = -2; t < j; ++t) {
            const int col = t < 0 ? j+t : t;
            if (t == 0) {
                std::rotate(delay.begin(), delay.end()-1, delay.end());
                for (int& x : delay[0]) x = -x;
                previous = {-previous[3], previous[0], previous[1], previous[2]};
            }
            transfer(col, delay, row, t < 0 ? nullptr : trace);
            if (t == -2) continue;
            Four beta, level, h;
            std::array<Wide, 4> local, side{};
            for (int r = 0; r < 4; ++r) {
                const int i = col+r*j;
                beta[r] = diagonal[i];
                if constexpr (!scalar) {
                    if (label.k == 1) beta[r] ^= diagonal[(i+j)%n] ^ diagonal[(i+3*j)%n];
                }
                I x = level_scale*beta[r];
                for (int value : row[r]) x += value;
                const unsigned mask = 2*level_scale-1;
                level[r] = int(unsigned(x+level_scale) & mask)-level_scale;
                assert(std::abs(level[r]) < level_scale);
                local[r] = mult.local(level[r], row[r]);
                if constexpr (!scalar) side[r] = mult.shifted(level[r], row[r]);
            }
            const auto rotated = root_times(side);
            for (int r = 0; r < 4; ++r) {
                const int i = col+r*j;
                const Wide scaled = local[r]+rotated[r];
                const Wide offset = Wide(2*draws[i]+1) << (precision-17);
                const Wide rounded = (scaled+offset) >> precision;
                assert(rounded > -(1 << 27) && rounded < (1 << 27));
                h[r] = int(rounded);
                if (trace && t >= 0) {
                    Z x = level[r]*v;
                    for (int c = 0; c < 6; ++c) x -= row[r][c]*(v/mod[5+c].q);
                    assert(x % level_scale == 0);
                    trace->d[i] = x/level_scale;
                    trace->h[i] = h[r];
                    const uint64_t chunks[] = {uint64_t(scaled), uint64_t(scaled >> 64)};
                    mpz_import(trace->projected[i].get_mpz_t(), 2, -1, sizeof(uint64_t), 0, 0, chunks);
                    if (scaled < 0) trace->projected[i] -= Z(1) << 128;
                }
            }
            if (t >= 0) {
                Four w{};
                if constexpr (!scalar) w = root_times(h);
                for (int r = 0; r < 4; ++r) {
                    const int i = col+r*j;
                    parity[i] = beta[r] ^ (previous[r]&1);
                    for (int slot = 0; slot < 11; ++slot) {
                        I x = previous[r]-I(real[slot])*h[r];
                        if constexpr (!scalar) x -= I(radical[slot])*w[r];
                        if (slot < 5) {
                            const auto& head = mult.first[slot];
                            x += dot(row[r], head.weights)+I(head.level)*level[r];
                        } else {
                            x += I(row[r][slot-5])*mult.last[slot-5];
                        }
                        images[slot][i] = mod[slot].positive(mod[slot].offset+x);
                    }
                }
            }
            previous = h;
        }
    }

    void step(bool triple, Trace* trace = nullptr) {
        for (int i = 0; i < n/2; ++i) diagonal[2*i+1] = parity[i] ^ parity[i+n/2];
        for (int slot = 0; slot < 11; ++slot) {
            const auto& p = plan[slot];
            auto& data = images[slot];
            forward(p, data);
            terminal(p, data);
            if (slot < 5) filters[slot].apply(data, mod[slot]);
            const bool weighted = !scalar && label.k != 0;
            const Word count = apply(weighted ? deferred : plain, p, data);
            assert(count == (weighted ? 32u : 0u));
        }
        carry(triple, trace);
    }
};

using Rotated = Stream<false>;

inline Vec rotated_start(const Label& label, int n, int sign, const Z& scale) {
    Vec state = start(label, n, sign, scale);
    state.front() = -state.front();
    std::rotate(state.begin(), state.begin()+1, state.end());
    return state;
}

template<bool scalar>
bool rotated_certificate(const Stream<scalar>& engine, Vec& state, const Fraction& value) {
    std::rotate(state.begin(), state.end()-1, state.end());
    state.front() = -state.front();
    Fraction scaled = value;
    scaled.p *= engine.u;
    bool valid = certificate(engine.label, engine.sign, state, scaled);
    state.front() = -state.front();
    std::rotate(state.begin(), state.begin()+1, state.end());
    return valid;
}

template<bool scalar>
void check_step(const Stream<scalar>& engine, const Vec& raw, const Trace& trace,
                int factor, const Vec& state) {
    const int n = engine.n, j = n/4;
    const auto& radix = engine.label.radix;
    const Z den = norm(radix);
    const Z b = engine.sign*radix.radical;
    const Vec h(trace.h.begin(), trace.h.end());
    Z wk, wd, wh;
    for (int i = 0; i < n; ++i) {
        const int prev = i ? i-1 : n-1;
        const int wrap = i ? 1 : -1;
        root(wk, trace.k, i, j);
        root(wd, trace.d, i, j);
        root(wh, h, i, j);
        assert(abs(raw[i]) <= engine.lift.limit);
        assert(!odd(trace.k[i]) && abs(trace.k[i]) < 5*engine.u);
        assert(radix.real*trace.k[i]+b*wk+wrap*(raw[prev]-trace.k[prev]) == engine.u*trace.d[i]);
        assert(1000*abs(trace.d[i]) < 996*engine.v);
        const Z exact = factor*(radix.real*trace.d[i]-b*wd);
        const Z error = den*trace.projected[i]-(exact << precision);
        assert((abs(error) << 19) < (den << precision));
        Z with_midpoint = trace.projected[i]+(Z(2*engine.draws[i]+1) << (precision-17));
        mpz_fdiv_q_2exp(with_midpoint.get_mpz_t(), with_midpoint.get_mpz_t(), precision);
        assert(with_midpoint == h[i]);
        assert(state[i] == factor*trace.d[i]-radix.real*h[i]-b*wh+wrap*h[prev]);
        for (int r = 0; r < 11; ++r)
            assert(engine.images[r][i] == residue(state[i], engine.mod[r].q));
        assert(engine.parity[i] == odd(state[i]));
    }
}

template<bool scalar = false>
void small(const Lift& lift, const Label& label, int n, int sign) {
    Stream<scalar> engine(lift, n, sign, label);
    Vec state = rotated_start(label, n, sign, engine.u);
    Fraction f;
    assert(rotated_certificate(engine, state, f));
    engine.enter(state);
    for (const int bit : bits) {
        Trace trace(n);
        Vec raw = direct_square(label, sign, state);
        engine.step(bit, &trace);
        engine.leave(state);
        check_step(engine, raw, trace, bit ? 3 : 1, state);
        f.advance(bit);
        assert(rotated_certificate(engine, state, f));
        state[1] += 1;
        assert(!rotated_certificate(engine, state, f));
        state[1] -= 1;
    }
}

struct Time {
    std::clock_t cpu = 0;
    int64_t wall = 0;

    template<class Work> void measure(Work run) {
        const auto before = std::clock();
        const auto start = Clock::now();
        run();
        const auto end = Clock::now();
        cpu += std::clock()-before;
        wall += std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count();
    }
};

struct Visit {
    Time setup, entry, core, exit;

    void print(int n, const Label& label, int sign, int trial, int arm) const {
        std::cout << "sample " << n << " " << label.x << " " << sign << " " << trial << " " << arm;
        for (const auto& t : {setup, entry, core, exit})
            std::cout << " " << t.cpu << " " << t.wall;
        std::cout << '\n';
    }
};

inline Visit packed_walk(Kernel& engine, Vec& state, const Label& label, int sign, bool check) {
    Visit visit;
    Fraction f;
    if (check) assert(certificate(label, sign, state, f));
    for (int bit : bits) {
        visit.core.measure([&] { engine.step(state, deferred, bit); });
        if (check) {
            f.advance(bit);
            assert(certificate(label, sign, state, f));
            state[1] += 1;
            assert(!certificate(label, sign, state, f));
            state[1] -= 1;
        }
    }
    return visit;
}

template<bool scalar>
Visit rotated_walk(Stream<scalar>& engine, Vec& state, bool check) {
    Visit visit;
    Fraction f;
    if (check) assert(rotated_certificate(engine, state, f));
    visit.entry.measure([&] { engine.enter(state); });
    for (int bit : bits) {
        visit.core.measure([&] { engine.step(bit); });
        if (bit == 0) visit.exit.measure([&] { engine.leave(state); });
        if (check) {
            if (bit != 0) engine.leave(state);
            f.advance(bit);
            assert(rotated_certificate(engine, state, f));
            state[1] += 1;
            assert(!rotated_certificate(engine, state, f));
            state[1] -= 1;
        }
    }
    return visit;
}

} // namespace sign_stream
