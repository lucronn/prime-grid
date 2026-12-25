// Can one two-product bridge row coexist with five rows of cost <= 4?
// C++17 with 128-bit integers, assertions enabled. No input files needed.
#define PELL_BRIDGE_FOUR_LIBRARY
#include "gfn_family_four_sign_pell24_output_bridge_four.cpp"

namespace {
using Order = std::array<int,5>;

// For t with q=1+2^19 t, put w_i = kappa_i lcm(t-P)/(t-P_i).
// A four-term normal h must satisfy h.w = k q for some integer k.
// We keep nonzero multiples of q, since a rational lift is not assumed.
struct Filter {
    const Catalog& catalog;
    const I field;
    const I q;
    const Order order;
    Row scale{};

    // For each prefix of absolute entries, take the largest possible
    // next absolute entry in the catalog. Zeroes on absent prefixes are
    // harmless because every full normal is checked against the catalog.
    Row cap{};
    int after_one[64]{};
    int after_two[64][64]{};
    int after_three[64][64][64]{};

    Filter(const Catalog& c, I t, Order slots)
        : catalog(c), field(t), q(1+stride*t), order(slots) {
        I common = 1;
        for (I source : bridge::sources) common = std::lcm(common,t-source);
        for (int i = 0; i < 5; ++i) {
            scale[i] = common/(t-bridge::sources[i]);
            assert(scale[i] < 4000000);
        }
        for (Code code : c.normals) {
            Row h{};
            for (int i = 4; i >= 0; --i) {
                h[i] = code%128;
                code /= 128;
                assert(h[i] < 64);
                cap[i] = std::max(cap[i],h[i]);
            }
            const auto [a,b,c,d,e] = order;
            auto& first = after_one[h[a]];
            auto& second = after_two[h[a]][h[b]];
            auto& third = after_three[h[a]][h[b]][h[c]];
            first = std::max(first,int(h[b]));
            second = std::max(second,int(h[c]));
            third = std::max(third,int(h[d]));
        }
        assert((cap == Row{63,63,42,42,42}));
    }

    static I inverse(I x, I modulus) {
        I a = 1, b = 0;
        while (modulus) {
            I k = x/modulus;
            x -= k*modulus;
            a -= k*b;
            std::swap(x,modulus);
            std::swap(a,b);
        }
        assert(x == 1);
        return a;
    }

    Row h{}, weight{}, step{}, inv{}, tail{};
    // At depth j divide the residual and remaining weights by their
    // common weight divisor g_j. Only one residue class of h_i survives
    // modulo g_{j+1}/g_j. The final normalized weight equals one.
    template<int j>
    bool solve(I residual) {
        const int slot = order[j];
        if constexpr (j == 4) {
            if (std::abs(residual) > cap[slot]) return false;
            h[slot] = residual;
            return catalog.normals.count(pack(h)) != 0;
        } else {
            I bound = cap[slot];
            if constexpr (j >= 1) {
                I a = std::abs(h[order[0]]);
                bound = after_one[a];
                if constexpr (j >= 2) {
                    I b = std::abs(h[order[1]]);
                    bound = after_two[a][b];
                    if constexpr (j == 3) bound = after_three[a][b][std::abs(h[order[2]])];
                }
            }
            const I d = step[j];
            I offset = I((__int128(residual)*inv[j]+bound)%d);
            if (offset < 0) offset += d;
            for (I x = offset-bound; x <= bound; x += d) {
                I next = residual-x*weight[j];
                if (std::abs(next) > tail[j]) continue;
                h[slot] = x;
                if (solve<j+1>(next/d)) return true;
            }
            return false;
        }
    }

    bool accepts(const Row& kappa) {
        I g = 0, bound = 0;
        for (int j = 4; j >= 0; --j) {
            int i = order[j];
            I value = scale[i]*kappa[i];
            I divisor = std::gcd(g,value);
            tail[j] = bound/divisor;
            weight[j] = value/divisor;
            if (j < 4) {
                step[j] = g/divisor;
                inv[j] = inverse(weight[j],step[j]);
            }
            g = divisor;
            bound += value*cap[i];
        }
        // g is coprime to q because kappa_i and every gap are units.
        // The catalog is sign invariant, so use k >= 0. All signed sums
        // have magnitude at most 4000000 * 2235 * 63 before reduction.
        assert(std::gcd(g,q) == 1 && weight[4] == 1);
        for (I n = 0; n <= bound/g; n += q)
            if (solve<0>(n)) return true;
        return false;
    }
};
} // namespace

int main() {
    const Catalog catalog;
    std::vector<Filter> filters;
    filters.reserve(6);
    // Start with coordinates having large private denominator factors.
    filters.emplace_back(catalog,2090,Order{2,1,3,4,0});
    filters.emplace_back(catalog,2084,Order{4,3,1,2,0});
    filters.emplace_back(catalog,2102,Order{3,2,1,4,0});
    filters.emplace_back(catalog,2097,Order{3,4,0,2,1});
    filters.emplace_back(catalog,2081,Order{4,1,2,3,0});
    filters.emplace_back(catalog,2105,Order{4,0,1,2,3});

    // This row has a modular witness but no witness with h.w = 0.
    // It checks that nonzero multiples and the common divisor survive.
    auto& wrap = filters[1];
    const Row example{969,23,41,75,80}, normal{15,-6,12,30,2};
    Row weights{};
    for (int i = 0; i < 5; ++i) weights[i] = wrap.scale[i]*example[i];
    assert(wrap.field == 2084 && bridge::divisor(weights) == 3);
    assert(catalog.normals.count(pack(normal)) && bridge::dot(normal,weights) == 3*wrap.q);
    assert(wrap.accepts(example) && catalog.four(example,wrap.field));
    assert(!wrap.solve<0>(0));

    const auto planes = bridge::positive_planes(bridge::words());
    I seen = 0, primitive = 0, sample = 0, positives = 0, survivors = 0;
    std::array<I,6> calls{}, passed{};
    for (I t : bridge::fields) for (const auto& plane : planes) {
        bridge::lattice(plane,t,[&](const Row& kappa) {
            ++seen;
            if (bridge::divisor(kappa) != 1) return;
            ++primitive;
            // Sample before filtering. Compare all six against the direct
            // modular join, including the known positive generating row.
            if (primitive%5003 == 0) {
                ++sample;
                for (auto& test : filters) {
                    bool actual = catalog.four(kappa,test.field);
                    assert(actual == test.accepts(kappa));
                    if (test.field == t) assert(actual);
                    positives += actual;
                }
            }
            for (int i = 0; i < 6; ++i) {
                auto& test = filters[i];
                if (test.field == t) continue;
                ++calls[i];
                if (test.field == 2097) {
                    assert(t == 2102 && (kappa == Row{192,595,265,435,460}));
                    assert(!catalog.four(kappa,test.field));
                }
                if (!test.accepts(kappa)) return;
                ++passed[i];
            }
            ++survivors;
            for (I x : kappa) std::cout << x << ' ';
            std::cout << '\n';
        });
    }
    std::cerr << "Visits, primitive occurrences, samples, direct positives "
              << seen << ' ' << primitive << ' ' << sample << ' ' << positives << '\n';
    for (int i = 0; i < 6; ++i)
        std::cerr << filters[i].field << " calls, passes " << calls[i] << ' ' << passed[i] << '\n';
    std::cerr << "Survivors " << survivors << '\n';
    assert(seen == 1058794 && primitive == 709074 && sample == 141 && positives == 229);
    assert((calls == std::array<I,6>{574224,142142,2266,1,0,0}));
    assert((passed == std::array<I,6>{9182,377,0,0,0,0}));
    assert(!survivors);
}
