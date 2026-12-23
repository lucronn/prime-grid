#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>

// Exact independent replay below 2^46. The first error term recovers the
// lost low bits of a*b. The second fused operation gives the small, exact
// difference of the rounded product and an integer multiple of p.
struct Centered {
    double p;
    double reciprocal;

    double mul(double a, double b) const {
        const double rounded = a*b;
        const double loss = std::fma(a, b, -rounded);
        const double multiple = std::nearbyint(rounded*reciprocal);
        return std::fma(-multiple, p, rounded)+loss;
    }
};

int main() {
    static_assert(sizeof(double) == 8);
    std::array<std::uint64_t,94> inputs;
    if (!std::cin.read(reinterpret_cast<char*>(inputs.data()), sizeof(inputs))) return 1;
    std::uint64_t q;
    while (std::cin.read(reinterpret_cast<char*>(&q), sizeof(q))) {
        if (q <= (1ULL<<36) || q >= (1ULL<<46)) return 2;
        Centered ring{double(q), 1./double(q)};
        double base = 1;
        for (int bit = 7; bit >= 0; --bit) {
            base = ring.mul(base, base);
            if ((149 >> bit) & 1) base = ring.mul(base,3);
        }
        std::array<double,94> values;
        for (unsigned i = 0; i < values.size(); ++i) {
            double w = double(inputs[i]);
            values[i] = ring.mul(base, ring.mul(w,w));
        }
        for (int i = 0; i < 19; ++i)
            for (double& v : values) v = ring.mul(v,v);
        for (unsigned i = 0; i < values.size(); ++i) {
            const double v = values[i];
            if (v != -1 && ring.mul(ring.mul(v,v),v) == -1)
                std::cout << inputs[i] << ' ' << q << '\n';
        }
    }
    return std::cin.eof() && std::cin.gcount() == 0 ? 0 : 3;
}
