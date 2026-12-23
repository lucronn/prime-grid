// Independent small sample. Check every tuple from the first 16 axes by
// multiplying all four powers, without a reciprocal or a pair hash table.
#include <array>
#include <cstdint>
#include <iostream>

using U = uint64_t;
using Wide = unsigned __int128;
constexpr int axes = 16;
constexpr U step = 1UL << 23;

struct Montgomery {
    U q, inverse, unit;
    explicit Montgomery(U p) : q(p), inverse((q-1)-(q-1)*(q-1)-1), unit((-q)%q) {}
    U multiply(U x, U y) const {
        const Wide z = Wide(x)*y;
        const U m = U(z)*inverse;
        const U value = (z + Wide(m)*q) >> 64;
        return value < q ? value : value-q;
    }
};

int main() {
    std::array<U, axes> bases{};
    for (U& b : bases) if (!(std::cin >> b) || b >= 1UL<<21) return 1;
    U q, previous = 0;
    size_t count = 0;
    while (std::cin >> q) {
        if (q <= previous || q < 1UL<<44 || q >= 1UL<<46 || q % step != 1) return 2;
        previous = q;
        ++count;
        const Montgomery mod(q);
        if (mod.inverse*q != ~U(0)) return 3;
        U powers[axes];
        for (int i = 0; i < axes; ++i) {
            U x = (Wide(bases[i]) << 64) % q;
            for (int j = 0; j < 22; ++j) x = mod.multiply(x, x);
            powers[i] = x;
        }
        U pair[axes][axes];
        for (int j = 1; j < axes; ++j)
            for (int i = 0; i < j; ++i) pair[j][i] = mod.multiply(powers[i], powers[j]);
        size_t rank = 0;
        for (int l = 3; l < axes; ++l)
            for (int k = 2; k < l; ++k)
                for (int j = 1; j < k; ++j)
                    for (int i = 0; i < j; ++i, ++rank)
                        if (mod.multiply(pair[l][k], pair[j][i]) == q-mod.unit)
                            std::cout << rank << ' ' << q << '\n';
        if (rank != 1820) return 4;
    }
    if (!std::cin.eof()) return 5;
    std::cout << "count " << count << '\n';
}
