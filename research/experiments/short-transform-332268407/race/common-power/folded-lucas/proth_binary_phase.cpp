/* Count the admissible rational slopes without constructing any candidates. */
#include <cassert>
#include <cstdint>
#include <ctime>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Wide = __uint128_t;

// Only the small norm needs inversion. All norms are less than the prime q.
static Word inverse(Word norm, Word q) {
    Word a = q, b = norm;
    __int128 x = 0, y = 1;
    while (b) {
        Word quotient = a/b;
        Word remainder = a - quotient*b;
        __int128 next = x - quotient*y;
        a = b;
        b = remainder;
        x = y;
        y = next;
    }
    assert(a == 1);
    return x < 0 ? x + q : x;
}

int main(int argc, char** argv) {
    using Integer = std::int64_t;
    constexpr Integer divisor = 5 * 13 * 17 * 29;
    constexpr Integer bound = divisor * 10'000'000;
    const auto start = std::clock();
    Word q = 0, g = 0, multiplier = 0, threshold = 0;
    if (argc == 5) {
        q = std::stoull(argv[1]);
        g = std::stoull(argv[2]);
        multiplier = std::stoull(argv[3]);
        threshold = std::stoull(argv[4]);
        assert(q > bound && g < q && multiplier && multiplier < q && threshold < q);
    } else if (argc != 1) {
        return 1;
    }
    int negative = 0, excluded = 0;
    Word checksum = 0;

    // For coprime u,s with divisor | u^2+4s^2, u is a unit modulo divisor.
    std::vector<Integer> roots;
    for (Integer a = 0; a < divisor; ++a) {
        if ((1 + 4 * a * a) % divisor == 0) {
            roots.push_back(a);
        }
    }
    assert(roots.size() == 16);

    int count = 0;
    for (Integer u = 1; u * u < bound; u += 2) {
        if (std::gcd(u, divisor) != 1) {
            continue;
        }
        for (Integer a : roots) {
            Integer s = (a * u) % divisor;
            if (s % 2 == 0) {
                s += divisor;
            }
            for (; u * u + 4 * s * s <= bound; s += 2 * divisor) {
                if (std::gcd(u, s) != 1) {
                    continue;
                }
                assert((u * u + 4 * s * s) % divisor == 0);
                if (++count == 6'000'000) {
                    std::cout << "Six million at (" << u << ", " << s << ")\n";
                    assert(u == 313421 && s == 169049);
                }
                if (q) {
                    Word norm = u*u + 4*s*s;
                    Word top = (norm + Wide(g)*u*u) % q;
                    Word residue = Wide(top)*inverse(norm, q) % q;
                    assert(Wide(residue)*norm % q == top);
                    Word r = Wide(residue)*multiplier % q;
                    if (!r) {
                        ++excluded;
                        continue;
                    }
                    bool minus = r > threshold;
                    Word magnitude = minus ? q-r : r;
                    negative += minus;
                    checksum += magnitude;
                    if (count == 6'000'000) {
                        std::cout << "Signed probe " << (minus ? "-" : "") << magnitude << '\n';
                    }
                }
            }
        }
    }
    std::cout << count << " pairs through " << bound << '\n';
    assert(count == 8'994'752);
    if (q) {
        std::cout << "Negative, excluded, sum of magnitudes mod 2^64: "
                  << negative << ' ' << excluded << ' ' << checksum << '\n';
        std::cout << "Probe generation CPU seconds: "
                  << double(std::clock()-start)/CLOCKS_PER_SEC << '\n';
    }
}
