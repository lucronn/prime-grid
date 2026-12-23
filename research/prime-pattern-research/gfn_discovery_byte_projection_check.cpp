// Independent scan of the 32 centered coefficients in a forward byte row.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef NDEBUG
#error "Enable the reduced-field checks"
#endif

namespace {
using Integer = std::int64_t;
constexpr Integer B = 256;
constexpr std::array<Integer, 3> shifts = {B, B*B, B*B*B};
constexpr std::array<Integer, 6> factors = {2105, 2102, 2097, 2090, 2084, 2081};

Integer power(Integer x, Integer n, Integer q) {
    Integer y = 1;
    while (n) {
        if (n & 1) y = y*x % q;
        x = x*x % q;
        n >>= 1;
    }
    return y;
}

Integer root(Integer q) {
    for (Integer a = 2; a < q; ++a) {
        Integer rho = power(a, (q-1)/16, q);
        if (power(rho, 8, q) == q-1) return rho;
    }
    throw std::runtime_error("Missing sixteenth root");
}

struct Result {
    Integer count = 0, minimum = 0, witness = 0;

    void include(Integer t, Integer peak, Integer multiplicity) {
        if (!count || peak < minimum) {
            minimum = peak;
            witness = t;
        }
        count += multiplicity;
    }
};

// The eight positive absolute representatives of t*rho^e form one orbit.
// Multiplication by rho permutes all 32 magnitudes, so just its smallest
// representative needs to contribute, with multiplicity eight.
void check_orbit(Integer q, Integer rho, Integer cap, Integer t, Result& result) {
    Integer x = t, peak = t;
    for (int e = 1; e < 8; ++e) {
        x = x*rho % q;
        const Integer value = std::min(x, q-x);
        if (value < t || value > cap) return;
        peak = std::max(peak, value);
        for (Integer shift : shifts) {
            const Integer r = x*shift % q;
            peak = std::max(peak, std::min(r, q-r));
            if (peak > cap) return;
        }
    }
    for (Integer shift : shifts) {
        const Integer r = t*shift % q;
        peak = std::max(peak, std::min(r, q-r));
    }
    assert(peak <= cap);
    result.include(t, peak, 8);
}

void validate(Integer q, Integer rho, Integer cap) {
    if (q <= 2 || q > 2147483647 || q % 16 != 1 || rho <= 0 || rho >= q || cap < 0)
        throw std::invalid_argument("Expected positive 31-bit field, root and nonnegative cap");
    for (Integer d = 3; d*d <= q; d += 2)
        if (q % d == 0) throw std::invalid_argument("Field must be prime");
    if (power(rho, 8, q) != q-1) throw std::invalid_argument("Root must have order 16");
}

template<class Visitor>
void positive_candidates(Integer q, Integer cap, Visitor visit) {
    Integer t = 1;
    while (t <= cap) {
        // For e=0, march along the three shifted sawtooths. A failing
        // shift excludes every integer strictly before its next possible
        // entry into [-cap,cap]. A passing shift stays good until it
        // exceeds the current upper endpoint, possibly wrapping earlier
        // than another shift. Re-evaluate at every interval boundary.
        Integer skip = 0, run = cap-t+1;
        for (Integer shift : shifts) {
            const Integer y = (t*shift+q/2) % q-q/2;
            if (std::abs(y) <= cap) {
                run = std::min(run, 1+(cap-y)/shift);
            } else {
                const Integer distance = (y < -cap ? 0 : q)-cap-y;
                skip = std::max(skip, (distance+shift-1)/shift);
            }
        }
        if (skip) {
            t += skip;
            continue;
        }
        const Integer end = t+run;
        for (; t < end; ++t) visit(t);
    }
}

Result scan(Integer q, Integer rho, Integer cap) {
    validate(q, rho, cap);
    cap = std::min(cap, q/2);
    Result result;
    positive_candidates(q, cap, [&](Integer t) { check_orbit(q, rho, cap, t, result); });
    return result;
}

// Reindex columns by the inverse of a modulo 16, ignoring simultaneous sign
// changes. Swapping the two rows replaces g = b/a by its inverse.
int ratio_class(int a, int b) {
    if (a < 1 || b < 1 || a >= 16 || b >= 16 || !(a & b & 1) || a == b)
        throw std::invalid_argument("Expected two distinct odd exponents from 1 to 15");
    return int(std::min(b*power(a, 7, 16) % 16, a*power(b, 7, 16) % 16));
}

bool bounded(Integer x, Integer q, Integer cap) {
    if (x > cap && x < q-cap) return false;
    for (Integer shift : shifts) {
        const Integer y = x*shift % q;
        if (y > cap && y < q-cap) return false;
    }
    return true;
}

struct Anchor {
    Integer value;
    std::array<Integer, 4> magnitude;
};

Integer count_pair(Integer q, Integer rho, Integer cap, int g) {
    if (cap >= q/2) return q*q-1;
    // Put z_j = u alpha^j + v beta^j with beta^h = -alpha^h.
    // Then the two anchors (z_0,z_h) run bijectively through all pairs.
    const Integer alpha = rho, beta = power(rho, g, q);
    const int h = g == 9 ? 1 : (g % 4 == 1 ? 2 : 4);
    const Integer ah = power(alpha, h, q);
    assert(ah+power(beta, h, q) == q);
    const Integer half = (q+1)/2;
    const Integer scaled_half = half*power(ah, q-2, q) % q;
    std::array<Integer, 8> left{}, right{};
    for (int j = 0; j < 8; ++j) {
        const Integer a = power(alpha, j, q), b = power(beta, j, q);
        left[j] = (a+b)*half % q;
        right[j] = (a-b+q)*scaled_half % q;
    }
    assert(left[0] == 1 && right[0] == 0 && left[h] == 0 && right[h] == 1);

    // At h=4, z_2=C(x+s y), z_6=C(y-s x), s=+1 or -1.
    // With 4*cap<q, centered 2Cx and 2Cy are ordinary integer sums
    // and differences of the centered z_2,z_6 at every byte shift.
    // They have equal parity and total magnitude <= 2*cap.
    const bool parity_filter = h == 4 && 4*cap < q;
    const Integer twice_c = 2*left[2] % q;
    if (parity_filter) {
        assert(left[2] == right[6] && left[6]+right[2] == q);
        assert(right[2] == left[2] || right[2]+left[2] == q);
    }
    std::array<std::vector<Anchor>, 16> buckets;
    buckets[0].push_back({0, {}});
    positive_candidates(q, cap, [&](Integer t) {
        // For h=1 or 2 the later proportional columns constrain
        // each anchor independently, using the same coefficients.
        for (int j = 2*h; j < 8; j += 2*h)
            if (!bounded(t*left[j] % q, q, cap)) return;
        std::array<Integer, 4> sizes{};
        int parity = 0;
        if (parity_filter) {
            Integer r = t*twice_c % q;
            for (Integer& size : sizes) {
                size = std::min(r, q-r);
                if (size > 2*cap) return;
                parity = 2*parity+int(size & 1);
                r = r*B % q;
            }
        }
        buckets[parity].push_back({t, sizes});
        buckets[parity].push_back({q-t, sizes});
    });
    if (h == 1) {
        const Integer size = buckets[0].size();
        return size*size-1;
    }
    Integer count = 0;
    for (const auto& bucket : buckets) {
        for (const Anchor& x : bucket) {
            for (const Anchor& y : bucket) {
                if (parity_filter) {
                    int j = 0;
                    while (j < 4 && x.magnitude[j]+y.magnitude[j] <= 2*cap) ++j;
                    if (j < 4) continue;
                }
                // Recheck even redundant columns on each surviving pair.
                int j = 1;
                for (; j < 8; ++j) {
                    const Integer z = (left[j]*x.value+right[j]*y.value) % q;
                    if (!bounded(z, q, cap)) break;
                }
                count += j == 8;
            }
        }
    }
    assert(count >= 1);
    return count-1; // Omit (0,0), retaining both signs of every other pair.
}

void self_test() {
    int checks = 0, positive = 0;
    for (Integer q : {17, 97, 193, 257, 769}) {
        for (Integer rho : {root(q), power(root(q), 3, q)}) {
            for (Integer cap = 0; cap <= q/2; ++cap) {
                Result reference;
                for (Integer t = 1; t <= q/2; ++t) {
                    Integer peak = 0;
                    for (int e = 0; e < 8; ++e) {
                        Integer x = t*power(rho, e, q) % q;
                        for (int j = 0; j < 4; ++j) {
                            peak = std::max(peak, std::min(x, q-x));
                            x = B*x % q;
                        }
                    }
                    if (peak <= cap) reference.include(t, peak, 1);
                }
                const Result actual = scan(q, rho, cap);
                assert(actual.count == reference.count && actual.minimum == reference.minimum);
                assert(actual.witness == reference.witness);
                ++checks;
                positive += actual.count != 0;
            }
        }
    }
    assert(positive > 0 && positive < checks);
    std::cout << "Reduced checks " << checks << " positive " << positive << '\n';
}

Integer mandatory_cap(Integer q) {
    // All six 6*q^2 fit below 2^63. No floating point cube roots.
    const Integer target = 6*q*q;
    Integer lo = 0, hi = Integer(1) << 21;
    while (lo+1 < hi) {
        const Integer mid = (lo+hi)/2;
        if (mid*mid*mid <= target) lo = mid;
        else hi = mid;
    }
    return 128*lo;
}

void pair_test() {
    int checks = 0, positive = 0, filtered_positive = 0;
    for (Integer q : {17, 97, 257}) {
        const Integer rho = root(q);
        for (int a = 1; a < 16; a += 2) {
            for (int b = a+2; b < 16; b += 2) {
                std::vector<Integer> histogram(q/2+1);
                std::array<Integer, 8> first{}, second{};
                for (int j = 0; j < 8; ++j) {
                    first[j] = power(rho, a*j, q);
                    second[j] = power(rho, b*j, q);
                }
                // Directly evaluate all signed weights in the original
                // row order without choosing orbits or anchor columns.
                for (Integer u = 0; u < q; ++u) {
                    for (Integer v = 0; v < q; ++v) {
                        if (!u && !v) continue;
                        Integer peak = 0;
                        for (int j = 0; j < 8; ++j) {
                            Integer x = (u*first[j]+v*second[j]) % q;
                            for (int k = 0; k < 4; ++k) {
                                peak = std::max(peak, std::min(x, q-x));
                                x = x*B % q;
                            }
                        }
                        ++histogram[peak];
                    }
                }
                Integer expected = 0;
                const int g = ratio_class(a, b);
                for (Integer cap = 0; cap <= q/2; ++cap) {
                    expected += histogram[cap];
                    if (q > 17 && cap % 8 && cap != q/4 && cap != q/4+1 && cap != q/2-1)
                        continue;
                    assert(count_pair(q, rho, cap, g) == expected);
                    ++checks;
                    positive += expected > 0;
                    filtered_positive += expected > 0 && g % 4 == 3 && 4*cap < q;
                }
            }
        }
    }
    assert(positive < checks && filtered_positive > 0);
    std::cout << "Pair checks " << checks << " positive " << positive
              << " parity positives " << filtered_positive << '\n';
}

Integer pair_cap(Integer q) {
    using Wide = unsigned __int128;
    const Wide target = Wide(120)*q*q*q;
    Integer lo = 0, hi = Integer(1) << 20;
    while (lo+1 < hi) {
        const Integer mid = (lo+hi)/2;
        if (Wide(mid)*mid*mid*mid*mid <= target) lo = mid;
        else hi = mid;
    }
    return 128*lo;
}

void pairs() {
    for (Integer k : factors) {
        const Integer q = (k << 19)+1, rho = root(q), cap = pair_cap(q);
        validate(q, rho, cap);
        std::array<Integer, 16> counts;
        counts.fill(-1);
        for (int a = 1; a < 16; a += 2) {
            for (int b = a+2; b < 16; b += 2) {
                const int g = ratio_class(a, b);
                if (counts[g] < 0) counts[g] = count_pair(q, rho, cap, g);
                std::cout << q << ' ' << a << ' ' << b << ' ' << counts[g] << '\n';
            }
        }
    }
}

void report(Integer q, Integer rho, Integer cap) {
    const Result answer = scan(q, rho, cap);
    std::cout << answer.count << ' ' << answer.minimum << ' ' << answer.witness << '\n';
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--self-test") {
        self_test();
    } else if (argc == 2 && std::string(argv[1]) == "--pair-test") {
        pair_test();
    } else if (argc == 2 && std::string(argv[1]) == "--pairs") {
        pairs();
    } else if (argc == 7 && std::string(argv[1]) == "--pair") {
        const Integer q = std::stoll(argv[2]), rho = std::stoll(argv[3]), cap = std::stoll(argv[4]);
        validate(q, rho, cap);
        const int g = ratio_class(std::stoi(argv[5]), std::stoi(argv[6]));
        std::cout << count_pair(q, rho, cap, g) << '\n';
    } else if (argc == 5 && std::string(argv[1]) == "--field") {
        report(std::stoll(argv[2]), std::stoll(argv[3]), std::stoll(argv[4]));
    } else if (argc == 1) {
        for (Integer k : factors) {
            const Integer q = (k << 19)+1, rho = root(q), cap = mandatory_cap(q);
            std::cout << q << ' ' << rho << ' ' << cap << ' ';
            report(q, rho, cap);
        }
    } else {
        std::cerr << "Usage: projection [--self-test | --field q rho cap | --pair-test | "
                     "--pairs | --pair q rho cap a b]\n";
        return 2;
    }
}
