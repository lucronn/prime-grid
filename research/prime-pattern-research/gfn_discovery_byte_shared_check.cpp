// Four shared signed-byte sums for two physical eight-point transform rows.
// Independent necessary test. A "survivor" is not an implementation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef NDEBUG
#error "Run with assertions enabled"
#endif

namespace {
using Integer = std::int64_t;
using Row = std::array<Integer, 8>;
using Matrix = std::array<Row, 8>;
constexpr Integer radix = 256;
constexpr Integer diameter = 2 * 257 * 128;
constexpr std::array<Integer, 6> factors = {2105, 2102, 2097, 2090, 2084, 2081};

Integer residue(Integer n, Integer q) {
    Integer r = n % q;
    return r < 0 ? r + q : r;
}

Integer power(Integer x, Integer n, Integer q) {
    Integer product = 1;
    while (n) {
        if (n & 1) product = product * x % q;
        x = x * x % q;
        n >>= 1;
    }
    return product;
}

Integer root16(Integer q) {
    for (Integer a = 2; a < q; ++a) {
        Integer w = power(a, (q - 1) / 16, q);
        if (power(w, 8, q) == q - 1) return w;
    }
    throw std::runtime_error("No primitive sixteenth root");
}

Matrix transform(Integer q, Integer w, bool inverse) {
    Matrix result{};
    for (int r = 0; r < 8; ++r) {
        for (int c = 0; c < 8; ++c) {
            int e = inverse ? -(2*c+1)*r : (2*r+1)*c;
            result[r][c] = power(w, residue(e, 16), q);
        }
    }
    return result;
}

Integer ceil_div(Integer a, Integer b) {
    // C++ division of a negative numerator already rounds toward its ceiling.
    return a / b + (a % b > 0);
}

struct Filter {
    Integer q, bound;
    std::vector<Integer> allowed;

    Filter(Integer modulus, Integer limit) : q(modulus), bound(limit) {
        assert(0 <= bound && 2*bound < q);
        enumerate(0, bound, radix);
    }

    // On this nonnegative interval the preceding shifts already pass.
    // For the next shift list all possible nearest multiples of q.
    void enumerate(Integer lo, Integer hi, Integer shift) {
        if (shift == radix*radix*radix*radix) {
            for (Integer x = lo; x <= hi; ++x) {
                allowed.push_back(x);
                if (x) allowed.push_back(q-x);
            }
            return;
        }
        Integer first = ceil_div(shift*lo - bound, q);
        Integer last = (shift*hi + bound) / q;
        for (Integer m = first; m <= last; ++m) {
            Integer begin = std::max(lo, ceil_div(m*q - bound, shift));
            Integer end = std::min(hi, (m*q + bound) / shift);
            if (begin <= end) enumerate(begin, end, radix*shift);
        }
    }

    bool small(Integer x) const {
        for (int j = 0; j < 4; ++j) {
            if (bound < x && x < q-bound) return false;
            x = x*radix % q;
        }
        return true;
    }

    bool anchor(const Row& a, const Row& b, int i) const {
        // The normal gives a nonzero linear functional L on the row pair.
        // Its value k on column i is 0, 1, 2, or 3 after choosing its sign.
        // Its value x on an independent column p determines L completely.
        auto det = [&](int j, int k) { return residue(a[j]*b[k] - b[j]*a[k], q); };
        int p = 0;
        while (p < 8 && !det(i, p)) ++p;
        if (p == 8) throw std::runtime_error("Require independent rows and nonzero anchor");
        Integer inv = power(det(i, p), q-2, q);
        Row alpha{}, beta{};
        for (int j = 0; j < 8; ++j) {
            alpha[j] = det(j, p)*inv % q;
            beta[j] = det(i, j)*inv % q;
        }
        for (Integer k = 0; k <= 3; ++k) {
            if (!small(k)) continue;
            std::array<int, 8> other{};
            int count = 0;
            bool possible = true;
            for (int j = 0; j < 8; ++j) {
                if (!beta[j]) {
                    possible &= small(k*alpha[j] % q);
                } else if ((k && alpha[j]) || (beta[j] != 1 && beta[j] != q-1)) {
                    other[count++] = j;
                }
            }
            if (!possible) continue;
            for (Integer x : allowed) {
                if (!k && !x) continue;
                int h = 0;
                for (; h < count; ++h) {
                    int j = other[h];
                    if (!small((k*alpha[j] + x*beta[j]) % q)) break;
                }
                if (h == count) return true;
            }
        }
        return false;
    }

    void report(const Matrix& matrix, const char* label) const {
        int survivors = 0;
        std::string pairs;
        for (int r = 0; r < 8; ++r) {
            for (int s = r+1; s < 8; ++s) {
                int i = 0;
                for (; i < 8; ++i)
                    if (!anchor(matrix[r], matrix[s], i)) break;
                if (i == 8) {
                    ++survivors;
                    pairs += " " + std::to_string(r) + "," + std::to_string(s);
                }
            }
        }
        std::cout << q << ' ' << label << " bound " << bound << " shifts " << allowed.size()
                  << " survivors " << survivors << pairs << '\n';
    }
};

Filter physical(Integer q) {
    bool known = false;
    for (Integer k : factors) known |= q == (k << 19) + 1;
    if (!known) throw std::runtime_error("Expected a mandatory field");
    assert((Integer(1) << 32) / q == 3);
    return Filter(q, 256*diameter*diameter*diameter / q);
}

Integer peak(Integer x, Integer q) {
    Integer result = 0;
    for (int j = 0; j < 4; ++j) {
        result = std::max(result, std::min(x, q-x));
        x = (x*radix) % q;
    }
    return result;
}

void ratios(Integer q) {
    const Filter f = physical(q);
    const Integer rho = root16(q);
    Integer minimum = f.bound+1;
    Integer nonzero = 0;
    for (int e : {1, 3, 5, 7}) {
        const Integer r = power(rho, e, q);
        Integer best = f.bound+1, witness = 0, count = 0;
        for (Integer w : f.allowed) {
            if (!w || w > q/2) continue;
            Integer partner = w*r % q;
            if (!f.small(partner)) continue;
            ++count;
            Integer size = std::max(peak(w, q), peak(partner, q));
            if (size < best) {
                best = size;
                witness = w;
            }
        }
        minimum = std::min(minimum, best);
        // Anchoring at either of two proportional words uses r or its
        // inverse. The four odd powers above include both, up to sign.
        std::string choices;
        for (int k = 1; k <= 3; ++k) {
            if (f.small(k) && f.small(k*r % q)) {
                choices += std::to_string(k);
                ++nonzero;
            }
        }
        std::cout << q << " rho " << rho << " e " << e << " count " << count
                  << " m " << (count ? best : 0) << " w " << witness
                  << " positive_k " << (choices.empty() ? "-" : choices) << '\n';
    }
    // The minimum runs over all possible opposite-group ratios. An empty
    // ratio contributes no feasible projections and cannot lower it.
    std::cout << q << " min " << (minimum <= f.bound ? minimum : 0)
              << " nonzero_k " << nonzero << '\n';
    assert(!nonzero);
}

void cofactors(Integer q) {
    constexpr Integer B = radix;
    const Integer K = (q-1)/(B*B);
    assert(q == K*B*B+1);
    const Integer rho = root16(q);
    const Integer rho3 = power(rho, 3, q);

    // It suffices to exclude a projection peak <= B^4/(M+1).
    // The inverse of each of the two ratios just exchanges the words.
    const Integer M = K >= 8*2090 ? 130 : 143;
    const Filter cut(q, B*B*B*B/(M+1));
    for (Integer x : cut.allowed) {
        if (!x || x > q/2) continue;
        assert(!cut.small(x*rho % q) && !cut.small(x*rho3 % q));
    }

    // Up to sign c(B)=j*q, j>0. Its first two digits are j,0
    // because q=1 mod B^2 and j+M<B. Check every possible c3.
    const Integer largest = M*(1+B+B*B+B*B*B)/q;
    assert(largest+M < B);
    Integer t = 0, u = 0;
    for (Integer j = 1; j <= largest; ++j) {
        for (Integer c3 = -M; c3 <= M; ++c3) {
            const Integer c2 = j*K-B*c3;
            if (std::abs(c2) > M) continue;
            if (!u) {
                assert(j == 1 && c3 != 0);
                t = c2;
                u = c3;
            }
            assert(c2 == j*t && c3 == j*u);
        }
    }
    assert(u && t+B*u == K);

    // y2=B^2*x-q*r and y3=B*y2-q*s. The exact relation
    // x+t*y2+u*y3=0 is equivalent to x=K*r+u*s.
    const Filter f = physical(q);
    const Integer last_r = (B*B+1)*f.bound/q;
    const Integer last_s = (B+1)*f.bound/q;
    std::set<Integer> valid;
    for (Integer r = 0; r <= last_r; ++r) {
        for (Integer s = -last_s; s <= last_s; ++s) {
            const Integer x = K*r+u*s;
            if (x <= 0 || x > f.bound) continue;
            const Integer y2 = B*B*x-q*r;
            const Integer y3 = B*y2-q*s;
            if (std::abs(y2) > f.bound || std::abs(y3) > f.bound) continue;
            assert(x+t*y2+u*y3 == 0);
            if (f.small(x)) valid.insert(x);
        }
    }
    auto pairs = [&](Integer ratio) {
        Integer count = 0;
        for (Integer x : valid) {
            const Integer y = ratio*x % q;
            count += valid.count(std::min(y,q-y));
        }
        return count;
    };
    const Integer first = pairs(rho), third = pairs(rho3);
    std::cout << q << " M " << M << " t " << t << " u " << u
              << " positive " << valid.size() << " rho " << first
              << " rho3 " << third << '\n';
    assert(!first || !third);
}

void self_test() {
    // Reduced fields check interval inclusivity, sign symmetry, and the
    // two-column parameterization against a direct loop over both weights.
    int checks = 0, passes = 0;
    for (Integer q : {97, 193, 257}) {
        Matrix m = transform(q, root16(q), false);
        for (Integer bound : {Integer(0), q/8, q/3, q/2}) {
            Filter f(q, bound);
            std::vector<Integer> all;
            for (int x = 0; x < q; ++x)
                if (f.small(x)) all.push_back(x);
            std::sort(f.allowed.begin(), f.allowed.end());
            assert(all == f.allowed);
            for (int s : {1, 2, 4}) {
                const Row& a = m[0];
                const Row& b = m[s];
                std::array<bool, 8> exact{};
                for (int u = 0; u < q; ++u) {
                    for (int v = 0; v < q; ++v) {
                        if (!u && !v) continue;
                        bool ok = true;
                        Row image{};
                        for (int j = 0; j < 8; ++j) {
                            image[j] = (u*a[j] + v*b[j]) % q;
                            if (!f.small(image[j])) {
                                ok = false;
                                break;
                            }
                        }
                        if (ok) {
                            for (int j = 0; j < 8; ++j)
                                exact[j] |= std::min(image[j], q-image[j]) <= 3;
                        }
                    }
                }
                for (int i = 0; i < 8; ++i) {
                    assert(exact[i] == f.anchor(a, b, i));
                    ++checks;
                    passes += exact[i];
                }
            }
        }
    }
    assert(0 < passes && passes < checks);
    std::cout << "Reduced checks " << checks << ", passes " << passes << '\n';
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 1) {
        for (Integer k : factors) {
            Integer q = (k << 19) + 1;
            Integer w = root16(q);
            Filter f = physical(q);
            f.report(transform(q, w, false), "forward");
            f.report(transform(q, w, true), "inverse");
        }
    } else if (argc == 2 && std::string(argv[1]) == "--self-test") {
        self_test();
    } else if (argc == 2 && std::string(argv[1]) == "--ratios") {
        for (Integer k : factors) ratios((k << 19) + 1);
    } else if (argc == 2 && std::string(argv[1]) == "--cofactors") {
        for (Integer k : factors) cofactors((k << 19) + 1);
    } else if (argc == 2 && std::string(argv[1]) == "--matrix") {
        Integer q;
        while (std::cin >> q) {
            Filter f = physical(q);
            Matrix rows{};
            for (Row& row : rows)
                for (Integer& value : row) {
                    if (!(std::cin >> value)) throw std::runtime_error("Incomplete 8 by 8 matrix");
                    value = residue(value, q);
                }
            f.report(rows, "custom");
        }
        if (!std::cin.eof()) throw std::runtime_error("Expected a field prime");
    } else {
        std::cerr << "Usage: gfn_discovery_byte_shared_check"
                  << " [--self-test | --matrix | --ratios | --cofactors]\n";
        return 2;
    }
}
