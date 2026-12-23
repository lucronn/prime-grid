// All rational six-entry exchanges with prime denominator 7..1489.
// Compile as C++17 with assertions enabled. Outputs p, removed rows, numerators.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>

#ifdef NDEBUG
#error Keep assertions enabled
#endif

namespace {
using Integer = std::int64_t;
using Six = std::array<int, 6>;
using Triple = std::array<int, 3>;
using Sums = std::array<Integer, 4>;
using Targets = std::map<Sums, std::vector<Six>>;

int mod(Integer value, int p) {
    int result = int(value % p);
    return result < 0 ? result + p : result;
}

Sums powers(const Six &points) {
    Sums total{};
    for (int x : points) {
        Integer term = 1;
        for (Integer &entry : total) {
            term *= x;
            entry += term;
        }
    }
    return total;
}

Targets index_rows() {
    Targets result;
    for (int mask = 0; mask < 8192; ++mask) {
        if (__builtin_popcount(mask) != 6) continue;
        Six rows{};
        int pos = 0;
        for (int j = 0; j < 13; ++j)
            if (mask & (1 << j)) rows[pos++] = j - 6;
        result[powers(rows)].push_back(rows);
    }
    return result;
}

bool prime(int p) {
    for (int q = 2; q*q <= p; ++q)
        if (p % q == 0) return false;
    return p > 1;
}

struct Field {
    int p;
    std::vector<int> inv;
    std::vector<std::vector<int>> digits;
    const Targets &targets;
    Integer profiles = 0, trials = 0, lifted = 0, hits = 0;

    Field(int prime, const Targets &rows) : p(prime), inv(p), digits(p), targets(rows) {
        inv[1] = 1;
        for (int i = 2; i < p; ++i)
            inv[i] = p - (p/i)*inv[p%i] % p;
        // The centered fourth total limits |y| to less than 9p.
        // The projection bound makes -8..7 sufficient, checked here exactly.
        for (int r = 0; r < p; ++r) {
            for (int h = -9; h <= 8; ++h) {
                Integer y = r + p*h;
                Integer square = y*y;
                Integer p2 = p*p;
                if (square*square > 17*p2*square + 1652*p2*p2) continue;
                assert(h >= -8 && h <= 7);
                if (r || h < -6 || h > 6) digits[r].push_back(h);
            }
            assert(!digits[r].empty());
        }
    }

    void verify(Six points) {
        std::sort(points.begin(), points.end());
        if (std::adjacent_find(points.begin(), points.end()) != points.end()) return;
        Sums total = powers(points);
        Integer scale = 1;
        for (auto &entry : total) {
            scale *= p;
            if (entry % scale) return;
            entry /= scale;
        }
        ++lifted;
        auto it = targets.find(total);
        if (it == targets.end()) return;
        for (const Six &old : it->second) {
            ++hits;
            std::cout << p;
            for (int x : old) std::cout << ' ' << x+6;
            for (int y : points) std::cout << ' ' << y+6*p;
            std::cout << '\n';
        }
    }

    // Pivot digits are stored as h+8 mod p. Nonzero pivot residues have
    // consecutive allowed digits. For p=7,11,13 multiple lifts can occur.
    void complete(const Six &r, const Triple &residue, Six &y, int i) {
        if (i == 3) {
            verify(y);
            return;
        }
        int a = r[3+i];
        for (int h = residue[i]-8; h <= digits[a].back(); h += p) {
            if (h < digits[a].front()) continue;
            y[3+i] = a + p*h;
            complete(r, residue, y, i+1);
        }
    }

    void lift(Six r) {
        ++profiles;
        // Either six distinct roots, or one double root. If a double
        // occurs, put both copies first. A zero is then impossible.
        auto dup = std::adjacent_find(r.begin(), r.end());
        if (dup != r.end()) {
            assert(r.front() != 0);
            std::rotate(r.begin(), dup, dup+2);
        }
        assert(r[3] && r[3] < r[4] && r[4] < r[5]);
        Sums old = powers(r);
        Triple rhs{};
        for (int j = 0; j < 3; ++j) {
            assert(old[j+1] % p == 0);
            rhs[j] = mod(-(old[j+1]/p)*inv[j+2], p);
        }
        // For k=2,3,4 the linear equations are sum r^(k-1) h = rhs[k-2].
        // Eliminate the other two pivot residues b,c using X(X-b)(X-c).
        Triple initial{};
        std::array<Triple, 3> delta{};
        for (int j = 0; j < 3; ++j) {
            int a = r[3+j], b = r[3+(j+1)%3], c = r[3+(j+2)%3];
            auto weight = [b,c](Integer x) { return x*(x-b)*(x-c); };
            Integer inverse = inv[mod(weight(a), p)];
            assert(inverse);
            Integer value = rhs[2] - Integer(b+c)*rhs[1] + Integer(b)*c*rhs[0];
            initial[j] = mod(value*inverse+8, p);
            for (int i = 0; i < 3; ++i)
                delta[i][j] = mod(-inverse*weight(r[i]), p);
        }
        Six y{};
        const auto &last = digits[r[2]];
        assert(r[2] && last.back()-last.front()+1 == int(last.size()));
        for (int u : digits[r[0]]) {
            y[0] = r[0]+p*u;
            for (int v : digits[r[1]]) {
                if (r[0] == r[1] && u >= v) continue;
                y[1] = r[1]+p*v;
                Triple start{};
                for (int j = 0; j < 3; ++j) {
                    start[j] = mod(initial[j] + u*delta[0][j] + v*delta[1][j]
                                   + last.front()*delta[2][j], p);
                }
                trials += last.size();
                Triple current = start;
                for (int w = last.front(); w <= last.back(); ++w) {
                    if (current[0] <= 15 && current[1] <= 15 && current[2] <= 15) {
                        y[2] = r[2]+p*w;
                        complete(r, current, y, 0);
                    }
                    for (int j = 0; j < 3; ++j) {
                        current[j] += delta[2][j];
                        if (current[j] >= p) current[j] -= p;
                    }
                }
            }
        }
    }

    void search() {
        // A primitive profile splits X^6 + aX + b. At p>=7 every
        // nonzero root has multiplicity at most two. Only one can repeat.
        std::vector<int> sixth(p), slope(p), counts(p);
        std::vector<Six> roots(p);
        for (int r = 0; r < p; ++r) {
            int fifth = 1;
            for (int k = 0; k < 5; ++k) fifth = fifth*r % p;
            sixth[r] = fifth*r % p;
            slope[r] = 6*fifth % p;
        }
        for (int a = 0; a < p; ++a) {
            std::fill(counts.begin(), counts.end(), 0);
            for (int r = 0; r < p; ++r) {
                int value = (sixth[r] + a*r) % p;
                if (!a && !value) continue;
                auto &size = counts[value];
                roots[value][size++] = r;
                if ((slope[r]+a) % p == 0) roots[value][size++] = r;
                assert(size <= 6);
                if (size == 6) lift(roots[value]);
            }
        }
    }
};
} // namespace

int main() {
    const auto targets = index_rows();
    Integer profiles = 0, trials = 0, lifted = 0, hits = 0;
    for (int p = 7; p <= 1489; ++p) {
        if (!prime(p)) continue;
        Field field(p, targets);
        field.search();
        profiles += field.profiles;
        trials += field.trials;
        lifted += field.lifted;
        hits += field.hits;
        if (p == 43 || p == 1489)
            std::cerr << "Through " << p << " profiles " << profiles << " triples " << trials
                      << " lifts " << lifted << " exchanges " << hits << '\n';
    }
}
