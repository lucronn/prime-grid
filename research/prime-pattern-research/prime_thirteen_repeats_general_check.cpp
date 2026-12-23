// Independent test of frame collisions by forming the occupied residues
// of the two actual copies at each possible center displacement.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

constexpr int primes[] = {17, 19, 3, 5, 23, 7, 11, 13, 29, 31, 2,
                         37, 41, 43, 47, 53, 59, 61, 67};
constexpr int columns[] = {-6, -4, -2, 2, 4, 6};
constexpr int side_cells = 13 * 6;

int offset(int index, int step, int axes) {
    int y = (index / 6 - 6) * step;
    int x = columns[index % 6];
    return (axes & 1 ? -y : y) + (axes & 2 ? -x : x);
}

template<class Word, int N>
struct Frame {
    using Profile = std::array<Word, N>;
    using Shift = std::array<int, N>;
    Profile full{}, line{};
    Profile cell[side_cells][4]{};
    std::vector<Shift> gaps;

    static void mark(Profile& profile, int z) {
        for (int i = 0; i < N; ++i) {
            int p = primes[i];
            profile[i] |= Word{1} << ((z % p + p) % p);
        }
    }

    bool pair_possible(const Profile& left, const Profile& right, const Shift& gap) const {
        for (int i = 0; i < N; ++i) {
            int s = gap[i];
            Word shifted = (right[i] << s) | (right[i] >> (primes[i] - s));
            if (((left[i] | shifted) & full[i]) == full[i]) return false;
        }
        return true;
    }

    explicit Frame(int step) {
        for (int i = 0; i < N; ++i) full[i] = (Word{1} << primes[i]) - 1;
        for (int y = -6; y <= 6; ++y) mark(line, y * step);
        for (int j = 0; j < side_cells; ++j)
            for (int axes = 0; axes < 4; ++axes)
                mark(cell[j][axes], offset(j, step, axes));

        // Exchanging the two partners handles negative differences.
        for (int x = -12; x <= 12; ++x) {
            for (int y = 0; y <= 12; ++y) {
                int d = y * step + x;
                if (d <= 0) continue;
                Shift gap;
                for (int i = 0; i < N; ++i) gap[i] = d % primes[i];
                if (pair_possible(line, line, gap)) gaps.push_back(gap);
            }
        }
        // Since 15 divides the step and |x| <= 12, a multiple of 15
        // puts both lines in the same column. Check these gaps first.
        std::stable_partition(gaps.begin(), gaps.end(), [](const Shift& s) {
            return s[2] == 0 && s[3] == 0;
        });
    }

    bool add(Profile& profile, int j, int axes) const {
        for (int i = 0; i < N; ++i) {
            profile[i] |= cell[j][axes][i];
            if (profile[i] == full[i]) return false;
        }
        return true;
    }

    bool fixed(const Profile& original) const {
        for (const auto& gap : gaps)
            if (pair_possible(original, original, gap)) return false;
        return true;
    }

    // Called only after proving that the unturned pair is disjoint.
    bool any_axes(const Profile& original, const std::vector<int>& sides) const {
        Profile shapes[4] = {original, line, line, line};
        bool legal[4] = {true, true, true, true};
        for (int a = 1; a < 4; ++a) {
            for (int j : sides) {
                if (!add(shapes[a], j, a)) {
                    legal[a] = false;
                    break;
                }
            }
        }
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                if (!legal[a] || !legal[b] || (a == 0 && b == 0)) continue;
                if (a != b && pair_possible(shapes[a], shapes[b], Shift{})) return false;
                for (const auto& gap : gaps)
                    if (pair_possible(shapes[a], shapes[b], gap)) return false;
            }
        }
        return true;
    }
};

bool prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d * d <= n; ++d)
        if (n % d == 0) return false;
    return true;
}

void census() {
    std::ifstream file("prime_thirteen.csv");
    std::string row;
    std::getline(file, row);
    assert(row == "length,first,step,last" || row == "length,first,step,last\r");
    int windows = 0, fixed = 0, any = 0;
    while (std::getline(file, row)) {
        std::replace(row.begin(), row.end(), ',', ' ');
        std::istringstream fields(row);
        int length, first, step, last;
        fields >> length >> first >> step >> last;
        assert(fields && length >= 13 && first > 76 && step % 30030 == 0);
        assert(first + (length - 1) * step == last);
        Frame<unsigned __int128, 19> frame(step);
        for (int start = first; start + 12 * step <= last; start += step) {
            ++windows;
            int center = start + 6 * step;
            for (int r = -6; r <= 6; ++r) assert(prime(center + r * step));
            auto shape = frame.line;
            std::vector<int> sides;
            for (int j = 0; j < side_cells; ++j) {
                if (!prime(center + offset(j, step, 0))) continue;
                sides.push_back(j);
                bool ok = frame.add(shape, j, 0);
                assert(ok);
            }
            assert(2 * (13 + sides.size()) <= 70);
            if (!frame.fixed(shape)) continue;
            ++fixed;
            bool axes = frame.any_axes(shape, sides);
            any += axes;
            std::cout << "fixed " << start << ' ' << step << " sides " << sides.size()
                      << " any " << axes << '\n';
            if (!axes) continue;
            for (int a = 2; a <= 76; ++a) {
                int j = 0;
                while (j < 13 && prime(a + j * step)) ++j;
                assert(j < 13);
            }
            if (step == 30030) continue;  // Checked by the independent subset tables.
            int minimum = sides.size(), count = 0;
            for (unsigned mask = 0; mask < (1u << sides.size()); ++mask) {
                const int size = __builtin_popcount(mask);
                if (size > minimum) continue;
                auto subset = frame.line;
                std::vector<int> chosen;
                for (int i = 0; i < static_cast<int>(sides.size()); ++i) {
                    if (mask & (1u << i)) {
                        chosen.push_back(sides[i]);
                        frame.add(subset, sides[i], 0);
                    }
                }
                if (!frame.fixed(subset) || !frame.any_axes(subset, chosen)) continue;
                if (size < minimum) {
                    minimum = size;
                    count = 0;
                }
                ++count;
            }
            std::cout << "minimum " << start << ' ' << minimum << " ways " << count << '\n';
        }
    }
    assert(windows == 596);
    std::cout << "windows " << windows << " fixed " << fixed << " any " << any << '\n';
}

// At most 36 required marks across two placements. Primes beyond 31
// automatically miss some residue. Prune only when the unturned single
// shape already covers a whole modulus, which persists under all additions.
struct General {
    using Grid = Frame<std::uint32_t, 11>;
    Grid frame{30030};
    std::vector<int> chosen;
    int eligible = 0, fixed = 0, any = 0;

    void example(const char* label) const {
        std::cout << label;
        for (int j : chosen)
            std::cout << " (" << 1 + j / 6 << ',' << columns[j % 6] << ')';
        std::cout << '\n';
    }

    void visit(const Grid::Profile& shape, int start, int remaining) {
        if (remaining == 0) {
            ++eligible;
            if (!frame.fixed(shape)) return;
            ++fixed;
            if (fixed == 1) example("fixed example");
            if (!frame.any_axes(shape, chosen)) return;
            ++any;
            example("any example");
            return;
        }
        for (int j = start; j <= side_cells - remaining; ++j) {
            auto next = shape;
            if (!frame.add(next, j, 0)) continue;
            chosen.push_back(j);
            visit(next, j + 1, remaining - 1);
            chosen.pop_back();
        }
    }

    void run() {
        for (int k = 0; k <= 5; ++k) {
            eligible = fixed = any = 0;
            visit(frame.line, 0, k);
            std::cout << "sides " << k << " eligible " << eligible
                      << " fixed " << fixed << " any " << any << '\n';
            if (any) return;
        }
        assert(false && "Known example missing");
    }
};

int main() {
    census();
    General().run();
}
