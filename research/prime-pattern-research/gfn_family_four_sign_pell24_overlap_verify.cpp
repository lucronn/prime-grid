// Independent check of the two forced axes in the rescaled Pell conversion.
// Rows of a plane's annihilator act directly on the five integer multipliers.
// All intersections use maximal minors of the stacked constraint matrix.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error Keep all finite checks enabled
#endif

namespace {
using Integer = std::int64_t;
using Row = std::array<Integer, 5>;
using Equations = std::array<Row, 2>;
using Minors = std::array<Integer, 10>;

constexpr Row p{2070, 2067, 2049, 2015, 2010};
constexpr int t[]{2105, 2102, 2097, 2090, 2084, 2081};
constexpr int limit = 2235;
struct Mark { int field, axis, prime; };
constexpr Mark marks[]{
    {1, 2, 53}, {1, 3, 29}, {1, 4, 23}, {2, 3, 41}, {2, 4, 29}, {3, 1, 23},
    {3, 2, 41}, {4, 1, 17}, {4, 3, 23}, {4, 4, 37}, {5, 4, 71}
};

template<class Vector>
void primitive(Vector& v) {
    Integer common = 0;
    for (Integer x : v) common = std::gcd(common, x);
    assert(common);
    if (*std::find_if(v.begin(), v.end(), [](Integer x) { return x != 0; }) < 0)
        common = -common;
    for (auto& x : v) x /= common;
}

// A strict common half-plane has a boundary ray through some nonzero
// column. Rotate that supporting line inward to include its positive ties.
bool positive(const Row& x, const Row& y, int skipped = -1) {
    for (int i = 0; i < 5; ++i) {
        if (i == skipped) continue;
        bool left = true, right = true;
        for (int j = 0; j < 5; ++j) {
            if (j == skipped) continue;
            const __int128 det = __int128(x[i])*y[j] - __int128(x[j])*y[i];
            if (!det && __int128(x[i])*x[j] + __int128(y[i])*y[j] <= 0) {
                left = right = false;
                break;
            }
            if (det > 0) right = false;
            if (det < 0) left = false;
        }
        if (left || right) return true;
    }
    return false;
}

std::vector<Row> words(int axis) {
    // Deleting one coordinate keeps every admissible form on the other
    // four, since any such form extends back by inserting a zero.
    std::vector<Row> result;
    const int count = axis < 0 ? 7*7*7*7*7 : 7*7*7*7;
    for (int code = 0; code < count; ++code) {
        int value = code;
        Row v{};
        Integer cost = 0, common = 0;
        for (int i = 0; i < 5; ++i) {
            if (i == axis) continue;
            v[i] = value%7 - 3;
            value /= 7;
            cost += std::abs(v[i])*p[i]*(1 << 18);
            common = std::gcd(common, v[i]);
        }
        if (cost < (Integer(1) << 31) && common == 1 && v > Row{}) result.push_back(v);
    }
    return result;
}

Integer minor(const Row& x, const Row& y, int i, int j) {
    return x[i]*y[j] - x[j]*y[i];
}

using Planes = std::map<Minors, Equations>;
Planes enumerate(Mark mark) {
    const auto forms = words(mark.axis);
    Planes planes;
    for (Row a : forms) {
        for (Row b : forms) {
            if (b <= a || !positive(a, b, mark.axis)) continue;
            Row x{}, y{};
            for (int i = 0; i < 5; ++i) {
                x[i] = a[i]*(t[mark.field]-p[i]);
                y[i] = b[i]*(t[mark.field]-p[i]);
            }
            // Two equations from dependence of each nonpivot column
            // on the same two independent columns.
            Equations eq{};
            int count = 0;
            for (int i = 0; i < 5 && !count; ++i) {
                for (int j = i+1; j < 5 && !count; ++j) {
                    if (!minor(x, y, i, j)) continue;
                    for (int k = 0; k < 5; ++k) {
                        if (k == i || k == j || k == mark.axis) continue;
                        auto& row = eq[count++];
                        row[i] = minor(x, y, j, k);
                        row[j] = minor(x, y, k, i);
                        row[k] = minor(x, y, i, j);
                        primitive(row);
                    }
                }
            }
            assert(count == 2);
            Minors key{};
            int slot = 0;
            for (int i = 0; i < 5; ++i)
                for (int j = i+1; j < 5; ++j)
                    key[slot++] = minor(eq[0], eq[1], i, j);
            primitive(key);
            for (Integer x : key) assert(std::abs(x) <= 200000);
            planes.emplace(key, eq);
        }
    }
    return planes;
}

// Lexicographic column pairs 01,02,03,04,12,13,14,23,24,34.
constexpr int pair_index(int i, int j) { return i*(9-i)/2 + j-i-1; }

template<int i, int j, int k, int l>
Integer determinant(const Minors& a, const Minors& b) {
    constexpr int ij = pair_index(i,j), ik = pair_index(i,k), il = pair_index(i,l);
    constexpr int jk = pair_index(j,k), jl = pair_index(j,l), kl = pair_index(k,l);
    return a[ij]*b[kl] - a[ik]*b[jl] + a[il]*b[jk]
         + a[jk]*b[il] - a[jl]*b[ik] + a[kl]*b[ij];
}

// Cramer's rule gives a common denominator for two kernel vectors.
// Their free coordinates are (base,0) and (0,base), so this enumerates
// all positive integer points of the plane inside the height bound.
void enumerate_kernel(const Equations& kernel, Integer base, std::set<Row>& rays) {
    for (Integer x = 1; x < limit; ++x) {
        for (Integer y = 1; x+y <= limit; ++y) {
            Row v{};
            Integer sum = 0;
            bool valid = true;
            for (int i = 0; i < 5; ++i) {
                const __int128 top = __int128(x)*kernel[0][i] + __int128(y)*kernel[1][i];
                if (top%base || top/base <= 0 || top/base > limit) {
                    valid = false;
                    break;
                }
                v[i] = Integer(top/base);
                sum += v[i];
            }
            if (valid && sum <= limit) {
                primitive(v);
                rays.insert(v);
            }
        }
    }
}

// When every 4x4 minor is zero, obtain the nullspace of three independent
// constraints by fixing each free column in turn. Test strict positivity
// without rounding. The final assertion also rejects rank below three.
void check_defect(const Equations& a, const Equations& b, std::set<Row>& rays,
                  std::ostream& log) {
    for (const Row& r : b) {
        auto det = [&](int i, int j, int k) {
            return r[i]*minor(a[0],a[1],j,k) - r[j]*minor(a[0],a[1],i,k)
                 + r[k]*minor(a[0],a[1],i,j);
        };
        for (int i = 0; i < 5; ++i) for (int j = i+1; j < 5; ++j) {
            for (int k = j+1; k < 5; ++k) {
                Integer base = det(i,j,k);
                if (!base) continue;
                Equations kernel{};
                int count = 0;
                for (int l = 0; l < 5; ++l) {
                    if (l == i || l == j || l == k) continue;
                    auto& ray = kernel[count++];
                    ray[l] = base;
                    ray[i] = -det(l,j,k);
                    ray[j] = -det(i,l,k);
                    ray[k] = -det(i,j,l);
                }
                if (!positive(kernel[0], kernel[1])) return;
                log << "Positive plane, determinant " << base << '\n';
                enumerate_kernel(kernel, base, rays);
                return;
            }
        }
    }
    assert(false);
}

bool contains(const Planes& planes, const Row& v) {
    for (const auto& [key, equations] : planes) {
        auto zero = [&](const Row& row) {
            return std::inner_product(row.begin(), row.end(), v.begin(), Integer(0)) == 0;
        };
        if (zero(equations[0]) && zero(equations[1])) return true;
    }
    return false;
}

// Independent treatment of a two-product row. Work with the two scaled
// generators directly, without merging multiple bases of the same plane.
using Pair = std::array<Row, 2>;

Integer inverse(Integer x, Integer q) {
    Integer result = 1;
    x = (x%q+q)%q;
    for (Integer e = q-2, b = x; e; e >>= 1, b = b*b%q) {
        if (e & 1) result = result*b%q;
    }
    assert(result*x%q == 1);
    return result;
}

// Recover every coordinate as a residue from two known multipliers.
// The modulus is much larger than the sum budget, so each is unambiguous.
void check_projection(const Pair& basis, const Row& step, Integer q) {
    const auto& [a, b] = basis;
    int x = -1, y = -1;
    Integer best = 0;
    for (int i = 4; i >= 0; --i) {
        for (int j = 0; j < i; ++j) {
            if (step[i]*step[j] > best && minor(a, b, i, j)) {
                x = i;
                y = j;
                best = step[i]*step[j];
            }
        }
    }
    assert(best > 0);
    const Integer inv = inverse(minor(a, b, x, y), q);
    Row u{}, v{};
    for (int k = 0; k < 5; ++k) {
        u[k] = (minor(a, b, k, y)*inv%q+q)%q;
        v[k] = (minor(a, b, x, k)*inv%q+q)%q;
    }
    for (Integer i = step[x]; i <= limit; i += step[x]) {
        for (Integer j = step[y]; j <= limit-i; j += step[y]) {
            Integer sum = 0;
            for (int k = 0; k < 5; ++k) {
                Integer entry = (i*u[k]+j*v[k])%q;
                if (entry == 0 || entry%step[k]) {
                    sum = limit+1;
                    break;
                }
                sum += entry;
                if (sum > limit) break;
            }
            assert(sum > limit);
        }
    }
}

void check_two(const std::vector<Planes>& lists) {
    std::vector<Pair> bases;
    const auto forms = words(-1);
    assert(forms.size() == 225);
    for (const Row& a : forms) {
        for (const Row& b : forms) {
            if (a < b && positive(a, b)) bases.push_back({a, b});
        }
    }
    assert(bases.size() == 994);
    std::set<Row> rays;
    int groups = 0;
    for (int f = 0; f < 6; ++f) {
        std::vector<Row> steps;
        for (int mask = 1; mask < 64; ++mask) {
            if ((mask & (1 << f)) || __builtin_popcount(mask) != 3) continue;
            Row step{1, 1, 1, 1, 1};
            for (auto mark : marks) {
                if (mask & (1 << mark.field)) step[mark.axis] *= mark.prime;
            }
            if (std::accumulate(step.begin(), step.end(), Integer(0)) <= limit)
                steps.push_back(step);
        }
        groups += int(steps.size());
        for (auto [a, b] : bases) {
            for (int i = 0; i < 5; ++i) {
                a[i] *= t[f]-p[i];
                b[i] *= t[f]-p[i];
            }
            for (const Row& step : steps) check_projection({a, b}, step, (Integer(t[f]) << 19)+1);
            // A line in a marked subspace must vanish on both equations.
            // Construct the only candidate from one, then test the other.
            for (std::size_t j = 0; j < lists.size(); ++j) {
                if (marks[j].field == f) continue;
                for (const auto& [key, eq] : lists[j]) {
                    auto dot = [](const Row& x, const Row& y) {
                        return std::inner_product(x.begin(), x.end(), y.begin(), Integer(0));
                    };
                    int r = 0;
                    if (!dot(a, eq[0]) && !dot(b, eq[0])) r = 1;
                    const Integer u = dot(b, eq[r]), v = -dot(a, eq[r]);
                    assert(u || v);
                    if (u*dot(a, eq[1-r])+v*dot(b, eq[1-r])) continue;
                    Row ray{};
                    for (int k = 0; k < 5; ++k) ray[k] = u*a[k]+v*b[k];
                    primitive(ray);
                    if (*std::min_element(ray.begin(), ray.end()) > 0 &&
                        std::accumulate(ray.begin(), ray.end(), Integer(0)) <= limit)
                        rays.insert(ray);
                }
            }
        }
    }
    const std::set<Row> expected{{175,138,280,450,130}, {175,276,280,450,130}};
    assert(groups == 27 && rays == expected);
    std::cout << "Two-product bases, field/group combinations, exceptional rays "
              << bases.size() << ' ' << groups << ' ' << rays.size() << '\n';
}
} // namespace

int main(int argc, char** argv) {
    const bool emit = argc == 2 && std::string_view(argv[1]) == "--rays";
    if (argc > 1 && !emit) return 2;
    // Reserve stdout for the primitive five-tuples in export mode.
    auto& log = emit ? std::cerr : std::cout;
    std::vector<Planes> lists;
    std::set<Row> rays;
    Integer examined = 0, defects = 0;
    for (Mark mark : marks) {
        for (int i = 0; i < 5; ++i)
            assert(((t[mark.field]-p[i]) % mark.prime == 0) == (mark.axis == i));
        auto planes = enumerate(mark);
        log << "Field, axis, positive planes " << mark.field << ' ' << mark.axis
                  << ' ' << planes.size() << '\n';
        for (std::size_t j = 0; j < lists.size(); ++j) {
            if (marks[j].field == mark.field) continue;
            for (const auto& [a, eq1] : planes) {
                for (const auto& [b, eq2] : lists[j]) {
                    ++examined;
                    Row v{determinant<1,2,3,4>(a,b), -determinant<0,2,3,4>(a,b),
                          determinant<0,1,3,4>(a,b), -determinant<0,1,2,4>(a,b),
                          determinant<0,1,2,3>(a,b)};
                    if (v == Row{}) {
                        ++defects;
                        check_defect(eq1, eq2, rays, log);
                        continue;
                    }
                    auto [low, high] = std::minmax_element(v.begin(), v.end());
                    if (*low <= 0 && *high >= 0) continue;
                    primitive(v);
                    if (std::accumulate(v.begin(), v.end(), Integer(0)) <= limit) rays.insert(v);
                }
            }
        }
        lists.push_back(std::move(planes));
    }
    log << "Pairs, defects, primitive rays " << examined << ' ' << defects << ' '
              << rays.size() << '\n';
    std::array<int,7> hist{};
    for (const Row& v : rays) {
        std::array<bool,6> excluded{};
        for (std::size_t i = 0; i < lists.size(); ++i) {
            auto [field, axis, prime] = marks[i];
            if (v[axis] % prime && !contains(lists[i], v)) excluded[field] = true;
        }
        int count = std::count(excluded.begin(), excluded.end(), false);
        ++hist[count];
        if (count >= 4) {
            log << "Possible";
            for (Integer k : v) log << ' ' << k;
            log << '\n';
        }
    }
    log << "Histogram indexed by possible field count";
    for (int n : hist) log << ' ' << n;
    log << '\n';
    assert(examined == 14597929 && defects == 511 && rays.size() == 15431);
    assert(hist[3] == 15421 && hist[4] == 10);
    if (emit) {
        for (const auto& v : rays)
            std::cout << v[0] << ' ' << v[1] << ' ' << v[2] << ' ' << v[3] << ' ' << v[4] << '\n';
        return std::cout ? 0 : 1;
    }
    check_two(lists);
}
