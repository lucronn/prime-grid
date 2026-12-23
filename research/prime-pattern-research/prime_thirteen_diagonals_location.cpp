// Exhaust all starts and spacings for the eight pictures in four orientations.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

#ifdef NDEBUG
#error This enumeration uses assertions to check its coverage.
#endif

namespace {
constexpr int limit = 536'838'145;
constexpr int last_prime = 359;
constexpr int wheel = 9'699'690;  // 2 through 19
using Count = std::int64_t;

struct Cell {
    int row, x;
    int offset(int d) const { return row*d + x; }
};

struct Pair {
    int a, d;
};

struct Example {
    int mask, a, d;
};

bool prime(int value) {
    if (value < 2) return false;
    for (int p = 2; p*p <= value; ++p)
        if (value % p == 0) return false;
    return true;
}

using Picture = std::vector<Cell>;

Picture read_image(std::istream& input) {
    Picture image;
    for (int r = 0; r < 13; ++r) {
        int row;
        input >> row;
        assert(input && 0 <= row && row < 8192);
        for (int x = -6; x <= 6; ++x)
            if (row & (1 << (x+6))) image.push_back({r, x});
    }
    assert(image.size() == 35);
    return image;
}

// For p <= 7 skip row zero entirely. The other rows start at 14 or
// higher. At 11 test the exceptional start 17 separately below.
std::vector<Pair> compatible(const Picture& image, int p) {
    std::vector<Pair> pairs;
    for (int d = 0; d < p; ++d) {
        for (int a = 0; a < p; ++a) {
            bool accept = true;
            for (Cell cell : image) {
                if (p <= 7 && !cell.row) continue;
                if ((a + cell.offset(d)) % p == 0) {
                    accept = false;
                    break;
                }
            }
            if (accept) pairs.push_back({a, d});
        }
    }
    return pairs;
}

std::vector<Pair> classes(const Picture& image) {
    int period = 1;
    std::vector<Pair> current{{0,0}};
    for (int p : {2, 3, 5, 7, 11, 13, 17, 19}) {
        std::vector<Pair> residues = compatible(image, p);
        std::vector<int> lift(p);
        for (int i = 0; i < p; ++i) lift[i*period % p] = i*period;
        std::vector<Pair> next;
        next.reserve(current.size()*residues.size());
        for (auto [a, d] : current) {
            for (auto [b, e] : residues) {
                next.push_back({a + lift[(b+p-a%p) % p], d + lift[(e+p-d%p) % p]});
            }
        }
        period *= p;
        current.swap(next);
        if (p == 7) {
            assert(current.size() == 2);
            for (auto [a, d] : current) {
                assert((a == 103 || a == 193 || a == 17 || a == 107) && d == 0);
                for (Cell cell : image)
                    for (int q : {2,3,5,7}) assert((a + cell.x) % q != 0);
                if (a == 17) {
                    for (int step = 0; step < 11; ++step)
                        assert(std::any_of(image.begin(), image.end(), [=](Cell c) {
                            return c.row && (17 + c.offset(step)) % 11 == 0;
                        }));
                }
            }
        }
    }
    assert(period == wheel);
    return current;
}

struct Filter {
    int p;
    std::vector<unsigned char> blocked;
    Filter(int divisor, const Picture& image) : p(divisor), blocked(p*p) {
        for (int d = 0; d < p; ++d) {
            for (Cell cell : image) {
                int residue = (p - cell.offset(d) % p) % p;
                blocked[d*p + residue] = 1;
            }
        }
    }

    bool rejects(int a, int d, const Picture& image) const {
        if (!blocked[(d % p)*p + a % p]) return false;
        if (a-6 > p) return true;
        for (Cell cell : image) {
            int value = a + cell.offset(d);
            if (value != p && value % p == 0) return true;
        }
        return false;
    }
};

struct Census {
    std::array<Count, last_prime+1> all{}, original{}, fixed{};
    std::array<std::vector<Example>, last_prime+1> samples;

    void record(int p, int mask, int a, int d) {
        ++all[p];
        if (mask < 8) {
            ++original[p];
            if (d == 30'030) ++fixed[p];
        }
        if (samples[p].size() < 8) samples[p].push_back({mask,a,d});
    }

    void scan(int mask, const Picture& image) {
        std::vector<Filter> filters;
        for (int p = 23; p <= last_prime; ++p)
            if (prime(p)) filters.emplace_back(p, image);
        auto allowed = classes(image);
        Count before = all[19], through61 = all[61];
        for (auto [start, step] : allowed) {
            assert(start >= 103 && step % 210 == 0);
            for (int d = step ? step : wheel; start + 12*d + 6 <= limit; d += wheel) {
                int last = limit - 12*d - 6;
                for (int a = start; a <= last; a += wheel) {
                    record(19, mask, a, d);
                    for (const auto& test : filters) {
                        if (test.rejects(a, d, image)) break;
                        record(test.p, mask, a, d);
                    }
                }
            }
        }
        std::cout << "mask " << mask << " classes " << allowed.size()
                  << " p19 " << all[19]-before << " p61 " << all[61]-through61 << '\n';
    }

    void report(const std::vector<Picture>& images) const {
        int previous = 0;
        std::cout << "prime all oriented fixed\n";
        for (int p = 19; p <= last_prime; ++p) {
            if (!prime(p)) continue;
            std::cout << p << ' ' << all[p] << ' ' << original[p] << ' ' << fixed[p] << '\n';
            if (all[p] <= 8 && all[p] != all[previous]) {
                for (auto [mask, a, d] : samples[p]) {
                    int next = 0;
                    for (Cell cell : images[mask]) {
                        int n = a + cell.offset(d);
                        for (int q = 2; q*q <= n; ++q) {
                            if (n % q == 0) {
                                if (next == 0 || q < next) next = q;
                                break;
                            }
                        }
                    }
                    assert(!next || next > p);
                    std::cout << "  mask " << mask << " a " << a << " D " << d
                              << " first divisor " << next << '\n';
                }
            }
            previous = p;
            if (all[p] == 1) {
                auto [mask, a, d] = samples[p][0];
                assert(!mask && a == 14'933'623 && d == 30'030);
                for (int r = 0; r < 13; ++r) {
                    for (int x = -6; x <= 6; ++x) {
                        bool marked = std::any_of(images[mask].begin(), images[mask].end(),
                            [=](Cell cell) {return r == cell.row && x == cell.x;});
                        assert(marked == prime(a + r*d + x));
                    }
                }
                return;
            }
        }
        assert(false && "raise the cutoff to finish the search");
    }
};
} // namespace

int main(int argc, char** argv) {
    assert(argc == 2);
    std::ifstream input(argv[1]);
    std::vector<Picture> images;
    Census result;
    for (int mask = 0; mask < 32; ++mask) {
        images.push_back(read_image(input));
        result.scan(mask, images.back());
    }
    result.report(images);
}
