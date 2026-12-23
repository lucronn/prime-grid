// Screen the next full band plus the high-yield part of the following band.
#include "grid_parallel_pelldiskmiddenserectsigncubic.hpp"
#include <bit>

constexpr Word prior = Word{1} << 40;
constexpr Word cutoff = Word{1} << 42;

struct Product {
    int number, left, right;
};

struct Plan {
    std::array<bool, upper> ready{};
    std::vector<Product> products;

    explicit Plan(const Range& range) {
        // Split at the most balanced factor pair. Only build values needed
        // by a column or an earlier factor pair, in topological order.
        for (int s = lower; s < upper; ++s)
            if (s % 257) prepare(range, s);
    }

    void prepare(const Range& range, int n) {
        if (ready[n] || range.divisor[n] == n) return;
        int left = range.divisor[n];
        for (int test = left + 1; test * test <= n; ++test)
            if (n % test == 0) left = test;
        prepare(range, left);
        prepare(range, n / left);
        products.push_back({n, left, n / left});
        ready[n] = true;
    }
};

// In the prime-power chain use representatives below 2p. Before the
// correction the double product is < 4p^2 < p*2^64, so this is closed.
Word lazy(const Field& f, Word x, Word y) {
    Wide product = Wide(x) * y;
    Word correction = Word(product) * f.neg_inverse;
    return (product + Wide(correction) * f.p) >> 64;
}

struct Matcher {
    const Range& range;
    Plan plan;
    std::array<Word, 29000> powers;
    std::array<uint16_t, upper> next;
    std::array<uint16_t, 16384> head;
    std::vector<Word> prefix;
    std::vector<int32_t> log;

    explicit Matcher(const Range& r) : range(r), plan(r), prefix(r.rows.size() + 1) {}

    void index(const Field& f) {
        constexpr int lanes = 8;
        for (size_t i = 0; i < range.bases.size(); i += lanes) {
            size_t count = std::min<size_t>(lanes, range.bases.size() - i);
            Word values[lanes]{};
            for (size_t j = 0; j < count; ++j)
                values[j] = f.encode(range.bases[i + j]);
            for (int level = 0; level < 8; ++level) {
                for (Word& x : values) {
                    Word y = lazy(f, lazy(f, x, x), x);
                    x = lazy(f, y, y);
                }
            }
            for (size_t j = 0; j < count; ++j) {
                Word x = values[j];
                powers[range.bases[i + j]] = x >= f.p ? x - f.p : x;
            }
        }
        for (auto [n, left, right] : plan.products)
            powers[n] = f.mul(powers[left], powers[right]);
        head.fill(0);
        for (int s = lower; s < upper; ++s) {
            if (s % 257 == 0) continue;
            auto& slot = head[powers[s] % head.size()];
            next[s] = slot;
            slot = s;
        }
    }

    void lookup(Word target, size_t row) {
        for (int s = head[target % head.size()]; s; s = next[s])
            if (powers[s] == target) log.push_back(row * width + s - lower);
    }

    void scan(const Field& f, int k, Word coefficient, Word root, Word other) {
        if (!f.primitive_sixth(root) || (other && !f.primitive_sixth(other)))
            throw std::logic_error("invalid sixth root");
        log.push_back(-k);
        index(f);
        prefix[0] = f.one;
        for (size_t i = 0; i < range.rows.size(); ++i)
            prefix[i+1] = f.mul(prefix[i], powers[range.rows[i]]);
        Word inverse = f.power(f.mul(coefficient, prefix.back()), f.p - 2);
        for (size_t row = range.rows.size(); row-- > 0;) {
            Word scale = f.mul(inverse, prefix[row]);
            inverse = f.mul(inverse, powers[range.rows[row]]);
            lookup(f.mul(scale, root), row);
            if (other) lookup(f.mul(scale, other), row);
        }
    }

    bool process(const Field& f, int k, Word coefficient) {
        // z = X^k. For k coprime to three this identifies at most one
        // of the two roots. Otherwise both are possible or neither is.
        Word z = f.power(coefficient, k);
        Word root, other = 0;
        if (k % 3 == 0) {
            if (z != (k % 2 ? f.p - f.one : f.one)) return false;
            Word w = f.one;
            for (Word b = 2; w == f.one; ++b)
                w = f.power(f.encode(b), (f.p - 1) / 3);
            root = f.p - w;
            other = f.one + w;
            if (other >= f.p) other -= f.p;
        } else {
            root = k % 2 ? z : f.p - z;
            if (!f.primitive_sixth(root)) return false;
            if (k % 6 == 2 || k % 6 == 5)
                root = f.one >= root ? f.one - root : f.one + f.p - root;
        }
        scan(f, k, coefficient, root, other);
        return true;
    }
};

// Compare the same number of active primes in each order, after planning.
int compare(const Range& range) {
    constexpr int count = 5000;
    std::array<std::array<int, count>, 2> plans;
    for (auto& plan : plans)
        for (int& k : plan)
            if (!(std::cin >> k) || k <= 0 || size_t(k) >= range.composite.size() ||
                range.composite[k]) return 1;
    for (int plan : {0, 1, 1, 0}) {
        Matcher matcher(range);
        auto start = std::clock();
        for (int k : plans[plan]) {
            Field f(Word(k) * step + 1);
            Word a = f.mul(f.power(f.encode(2), 403), f.encode(61487 * 21523));
            if (!matcher.process(f, k, f.power(a, degree))) return 1;
        }
        std::cerr << "plan " << plan << " CPU "
                  << double(std::clock() - start) / CLOCKS_PER_SEC << '\n';
        std::cout.write(reinterpret_cast<const char*>(matcher.log.data()),
                        matcher.log.size() * sizeof(int32_t));
    }
    return std::cout.flush() ? 0 : 1;
}

int main() {
    const rlimit budget{14, 15};
    if (setrlimit(RLIMIT_CPU, &budget) || setpriority(PRIO_PROCESS, 0, 19)) return 1;
    std::string mode;
    if (!(std::cin >> mode)) return 1;
    if (std::endian::native != std::endian::little) return 1;
    Range range(43);
    if (mode == "compare") return compare(range);
    if (mode != "roots" && mode != "cubic") return 1;
    Grid cubic(range);
    Matcher matcher(range);
    int eligible = 0, singles = 0, doubles = 0;
    for (size_t k = (prior - 1) / step + 1; k < range.composite.size(); ++k) {
        if (range.composite[k]) continue;
        Field f(Word(k) * step + 1);
        if (f.p > cutoff && k % 3) continue;
        ++eligible;
        Word a = f.mul(f.power(f.encode(2),403), f.encode(61487 * 21523));
        Word coefficient = f.power(a, degree);
        if (mode == "roots") {
            if (!matcher.process(f, k, coefficient)) continue;
        } else {
            if (!f.active(coefficient, k)) continue;
            cubic.screen(f, a, coefficient);
        }
        if (k % 3) ++singles;
        else ++doubles;
    }
    std::cerr << mode << " eligible " << eligible << " singles " << singles
              << " doubles " << doubles << " column products " << matcher.plan.products.size()
              << " incidences " << (mode == "roots" ? matcher.log.size() - singles - doubles
                                                   : cubic.matches - cubic.rejected)
              << " CPU " << double(std::clock()) / CLOCKS_PER_SEC << '\n';
    if (mode == "roots")
        std::cout.write(reinterpret_cast<const char*>(matcher.log.data()),
                        matcher.log.size() * sizeof(int32_t));
    else
        std::cout.write(reinterpret_cast<const char*>(cubic.mask.data()), cubic.mask.size());
    return std::cout.flush() ? 0 : 1;
}
