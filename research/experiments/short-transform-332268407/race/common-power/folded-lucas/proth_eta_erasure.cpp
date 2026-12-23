// Recover weighted bins from one moment per possible bin. Input starts
// with the low-bit-first mask of every trial survivor, including overshoot.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Word = std::uint32_t;
using Wide = std::uint64_t;
using Row = std::vector<Word>;
constexpr Word prime = 469'762'049;
constexpr Word width = 1u << 15;
constexpr Word stride = (prime - 1) / width;
constexpr Word length = 1u << 26;
constexpr Word population = 5'438'811;
constexpr Word unknown = prime;

static Word add(Word a, Word b) {
    return a + b >= prime ? a + b - prime : a + b;
}

static Word sub(Word a, Word b) {
    return a >= b ? a - b : a + prime - b;
}

static Word mul(Word a, Word b) {
    return Wide(a) * b % prime;
}

static Word power(Word x, Word exponent) {
    Word result = 1;
    while (exponent) {
        if (exponent & 1) result = mul(result, x);
        x = mul(x, x);
        exponent >>= 1;
    }
    return result;
}

struct Point {
    Word t;
    Word x;
};

struct Bucket {
    std::vector<Point> points;
    Row polynomial;
    Row moments;

    void initialize() {
        // Monic product of (X - x), in ascending coefficient order.
        polynomial = {1};
        for (auto [t, x] : points) {
            polynomial.push_back(0);
            for (std::size_t i = polynomial.size() - 1; i; --i)
                polynomial[i] = sub(polynomial[i - 1], mul(x, polynomial[i]));
            polynomial[0] = sub(0, mul(x, polynomial[0]));
        }
    }

    Word predict(Word s) const {
        const Word k = points.size();
        if (s < k) return unknown;
        Word sum = 0;
        for (Word i = 0; i < k; ++i)
            sum = add(sum, mul(polynomial[i], moments[s - k + i]));
        return sub(0, sum);
    }

    // At each root, the numerator equals its weight times the derivative.
    void emit() const {
        const Word k = points.size();
        Row numerator(k);
        for (Word i = 0; i < k; ++i)
            for (Word j = 0; j < k - i; ++j)
                numerator[i] = add(numerator[i], mul(polynomial[i + j + 1], moments[j]));
        for (const auto& point : points) {
            Word value = 0;
            for (Word i = k; i; --i) value = add(mul(value, point.x), numerator[i - 1]);
            if (value == 0) continue;
            Word derivative = 0;
            for (Word i = k; i; --i)
                derivative = add(mul(derivative, point.x), mul(i, polynomial[i]));
            if (!derivative) throw std::runtime_error("repeated root");
            const Word record[] = {point.t, mul(value, power(derivative, prime - 2))};
            std::cout.write(reinterpret_cast<const char*>(record), sizeof(record));
        }
    }
};

// Splitting the frequency index by parity pairs roots y and -y.
// Row s needs an even-child value if either count exceeds s, and
// an odd-child value if both do. Write thresholds in frequency order.
static void plan(Row& counts, Row& need, Word offset, Word step) {
    const Word n = width / step;
    if (n == 1) {
        need[offset] = counts[0];
        return;
    }
    Row both(n / 2);
    for (Word i = 0; i < n / 2; ++i) {
        both[i] = std::min(counts[i], counts[i + n / 2]);
        counts[i] = std::max(counts[i], counts[i + n / 2]);
    }
    plan(counts, need, offset, step * 2);
    plan(both, need, offset + step, step * 2);
}

static void recover(Word* values, Word* work, const Row& samples, const Row& roots,
                    Word offset, Word step) {
    const Word n = width / step;
    if (n == 1) {
        if ((values[0] == unknown) != (samples[offset] != unknown))
            throw std::runtime_error("sample schedule mismatch");
        if (values[0] == unknown) values[0] = samples[offset];
        return;
    }
    const Word half = n / 2;
    Word* sums = work;
    Word* differences = work + half;
    for (Word i = 0; i < half; ++i) {
        const Word a = values[i], b = values[i + half];
        sums[i] = a == unknown || b == unknown ? unknown : add(a, b);
    }
    recover(sums, work + n, samples, roots, offset, 2 * step);
    for (Word i = 0; i < half; ++i) {
        const Word a = values[i], b = values[i + half];
        if (a == unknown && b == unknown) {
            differences[i] = unknown;
            continue;
        }
        const Word delta = a == unknown ? sub(sums[i], add(b, b)) : sub(add(a, a), sums[i]);
        differences[i] = mul(roots[i * step], delta);
    }
    recover(differences, work + n, samples, roots, offset + step, 2 * step);
    for (Word i = 0; i < half; ++i) {
        const Word delta = mul(differences[i], roots[width - i * step]);
        values[i] = mul(add(sums[i], delta), (prime + 1) / 2);
        values[i + half] = mul(sub(sums[i], delta), (prime + 1) / 2);
    }
}

// Ordinary positive-sign transform for the limited source in the replay.
static void forward(Row& values, const Row& roots) {
    for (Word i = 1, j = 0; i < width; ++i) {
        Word bit = width / 2;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) std::swap(values[i], values[j]);
    }
    for (Word half = 1; half < width; half *= 2) {
        const Word step = width / (2 * half);
        for (Word start = 0; start < width; start += 2 * half) {
            for (Word i = 0; i < half; ++i) {
                const Word a = values[start + i];
                const Word b = mul(values[start + i + half], roots[i * step]);
                values[start + i] = add(a, b);
                values[start + i + half] = sub(a, b);
            }
        }
    }
}

static Word read_word() {
    Word value;
    if (!std::cin.read(reinterpret_cast<char*>(&value), sizeof(value)))
        throw std::runtime_error("short input");
    return value;
}

static void write_words(const Row& values) {
    std::cout.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(Word));
}

int main(int argc, char** argv) try {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    const std::string mode = argc == 2 ? argv[1] : "";
    if (mode != "--plan" && mode != "--encode" && mode != "--recover")
        throw std::runtime_error("expected --plan, --encode or --recover");
    const auto start = std::chrono::steady_clock::now();
    std::vector<unsigned char> mask(length / 8);
    if (!std::cin.read(reinterpret_cast<char*>(mask.data()), mask.size()))
        throw std::runtime_error("short mask");
    const Word generator = power(3, stride);
    Row roots(width + 1, 1);
    std::unordered_map<Word, Word> index;
    index.reserve(width);
    for (Word i = 0; i < width; ++i) {
        index.emplace(roots[i], i);
        roots[i + 1] = mul(roots[i], generator);
    }
    if (index.size() != width || roots[width] != 1)
        throw std::runtime_error("incorrect generator");
    const Word base = power(2, 332'192'807);
    auto label = [base](Word t) { return add(1, mul(base, 2 + 3 * t)); };
    auto selected = [&mask](Word t) { return t < length && (mask[t / 8] >> (t % 8) & 1); };
    std::vector<Bucket> buckets(width);
    Row counts(width), need(width);
    for (Word t = 0; t < length; ++t) {
        if (!selected(t)) continue;
        const Word x = label(t);
        const Word i = index.at(power(x, stride));
        ++counts[i];
        if (mode == "--recover") buckets[i].points.push_back({t, x});
    }
    if (mode == "--plan") write_words(counts);
    plan(counts, need, 0, 1);
    const Word height = *std::max_element(need.begin(), need.end());
    if (height != 223 || std::accumulate(need.begin(), need.end(), 0u) != population)
        throw std::runtime_error("incorrect support");
    if (mode == "--plan") {
        write_words(need);
    } else if (mode == "--encode") {
        struct Edge { Word bucket, x, term; };
        std::vector<Edge> edges;
        const Word size = read_word();
        for (Word i = 0; i < size; ++i) {
            const Word t = read_word(), weight = read_word();
            if (!selected(t) || weight >= prime) throw std::runtime_error("bad edge");
            const Word x = label(t);
            edges.push_back({index.at(power(x, stride)), x, weight});
        }
        for (Word s = 0; s < height; ++s) {
            Row values(width), packed;
            for (auto& edge : edges) {
                values[edge.bucket] = add(values[edge.bucket], edge.term);
                edge.term = mul(edge.term, edge.x);
            }
            forward(values, roots);
            for (Word r = 0; r < width; ++r)
                if (s < need[r]) packed.push_back(values[r]);
            write_words(packed);
        }
    } else {
        for (auto& bucket : buckets) {
            bucket.moments.reserve(height);
            bucket.initialize();
        }
        Row values(width), work(2 * width);
        for (Word s = 0; s < height; ++s) {
            Row samples(width, unknown);
            for (Word r = 0; r < width; ++r) {
                if (s < need[r]) {
                    samples[r] = read_word();
                    if (samples[r] >= prime) throw std::runtime_error("moment outside field");
                }
                values[r] = buckets[r].predict(s);
            }
            recover(values.data(), work.data(), samples, roots, 0, 1);
            for (Word i = 0; i < width; ++i) buckets[i].moments.push_back(values[i]);
        }
        for (const auto& bucket : buckets) bucket.emit();
    }
    if (std::cin.peek() != EOF) throw std::runtime_error("extra input");
    if (!std::cout) throw std::runtime_error("output failure");
    const auto stop = std::chrono::steady_clock::now();
    std::cerr << mode << " seconds " << std::chrono::duration<double>(stop - start).count() << '\n';
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
