// All roots of the interval sieve, paired by sign and lifted only on matches.
#include "gfn_theta_lift.h"

#include <algorithm>
#include <array>
#include <cstdio>
#include <ctime>
#include <iostream>
#include <vector>

constexpr Word first = 631914000005;
constexpr Word stride = 150;
constexpr Word count = 5510000;
constexpr Word length = Word(1) << 22;

struct Orbit {
    Word q, step, reciprocal, offset, midpoint;

    Orbit(Word prime, Word multiplier, Word start, Word size)
        : q(prime), step(multiplier), reciprocal((Wide(step) << 64)/q),
          offset(start), midpoint((start+size/2) % q) {
        midpoint = std::min(midpoint, q-midpoint);
    }

    Word next(Word x) const {
        Word floor = (Wide(x)*reciprocal) >> 64;
        // Exact difference is below 2q and fits in the low word.
        Word reduced = x*step-floor*q;
        return reduced < q ? reduced : reduced-q;
    }

    template<typename Callback>
    void locate(Word x, Word size, Callback hit) const {
        // Folding the circle cannot increase distance. Check both signs
        // explicitly for the few residues inside the folded interval.
        Word folded = std::min(x, q-x);
        if (folded+size/2-midpoint > size) return;
        Word plus = x >= offset ? x-offset : x+q-offset;
        Word minus = q-x >= offset ? q-x-offset : 2*q-x-offset;
        if (plus < size) hit(plus);
        if (minus < size) hit(minus);
    }
};

void controls() {
    for (Word q : {17, 41, 97}) {
        for (Word start = 0; start < q; ++start) {
            for (Word size : {1, 2, 5, 8, 11}) {
                const Orbit orbit(q, q-3, start, size);
                std::array<int, 11> visits{};
                for (Word x = 1; x <= q/2; ++x) {
                    assert(orbit.next(x) == (x*(q-3)) % q);
                    orbit.locate(x, size, [&](Word i) { ++visits[i]; });
                }
                for (Word i = 0; i < size; ++i)
                    assert(visits[i] == ((start+i) % q != 0));
            }
        }
    }
    lift_control<22>();
}

struct Board {
    std::vector<unsigned char> live = std::vector<unsigned char>(count, 1);
    int columns = 0, hits = 0, squares = 0;

    void screen(Word q) {
        constexpr int lanes = 8;
        assert(q > count && q < (Word(1) << 37) && (q-1) % (2*length) == 0);
        Word base = 2;
        while (power(base, (q-1)/2, q) != q-1) ++base;
        const Word generator = power(base, (q-1)/(2*length), q);
        assert(power(generator, length, q) == q-1);
        const Word inverse_stride = power(stride, q-2, q);
        const Word start = Wide(first)*inverse_stride % q;
        const Word scale = Wide(inverse_stride)*power(q/2+1, 40, q) % q;
        const Word step = power(generator, 2, q);
        const Orbit orbit(q, power(step, lanes, q), start, count);
        const ScaledProduct mul(q);
        const Lift target(Wide(q)*q-1, q);
        auto hit = [&](Word index) {
            Lift check(Wide(first+stride*index) << 40, q);
            for (int i = 0; i < 22; ++i) check.square(mul);
            assert(check.lo == target.lo);
            squares += check.hi == target.hi;
            live[index] = 0;
            ++hits;
        };
        std::array<Word, lanes> seeds;
        seeds[0] = Wide(scale)*generator % q;
        for (int i = 1; i < lanes; ++i) seeds[i] = Wide(seeds[i-1])*step % q;
        auto roots = seeds;
        for (Word j = 0; j < length/(2*lanes); ++j) {
            for (auto& x : roots) {
                orbit.locate(x, count, hit);
                x = orbit.next(x);
            }
        }
        for (int i = 0; i < lanes; ++i) assert(roots[i] == q-seeds[i]);
        ++columns;
    }

    void report(int bits) const {
        auto survivors = std::count(live.begin(), live.end(), 1);
        std::fprintf(stderr, "%d bits, primes %d, hits %d, squares %d, live %ld\n",
                     bits, columns, hits, squares, static_cast<long>(survivors));
    }
};

struct Segment {
    int left, right, visits;
    int span() const { return right-left+1; }
};

Segment budget(const std::vector<unsigned char>& live, int& cursor, int bits) {
    if (bits == 0) {
        while (!live.at(cursor)) ++cursor;
        int index = cursor++;
        return {index, index, 0};
    }
    const auto a = budget(live, cursor, bits-1);
    const auto b = budget(live, cursor, bits-1);
    const int cost = std::min(a.span(), b.span())+std::max(a.visits, b.visits);
    assert(cost <= b.right-a.left);
    if (bits >= 20)
        std::fprintf(stderr, "depth %d, span [%d,%d], costs %d %d, max %d\n",
                     bits, a.left, b.right, a.span(), b.span(), cost);
    return {a.left, b.right, cost};
}

int main() {
    controls();
    Board board;
    const auto start = std::clock();
    Word q, last = 0;
    while (std::cin >> q) {
        assert(q > last);
        for (int bits : {32, 36}) {
            if (last < (Word(1) << bits) && q > (Word(1) << bits)) {
                board.report(bits);
                std::fprintf(stderr, "orbit CPU %.3f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
            }
        }
        board.screen(q);
        last = q;
    }
    assert(std::cin.eof() && (board.columns == 44 || board.columns == 1264));
    board.report(board.columns == 44 ? 32 : 37);
    std::fprintf(stderr, "orbit CPU %.3f\n", double(std::clock()-start)/CLOCKS_PER_SEC);
    assert(board.squares == 0);
    int cursor = 0;
    const auto panel = budget(board.live, cursor, 22);
    if (board.columns == 1264) {
        assert(board.hits == 1488947 && panel.left == 0 && panel.right == 5498434);
        assert(panel.visits == 5498425);
    }
    return std::fwrite(board.live.data(), 1, count, stdout) != count;
}
