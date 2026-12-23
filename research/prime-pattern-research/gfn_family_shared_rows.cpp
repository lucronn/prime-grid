// Check the wide-image scheduler with exact formal powers including the witness.
#include "gfn_family_shared_rows.h"
#include <cassert>
#include <gmpxx.h>
#include <iostream>

namespace {
using namespace shared_rows;
using Powers = std::array<mpz_class, 10>;
constexpr int witness = 9;

mpz_class integer(const Word& word) {
    mpz_class value;
    mpz_import(value.get_mpz_t(), word.limbs.size(), -1, sizeof(uint32_t), 0, 0, word.limbs.data());
    return value;
}

struct Interrupted {};

struct Formal {
    std::array<Powers, slots> images{};
    std::array<bool, slots> valid{};
    Powers target{};
    int squares = 0, products = 0, copies = 0, events = 0, cut = 0;
    bool decided = false;

    explicit Formal(const std::array<Word,4>& terms) {
        for (int slot = 0; slot < joint; ++slot) {
            images[slot][slot] = 1;
            valid[slot] = true;
        }
        target[seed] = mpz_class(1) << shift;
        for (int slot : {end1, end2, end3}) target[slot] = target[seed]-1;
        for (int slot : {record1, record2, record3, record4})
            target[slot] = (mpz_class(1) << width)-2;
        for (const auto& term : terms) target[witness] += integer(term);
    }

    void restart(int interrupt) {
        // Keep the storage from the previous attempt but invalidate all scratch.
        std::fill(valid.begin()+joint, valid.end(), false);
        cut = interrupt;
        squares = products = copies = events = 0;
        decided = false;
    }

    const Powers& read(int id) const {
        assert(id >= 0 && id < slots && valid[id]);
        return images[id];
    }

    void write(int dst, const Powers& value) {
        assert(dst >= joint && dst < slots);
        images[dst] = value;
        valid[dst] = true;
        if (++events == cut) throw Interrupted{};
    }

    void multiply(int dst, int left, int right) {
        Powers tmp = read(left);
        const auto& other = read(right);
        for (size_t i = 0; i < tmp.size(); ++i) tmp[i] += other[i];
        write(dst, tmp);
        ++products;
    }

    void copy(int dst, int src) {
        assert(dst != src);
        write(dst, read(src));
        ++copies;
    }

    void three(int dst) {
        Powers tmp{};
        tmp[witness] = 1;
        write(dst, tmp);
        ++copies;
    }

    void square(int dst, bool triple) {
        Powers tmp = read(dst);
        for (auto& x : tmp) x <<= 1;
        if (triple) ++tmp[witness];
        write(dst, tmp);
        ++squares;
    }

    bool same(int left, int right) {
        assert(left == result && right == end4 && read(right)[end4] == 1);
        assert(!decided);
        decided = true;
        return read(left) == target;
    }
};

void controls() {
    constexpr uintptr_t extent = 96u << 20;
    std::array<uintptr_t, slots> images{};
    for (int i = 0; i < slots; ++i) images[i] = (i+1)*extent;
    disjoint(images, extent);
    for (auto last : {images[0], images[slots-2]+extent-4, UINTPTR_MAX-extent+2}) {
        images.back() = last;
        try {
            disjoint(images, extent);
            assert(false);
        } catch (const std::invalid_argument&) {}
    }
    Word large;
    large.limbs.back() = 1u << 31;
    std::array<Word,4> invalid{large, large, Word{}, Word{}};
    Formal ops(invalid);
    try {
        compare(ops, invalid);
        assert(false);
    } catch (const std::overflow_error&) {
        assert(!ops.decided && !ops.events);
    }
}

void check() {
    std::array<Word,4> terms;
    for (auto& term : terms) {
        Bits bits;
        if (!std::cin.read(reinterpret_cast<char*>(bits.data()), bits.size()))
            throw std::runtime_error("truncated input");
        const auto c = corrections(bits);
        term = c.weighted;
        std::cout << integer(c.local).get_str(16) << ' ' << integer(term).get_str(16) << ' ';
    }
    Formal ops(terms);
    assert(compare(ops, terms));
    const int events = ops.events;
    for (int cut : {1, 3, 5, 6, 20, 101, events/2, events-1, events}) {
        ops.restart(cut);
        try {
            compare(ops, terms);
            assert(false);
        } catch (const Interrupted&) {
            assert(ops.events == cut && !ops.decided);
        }
        ops.restart(0);
        assert(compare(ops, terms) && ops.events == events);
    }
    std::cout << ops.squares << ' ' << ops.products << ' ' << ops.copies << '\n';
}
} // namespace

int main() {
    controls();
    while (std::cin.peek() != EOF) check();
}
