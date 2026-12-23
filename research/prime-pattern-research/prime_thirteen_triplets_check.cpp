// Single-pattern replay. Compile with clang++ -std=c++17 -O3.
// Usage: ./check HIGH [MASK [LOW [WIDTH [--survivors]]]]. Inclusive starts.
// --survivors lists rough tuples above 719 before testing primality.
// MASK is a six-of-eight row bit mask. The default 231 uses 0,1,2,5,6,7.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertion checks
#endif

namespace {
using Word = std::uint64_t;
using Wide = __uint128_t;
using Pattern = std::array<int,12>;
constexpr int cut = 719;
constexpr int step = 30030;
constexpr int default_rows = 0xe7;

bool small_prime(int n) {
    if (n < 2) return false;
    for (int d = 2; d*d <= n; ++d)
        if (n%d == 0) return false;
    return true;
}

// Only used on odd candidates exceeding the entire small-prime filter.
// The first seven prime bases are deterministic below 341,550,071,728,321.
bool prime(Word n) {
    assert(n > cut && (n & 1) && n < (Word(1)<<43));
    // Montgomery product with R = 2^64. Since n < 2^43 the unreduced
    // addition fits in 128 bits, and a single final subtraction suffices.
    Word inverse = 1;
    for (int i = 0; i < 6; ++i) inverse *= 2-n*inverse;
    auto multiply = [&](Word x, Word y) {
        Wide product = Wide(x)*y;
        Word multiple = -Word(product)*inverse;
        Word result = (product+Wide(multiple)*n) >> 64;
        return result < n ? result : result-n;
    };
    Word one = (-n)%n;  // R mod n
    int twos = __builtin_ctzll(n-1);
    Word exponent = (n-1) >> twos;
    Word first = Word(1) << (63-__builtin_clzll(exponent));
    for (Word base : {2,3,5,7,11,13,17}) {
        Word factor = (base*one)%n;
        Word value = factor;
        for (Word bit = first >> 1; bit; bit >>= 1) {
            value = multiply(value,value);
            if (bit & exponent) value = multiply(value,factor);
        }
        if (value == one || value == n-one) continue;
        for (int pass = 1; pass < twos && value != n-one; ++pass)
            value = multiply(value,value);
        if (value != n-one) return false;
    }
    return true;
}

std::vector<bool> allowed(int modulus, const Pattern& offsets) {
    std::vector<bool> ok(modulus,true);
    for (int d : offsets) ok[(modulus-d%modulus)%modulus] = false;
    return ok;
}

struct Wheel {
    // Keep the last two primes separate. For each first-part residue r,
    // select j where r + j*head survives the second part of the wheel.
    Word head = 1;
    int tail = 1;
    std::vector<Word> residues{0};
    std::vector<std::vector<int>> translations;

    Wheel(Word span, const Pattern& offsets) {
        for (int p : {2,3,5,7,17,19,23,29}) {
            if (p > 2 && head*p > span) break;
            auto ok = allowed(p,offsets);
            std::vector<Word> next;
            for (int i = 0; i < p; ++i)
                for (Word r : residues)
                    if (ok[(r+i*head)%p]) next.push_back(r+i*head);
            head *= p;
            residues.swap(next);
        }
        for (int p : {37,41})
            if (32*head*tail*p <= span) tail *= p;
        std::vector<bool> ok(tail,true);
        for (int p : {37,41}) {
            if (tail%p) continue;
            auto good = allowed(p,offsets);
            for (int i = 0; i < tail; ++i)
                if (!good[i%p]) ok[i] = false;
        }
        translations.resize(tail);
        for (int r = 0; r < tail; ++r)
            for (int j = 0; j < tail; ++j)
                if (ok[(r+j*head)%tail]) translations[r].push_back(j);
    }
};

struct Filters {
    std::array<std::vector<Word>,cut+1> masks;
    std::vector<int> remaining;

    Filters(Word period, const Pattern& offsets) {
        // One lookup tests the same prime divisor at all 64 starts.
        for (int p = 2; p <= cut; ++p) {
            if (!small_prime(p) || period%p == 0) continue;
            if (p > 139 || (p <= 41 && p != 11 && p != 13 && p != 31))
                remaining.push_back(p);
            auto ok = allowed(p,offsets);
            masks[p].resize(p);
            for (int bit = 0; bit < 64; ++bit)
                for (int r = 0; r < p; ++r)
                    if (ok[(r+bit*period)%p]) masks[p][r] |= Word(1)<<bit;
        }
        masks[143].resize(143);
        for (int r = 0; r < 143; ++r)
            masks[143][r] = masks[11][r%11] & masks[13][r%13];
    }

    template<int... P>
    Word screen(Word n, Word bits) const {
        // Fixed moduli let the compiler avoid a division per early test.
        return (bits & ... & masks[P][n%P]);
    }

    Word filter(Word n, Word bits) const {
        bits = screen<143,31,43,47,53,59,61,67,71,73,79>(n,bits);
        if (!bits) return 0;
        bits = screen<83,89,97,101,103,107,109>(n,bits);
        if (!bits) return 0;
        bits = screen<113,127,131,137,139>(n,bits);
        for (int p : remaining) {
            if (!bits) break;
            bits &= masks[p][n%p];
        }
        return bits;
    }
};

void search(Word low, Word high, const Pattern& offsets, std::vector<Word>& hits, bool rough) {
    const Wheel wheel(high-low+1,offsets);
    const Word period = wheel.head*wheel.tail;
    const Filters filters(period,offsets);
    Word batches = 0, survived = 0;
    for (Word base = low/period*period; base <= high; base += 64*period) {
        for (Word r : wheel.residues) {
            for (int j : wheel.translations[r%wheel.tail]) {
                Word first = base+r+j*wheel.head;
                if (first > high) break;
                Word bits = ~Word(0);
                if (first < low) bits &= ~Word(1);
                if (first+63*period > high) bits &= ~Word(0) >> (63-(high-first)/period);
                if (!bits) continue;
                ++batches;
                bits = filters.filter(first,bits);
                while (bits) {
                    Word n = first+period*__builtin_ctzll(bits);
                    bits &= bits-1;
                    ++survived;
                    if (rough || std::all_of(offsets.begin(),offsets.end(),[n](int d){return prime(n+d);}))
                        hits.push_back(n);
                }
            }
        }
    }
    std::cerr << "Wheel " << period << " batches " << batches
              << " survivors above " << cut << ' ' << survived << '\n';
}
} // namespace

int main(int argc, char** argv) {
    const bool rough = argc == 6 && std::string(argv[5]) == "--survivors";
    if (argc < 2 || (argc > 5 && !rough)) {
        std::cerr << "Usage: check HIGH [MASK [LOW [WIDTH [--survivors]]]]\n";
        return 2;
    }
    Word high = std::stoull(argv[1]);
    Word rows = argc > 2 ? std::stoull(argv[2],nullptr,0) : default_rows;
    Word low = argc > 3 ? std::stoull(argv[3]) : 1;
    int width = argc > 4 ? std::stoi(argv[4]) : 4;
    if (width != 4 && width != 8) return 2;
    int diagonal = 4*step-width;
    if (!low || low > high || high > (Word(1)<<42) || rows > 255 || __builtin_popcountll(rows) != 6)
        return 2;
    Pattern offsets{};
    int index = 0;
    for (int row = 0; row < 8; ++row)
        if ((rows >> row) & 1)
            for (int gap : {0,diagonal}) offsets[index++] = step*row+gap;
    assert(index == 12);
    std::vector<Word> hits;
    if (rough) low = std::max<Word>(low,cut+1);
    // A small prime may be one of the twelve values and is then allowed.
    for (; low <= cut && low <= high; ++low)
        if (std::all_of(offsets.begin(),offsets.end(),[low](int d){return small_prime(int(low)+d);}))
            hits.push_back(low);
    if (low <= high) search(low,high,offsets,hits,rough);
    std::sort(hits.begin(),hits.end());
    assert(std::adjacent_find(hits.begin(),hits.end()) == hits.end());
    for (Word n : hits) std::cout << n << '\n';
    std::cerr << "Row mask " << rows << " hits " << hits.size() << '\n';
}
