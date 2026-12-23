// Certify fractional parts of all (N_r - 1)/D in a monotone exponent rectangle.
#include <gmpxx.h>
#include <sys/resource.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <string>

#ifdef NDEBUG
#error Assertions are required for the digit certificates.
#endif

using Word = unsigned long;
using Wide = __uint128_t;
static_assert(GMP_NUMB_BITS == 64 && sizeof(Word) == 8);
constexpr Word slope = 5395326771760153551UL;
constexpr int guard = 64;
// One initial floor, at most 26 splits and 16 in-word updates.
constexpr Word max_error = 43 * 256;

int binary_exponent(int height, int r) {
    Wide numerator = Wide(slope)*r;
    assert((numerator >> 64) == ((numerator+r) >> 64));
    return 4*(height-r-2*int(numerator >> 64))+2;
}

int ternary_exponent(int r) {
    return 4*r+2;
}

mpz_class power3(int n) {
    assert(n >= 0);
    mpz_class y;
    mpz_ui_pow_ui(y.get_mpz_t(),3,n);
    return y;
}

struct Minimum {
    Word value = std::numeric_limits<Word>::max();
    int position = 0;
    void consider(Word y, int r) {
        if (y < value) {
            value = y;
            position = r;
        }
    }
};

struct Window {
    int height;
    int base;
    int cutoff;
    bool check_every_position;
    int reverse_last = 0;
    std::map<int,mpz_class> powers;
    Minimum below, above;
    int count = 0;
    Word worst = 0;

    Window(int h, int ell, int s, bool check) :
        height(h), base(ell), cutoff(s), check_every_position(check) {}

    int a(int r) const {
        if (reverse_last) return -binary_exponent(height,reverse_last+1-r);
        return binary_exponent(height, r);
    }

    mpz_class scaled(int r) const {
        // Exact floor of 2^64 (N_r - 1) / D, before taking the low word.
        int b = ternary_exponent(r);
        if (base == 2) {
            int shift = a(r)+guard-cutoff;
            mpz_class x = power3(b);
            if (shift >= 0) x <<= shift;
            else x >>= -shift;
            return x;
        }
        assert(base == 3 && b < cutoff);
        return (mpz_class(1) << (a(r)+guard)) / power3(cutoff-b);
    }

    void record(Word word, int r) {
        ++count;
        if (reverse_last) {
            r = reverse_last+1-r;
            constexpr Word tolerance = Word(1) << 24;
            if (word < tolerance || ~word < tolerance) {
                std::cout << "Near " << r << " " << word << '\n';
            }
        }
        below.consider(word,r);
        above.consider(~word,r);
        if (check_every_position) {
            Word error = scaled(r).get_ui() - word;
            assert(error < max_error);
            worst = std::max(worst,error);
        }
    }

    // The node stores the low guard+a(l)-a(h) bits. Right branches
    // multiply by 3^(4*step) and drop the change in binary exponent.
    void visit(int l, int h, const mpz_class &value) {
        if (a(l)-a(h) <= guard) {
            Wide x = value.get_ui() | (Wide(mpz_getlimbn(value.get_mpz_t(),1)) << guard);
            for (int r = l; r <= h; ++r) {
                record(Word(x), r);
                if (r < h) x = (x*81) >> (a(r)-a(r+1));
            }
            return;
        }
        int mid = (l+h)/2;
        mpz_class child;
        mpz_fdiv_r_2exp(child.get_mpz_t(),value.get_mpz_t(),guard+a(l)-a(mid));
        visit(l,mid,child);
        int step = mid+1-l;
        auto it = powers.find(step);
        if (it == powers.end()) it = powers.emplace(step,power3(4*step)).first;
        child = value*it->second;
        mpz_fdiv_r_2exp(child.get_mpz_t(),child.get_mpz_t(),guard+a(l)-a(h));
        child >>= a(l)-a(mid+1);
        visit(mid+1,h,child);
    }

    void scan(int l, int h) {
        assert(1 <= l && l <= h && h <= 52397582 && a(h) >= 2);
        assert(base == 2 ? a(l) < cutoff : ternary_exponent(h) < cutoff);
        mpz_class first = scaled(l);
        mpz_fdiv_r_2exp(first.get_mpz_t(),first.get_mpz_t(),guard+a(l)-a(h));
        visit(l,h,first);
        assert(count == h-l+1);
    }

    // Trace a common numerator divided by N_r - 1, from right to left.
    // A block starts with the whole approximate quotient. Its subtree uses
    // the same truncated powers as a forward scan with the exponents reversed.
    void reciprocal(int last, mpz_class value) {
        assert(1 <= last && last <= 52397582 && binary_exponent(height,last) >= 2);
        assert(!check_every_position && value > 0);
        reverse_last = last;
        constexpr int width = 65536;
        mpz_class multiplier = power3(4*width);
        for (int l = 1; l <= last; l += width) {
            int h = std::min(last,l+width-1);
            mpz_class block;
            mpz_fdiv_r_2exp(block.get_mpz_t(),value.get_mpz_t(),guard+a(l)-a(h));
            visit(l,h,block);
            if (h < last) {
                value *= multiplier;
                value >>= a(l)-a(h+1);
            }
        }
        assert(count == last);
    }
};

void controls() {
    int count = 0;
    Word worst = 0;
    for (int h = 7; h <= 2047; h = 2*h+1) {
        int last = 1;
        while (binary_exponent(h,last+1) >= 2) ++last;
        for (int base : {2,3}) {
            for (int width : {last/2,last}) {
                int lo = base == 2 ? last-width+1 : 1;
                int hi = lo+width-1;
                int s = base == 2 ? binary_exponent(h,lo)+1 : ternary_exponent(hi)+1;
                Window test(h,base,s,true);
                test.scan(lo,hi);
                count += test.count;
                worst = std::max(worst,test.worst);
            }
        }
    }
    std::cout << "Direct positions " << count << " maximum floor error " << worst << std::endl;
}

void comparison() {
    constexpr int h = 32767;
    int last = 1;
    while (binary_exponent(h,last+1) >= 2) ++last;
    for (int base : {2,3}) {
        int mid = last/2;
        int lo = base == 2 ? mid+1 : 1;
        int hi = base == 2 ? last : mid;
        int s = base == 2 ? binary_exponent(h,lo)+4 : ternary_exponent(hi)+4;
        Window test(h,base,s,false);
        auto start = std::clock();
        test.scan(lo,hi);
        auto end = std::clock();
        Minimum low, high;
        for (int r = lo; r <= hi; ++r) {
            Word exact = test.scaled(r).get_ui();
            low.consider(exact,r);
            high.consider(~exact,r);
        }
        auto direct = std::clock();
        assert(low.position == test.below.position && high.position == test.above.position);
        assert(low.value-test.below.value < max_error);
        assert(test.above.value-high.value < max_error);
        std::cout << "Base, positions, shared and direct CPU seconds " << base << " "
                  << test.count << " " << double(end-start)/CLOCKS_PER_SEC << " "
                  << double(direct-end)/CLOCKS_PER_SEC << std::endl;
    }
}

int main(int argc, char **argv) {
    if (argc == 5 && std::string(argv[1]) == "--reciprocal") {
        int h = std::stoi(argv[2]), last = std::stoi(argv[3]);
        std::ifstream input(argv[4]);
        mpz_class first;
        input >> std::hex >> first;
        assert(input);
        Window window(h,0,0,false);
        auto start = std::clock();
        window.reciprocal(last,first);
        rusage usage{};
        getrusage(RUSAGE_SELF, &usage);
        std::cout << "Reciprocal " << window.count << " "
                  << window.below.value << " " << window.below.position << " "
                  << window.above.value << " " << window.above.position << " "
                  << double(std::clock()-start)/CLOCKS_PER_SEC << " " << usage.ru_maxrss << std::endl;
        return 0;
    }
    controls();
    if (argc == 1) {
        comparison();
        return 0;
    }
    assert(argc == 4);
    int base = std::stoi(argv[1]);
    int split = std::stoi(argv[2]);
    int s = std::stoi(argv[3]);
    constexpr int height = 83048203;
    int lo = base == 2 ? split+1 : 1;
    int hi = base == 2 ? 52397582 : split-1;
    assert(s == (base == 2 ? binary_exponent(height,split) : ternary_exponent(split)));
    auto start = std::clock();
    Window window(height,base,s,false);
    window.scan(lo,hi);
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    std::cout << "Window " << base << " " << s << " " << window.count << " "
              << window.below.value << " " << window.below.position << " "
              << window.above.value << " " << window.above.position << " "
              << double(std::clock()-start)/CLOCKS_PER_SEC << " " << usage.ru_maxrss << std::endl;
    assert(window.below.value > (Word(1) << 30));
    assert(window.above.value > (Word(1) << 30));
}
