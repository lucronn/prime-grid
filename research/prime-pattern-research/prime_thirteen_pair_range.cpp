// All 13-by-13 squares with at least thirteen horizontal pairs at gap six.
#include "prime_thirteen_ranks_sieve.hpp"
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <string>

namespace {
using Wide = std::int64_t;
using Word = std::uint64_t;
constexpr int side = 13, span = 12*step+6;
constexpr int rows = 52*1024;
constexpr int words = (rows+12+63)/64;
using Column = std::array<Word,words>;
using Slice = std::array<Word,5>;

std::vector<int> divisors(Wide upper) {
    std::vector<int> result;
    for (int p = 3; Wide(p)*p <= upper; p += 2) {
        bool prime = true;
        for (int q : result) {
            if (q*q > p) break;
            if (p%q == 0) {
                prime = false;
                break;
            }
        }
        if (prime) result.push_back(p);
    }
    return result;
}

void report(Wide start, int two, int six, int vertical, int marks, int centers) {
    std::cout << start << ' ' << two << ' ' << six << ' ' << vertical
              << ' ' << marks << ' ' << centers << '\n';
}

// Include the exceptional primes of the wheel by scanning the first block directly.
void first_block(Wide last) {
    std::vector<bool> prime(step+span,true);
    prime[0] = prime[1] = false;
    for (int p = 2; p*p < int(prime.size()); ++p)
        if (prime[p])
            for (int n = p*p; n < int(prime.size()); n += p) prime[n] = false;
    for (int a = 7; a < step && a <= last; ++a) {
        int two = 0, six = 0, vertical = 0, marks = 0, centers = 0;
        for (int i = 0; i < side; ++i) {
            int n = a+i*step;
            centers += prime[n];
            for (int j = -6; j <= 6; ++j) {
                if (!prime[n+j]) continue;
                ++marks;
                two += j <= 4 && prime[n+j+2];
                six += j <= 0 && prime[n+j+6];
                vertical += i < 12 && prime[n+j+step];
            }
        }
        if (six >= 13) report(a,two,six,vertical,marks,centers);
    }
}

int bits(Word value) {
    return __builtin_popcountll(value);
}

struct Shape {
    std::vector<int> offsets, centers, indices;
    std::vector<std::pair<int,int>> gaps, twins;

    void check(const Slice& slice, Wide block, int count, Wide last) const {
        // Each run of 13 possible starts spans 25 rows. A set bit in a
        // gap-six mask contributes at most once to a particular square.
        std::array<Word,3> paired{};
        for (int j = 0; j < int(gaps.size()); ++j) {
            auto [a,b] = gaps[j];
            paired[j] = slice[a] & slice[b];
        }
        for (int i = 0; i < count; i += side) {
            int capacity = 0;
            for (Word m : paired) capacity += bits((m >> i) & 0x1ffffff);
            if (capacity < side) continue;
            for (int j = i; j < std::min(count,i+side); ++j) {
                Word mask = Word(8191) << j;
                int six = 0;
                for (Word m : paired) six += bits(m & mask);
                if (six < side) continue;
                int two = 0, vertical = 0, marks = 0;
                for (auto [a,b] : twins) two += bits(slice[a] & slice[b] & mask);
                for (Word m : slice) {
                    Word column = m & mask;
                    vertical += bits(column & (column >> 1));
                    marks += bits(column);
                }
                for (int r : centers) {
                    Wide start = (block+j)*step+r;
                    if (start > last) continue;
                    int middle = 0;
                    for (int k = 0; k < int(offsets.size()); ++k)
                        if (offsets[k] == r) middle = bits(slice[k] & mask);
                    report(start,two,six,vertical,marks,middle);
                }
            }
        }
    }
};

struct Wheel {
    std::vector<int> residues;
    std::vector<Shape> shapes;

    Wheel() {
        // One usable pair of columns would have to be full. Modulo 17
        // that is impossible once all values exceed 17.
        for (int r = 0; r < 17; ++r) {
            bool hit = false;
            for (int k = 0; k < side; ++k)
                hit |= (r+k*step)%17 == 0 || (r+k*step+6)%17 == 0;
            assert(hit);
        }
        std::map<std::vector<int>,std::vector<int>> groups;
        std::set<int> cols;
        int retained = 0;
        for (int r = 0; r < step; ++r) {
            std::vector<int> offsets;
            for (int v = r-6; v <= r+6; ++v)
                if (std::gcd(v,step) == 1) offsets.push_back(v);
            int edges = 0;
            for (int v : offsets) edges += std::binary_search(offsets.begin(),offsets.end(),v+6);
            if (edges < 2) continue;
            assert(edges <= 3 && offsets.size() <= 5 && offsets.front() > 0 && offsets.back() < step);
            ++retained;
            groups[offsets].push_back(r);
            cols.insert(offsets.begin(),offsets.end());
        }
        residues.assign(cols.begin(),cols.end());
        for (const auto& [offsets,centers] : groups) {
            Shape shape;
            shape.offsets = offsets;
            shape.centers = centers;
            for (int i = 0; i < int(offsets.size()); ++i) {
                shape.indices.push_back(std::lower_bound(residues.begin(),residues.end(),offsets[i])-residues.begin());
                for (int j = 0; j < i; ++j) {
                    if (offsets[i]-offsets[j] == 6) shape.gaps.emplace_back(j,i);
                    if (offsets[i]-offsets[j] == 2) shape.twins.emplace_back(j,i);
                }
            }
            shapes.push_back(shape);
        }
        assert(retained == 2975 && shapes.size() == 1847 && residues.size() == 4026);
    }
};

int negative_inverse(int p) {
    int power = step%p, result = p-1;
    for (int e = p-2; e; e >>= 1) {
        if (e & 1) result = Wide(result)*power%p;
        power = Wide(power)*power%p;
    }
    assert((Wide(result)*step+1)%p == 0);
    return result;
}

Word window(const Column& column, int row) {
    int index = row/64, shift = row%64;
    Word value = column[index] >> shift;
    if (shift) value |= column[index+1] << (64-shift);
    return value;
}

void scan(Wide last) {
    const Wheel wheel;
    std::vector<std::pair<int,int>> primes;
    for (int p : divisors(last+span))
        if (p > side) primes.emplace_back(p,negative_inverse(p));
    std::vector<Column> table(wheel.residues.size());
    const Wide end = last/step;
    for (Wide base = 1; base <= end; base += rows) {
        int count = std::min<Wide>(rows,end-base+1);
        for (int c = 0; c < int(table.size()); ++c) {
            auto& column = table[c];
            column.fill(~Word(0));
            int r = wheel.residues[c];
            Wide max_value = (base+count+11)*step+r;
            for (auto [p, inv] : primes) {
                if (Wide(p)*p > max_value) break;
                int first = (Wide(inv)*r-base)%p;
                if (first < 0) first += p;
                if ((base+first)*step+r == p) first += p;
                for (int i = first; i < count+12; i += p)
                    column[i/64] &= ~(Word(1) << (i%64));
            }
        }
        for (const Shape& shape : wheel.shapes) {
            for (int row = 0; row < count; row += 52) {
                Slice slice{};
                for (int j = 0; j < int(shape.indices.size()); ++j)
                    slice[j] = window(table[shape.indices[j]],row);
                shape.check(slice,base+row,std::min(52,count-row),last);
            }
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    assert(argc == 2);
    Wide upper = std::stoll(argv[1]);
    assert(upper >= span+7 && upper <= (Wide(1)<<36));
    first_block(upper-span);
    scan(upper-span);
}
