// Independently enumerate small residues in the coordinate rectangle.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using Int = std::int64_t;
using Word = std::uint32_t;
constexpr Int B = 65'536;
constexpr Int limit = 75'673;  // Largest odd |b| with 3*b*b < 4*B*B.
static_assert(3*limit*limit < 4*B*B && 3*(limit+2)*(limit+2) > 4*B*B);

Int inverse(Int n, Int q) {
    Int a = q, b = n, u = 0, v = 1;
    while (b) {
        Int quotient = a / b;
        Int remainder = a % b;
        Int next = u - quotient*v;
        a = b;
        b = remainder;
        u = v;
        v = next;
    }
    assert(a == 1);
    return (u + q) % q;
}

void collect(Int q, Int slope, const std::vector<bool>& allowed) {
    assert(2*limit < q && q <= 150'000'000 && 0 <= slope && slope < q);
    if (slope == 0) return;

    // Write a = 2x+1, signed b = 2y-limit. We need 0 <= y <= limit
    // with y = (step*x+offset) mod modulus, 0 <= x <= last.
    Int last = B-1, step = slope, modulus = q;
    Int offset = (slope+limit)*((q+1)/2) % q;
    while (true) {
        if (2*step > modulus) {
            offset = (offset + step*last) % modulus;
            step = modulus - step;  // Reflect x about last/2.
        }
        if (step <= limit) break;

        // Switch from x to k=floor((step*x+offset)/modulus).
        // For small y, y = (offset-modulus*k) mod step. Boundary
        // overcounts are filtered with the original congruence below.
        last = (step*last+offset)/modulus;
        offset %= step;
        Int next = step - modulus % step;
        modulus = step;
        step = next;
    }

    // The possible y repeat with period step in k.
    Int max_k = std::min(step-1, (step*last+offset)/modulus);
    Int inv = inverse(slope, q);
    for (Int k=0; k<=max_k; ++k) {
        Int first = (offset-modulus*k) % step;
        if (first < 0) first += step;
        for (Int y=first; y<=limit; y+=step) {
            Int b = std::abs(2*y-limit);
            Int a = (2*y-limit+q)*inv % q;
            if (a >= 2*B || a % 2 == 0) continue;
            Int d = (a*a+3*b*b)/4;
            if (d >= B*B || d % 6 != 1 || !allowed[d/6]) continue;
            Word hit[] = {Word(a), Word(b), Word(q)};
            std::cout.write(reinterpret_cast<const char*>(hit), sizeof(hit));
        }
    }
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    // The Python verifier supplies its sorted table of all admissible d.
    std::vector<bool> allowed(B*B/6+1);
    Word count, d;
    if (!std::cin.read(reinterpret_cast<char*>(&count), sizeof(count))) return 1;
    assert(count == 5'308'911);
    for (Word i=0; i<count; ++i) {
        if (!std::cin.read(reinterpret_cast<char*>(&d), sizeof(d))) return 1;
        assert(d % 6 == 1);
        allowed[d/6] = true;
    }
    Word line[2];
    while (std::cin.read(reinterpret_cast<char*>(line), sizeof(line))) {
        collect(line[0], line[1], allowed);
    }
    return std::cin.eof() && std::cin.gcount() == 0 && std::cout ? 0 : 1;
}
