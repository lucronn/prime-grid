// Enumerate points in the norm ellipse for each prime's divisibility condition.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string_view>
#include <vector>

using Int = std::int64_t;
constexpr Int bound = 65536;
constexpr Int radius2 = 4*bound*bound;

struct Point {
    Int a, b;
};

Int dot(Point x, Point y) {
    return x.a*y.a + 3*x.b*y.b;
}

Int floor_div(Int num, Int den) {
    return num/den - (num%den < 0);
}

Int root(Int n) {
    assert(n >= 0);
    Int r = std::sqrt(static_cast<double>(n));
    while (r*r > n) --r;
    while ((r+1)*(r+1) <= n) ++r;
    return r;
}

struct Norms {
    // Each product of two different split primes is 1 modulo 6.
    std::vector<std::uint64_t> bits;
    Norms() : bits(bound*bound/384+1) {
        int count;
        std::cin >> count;
        assert(count == 3259);
        std::vector<Int> primes(count);
        for (auto& prime : primes) std::cin >> prime;
        for (int i=0; i<count; ++i) {
            for (int j=0; j<i; ++j) {
                Int index = primes[i]*primes[j]/6;
                bits[index/64] |= 1ULL << (index%64);
            }
        }
    }
    bool contains(Int d) const {
        return d%6 == 1 && (bits[d/384] >> (d/6%64) & 1);
    }
};

void scan(Int q, Int slope, const Norms& norms) {
    // f <= 2q after reduction, so radius2*f stays below 2^63.
    assert(2*bound < q && q < (1 << 28) && 0 < slope && slope < q);
    Point u{1, slope}, v{0, q};
    // Keep an integral basis of b = slope*a (mod q) and shorten its first vector.
    while (true) {
        Int f = dot(u,u);
        Int step = floor_div(2*dot(u,v)+f, 2*f);
        v = {v.a-step*u.a, v.b-step*u.b};
        if (f <= dot(v,v)) break;
        std::swap(u,v);
    }
    assert(std::abs(u.a*v.b-v.a*u.b) == q);
    const Int f = dot(u,u), g = dot(u,v);
    assert(f <= 2*q && 2*std::abs(g) <= f);
    const Int det = 3*q*q;
    const Int last = root(radius2*f/det);
    // Odd a,b fix both coefficient parities. Keep one of each opposite pair.
    for (Int k=std::abs(u.a+u.b)%2; k<=last; k+=2) {
        Int extent = root(radius2*f-det*k*k);
        Int low = -floor_div(extent+g*k, f);
        Int high = floor_div(extent-g*k, f);
        if (k == 0) low = std::max<Int>(1, low);
        if ((low-v.a-v.b)%2 != 0) ++low;
        for (Int l=low; l<=high; l+=2) {
            Int a = std::abs(u.a*l+v.a*k);
            Int b = std::abs(u.b*l+v.b*k);
            if (a%3 == 0) continue;
            Int d = (a*a+3*b*b)/4;
            if (!norms.contains(d)) continue;
            assert((a&b&1) && d <= bound*bound);
            std::uint32_t record[] = {static_cast<std::uint32_t>(a),
                                      static_cast<std::uint32_t>(b),
                                      static_cast<std::uint32_t>(q)};
            std::cout.write(reinterpret_cast<const char*>(record), sizeof(record));
        }
    }
}

Int power(Int base, Int exponent, Int q) {
    Int value = 1;
    while (exponent) {
        if (exponent & 1) value = value*base % q;
        base = base*base % q;
        exponent >>= 1;
    }
    return value;
}

// Each input row supplies a split prime q and the shared K modulo q.
void wheel_line(Int q, Int residue, Int m, const Norms& norms) {
    assert(2*bound < q && q < (1 << 28) && q % 3 == 1);
    assert(0 < residue && residue < q);
    Int z = residue*power(3,m,q) % q;
    Int kappa = (2*z+1) % q;
    if (kappa == 0) return;
    // A nontrivial cube root w gives (2w+1)^2 = -3.
    Int w = 1;
    for (Int base=2; w==1; ++base) {
        assert(base < q);
        w = power(base,(q-1)/3,q);
    }
    Int slope = (2*w+1)*kappa % q * ((2*q+1)/3) % q;
    assert((3*slope*slope+kappa*kappa) % q == 0);
    scan(q,slope,norms);
}

int main(int argc, char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Norms norms;
    if (argc == 2 && std::string_view(argv[1]) == "--wheel") {
        Int m;
        if (!(std::cin >> m) || m < 1 || std::cin.get() != '\n') return 1;
        std::uint32_t row[2];
        while (std::cin.read(reinterpret_cast<char*>(row),sizeof(row))) {
            wheel_line(row[0],row[1],m,norms);
        }
        return std::cin.eof() && std::cin.gcount() == 0 && std::cout ? 0 : 1;
    }
    if (argc != 1) return 1;
    Int q, slope;
    while (std::cin >> q >> slope) scan(q, slope, norms);
    return std::cin.eof() && std::cout ? 0 : 1;
}
