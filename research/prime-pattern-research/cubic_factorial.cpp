// Exhaust short translated factorials over rings, comparing exact polynomial products.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

using Poly = std::vector<int>;
using Wide = std::int64_t;

static int residue(Wide a, int n) {
    int r = a % n;
    return r < 0 ? r+n : r;
}

static Poly multiply(const Poly &a, const Poly &b, int n) {
    Poly out(a.size()+b.size()-1);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < b.size(); ++j)
            out[i+j] += a[i]*b[j];
    for (int &x : out) x = residue(x, n);
    return out;
}

static Poly reduce(Poly poly, const Poly &modulus, int n) {
    const int d = int(modulus.size())-1;
    assert(modulus.back() == 1);
    for (int j = int(poly.size())-1; j >= d; --j) {
        if (poly[j] == 0) continue;
        // Only powers of X^3 appear in (X^3-c)^h.
        for (int i = 0; i < d; i += 3)
            poly[j-d+i] = residue(poly[j-d+i]-poly[j]*modulus[i], n);
    }
    poly.resize(d);
    return poly;
}

static Poly translate(const Poly &a, int offset, int n) {
    Poly out(a.size());
    // Horner evaluation at X-offset.
    for (int i = int(a.size())-1; i >= 0; --i) {
        for (int j = int(a.size())-1-i; j > 0; --j)
            out[j] = residue(out[j-1]-offset*out[j], n);
        out[0] = residue(a[i]-offset*out[0], n);
    }
    return out;
}

static int norm(const Poly &poly, int c, int n) {
    Wide a = poly[0], b = poly[1], d = poly[2];
    return residue(a*a*a+c*b*b*b+c*c*d*d*d-3*c*a*b*d, n);
}

static int determinant(const Poly &poly, const Poly &cubic, int n) {
    // Construct all three multiplication columns directly in the algebra.
    Poly cols[3];
    Poly basis{1};
    for (auto &col : cols) {
        col = reduce(multiply(poly, basis, n), cubic, n);
        basis.insert(basis.begin(), 0);
    }
    int value = 0;
    for (int j = 0; j < 3; ++j) {
        int k = (j+1)%3, l = (j+2)%3;
        value += cols[0][j]*(cols[1][k]*cols[2][l]-cols[1][l]*cols[2][k]);
    }
    return residue(value, n);
}

struct Counts {
    int total = 0, wrong_poly = 0, wrong_norm = 0, exact_unit = 0;
    int spurious = 0, lost = 0;

    void add(bool polynomial, int value, int target, int n) {
        bool actual = std::gcd(value,n) == 1, truth = std::gcd(target,n) == 1;
        ++total;
        wrong_poly += !polynomial;
        wrong_norm += value != target;
        exact_unit += truth;
        spurious += actual && !truth;
        lost += !actual && truth;
    }

    void print(const std::string &tag) const {
        std::cout << tag << " " << total << " " << wrong_poly << " " << wrong_norm
                  << " " << exact_unit << " " << spurious << " " << lost << '\n';
    }
};

static bool is_prime(int n) {
    for (int p = 2; p*p <= n; ++p)
        if (n%p == 0) return false;
    return true;
}

static int category(int n, int c, int full) {
    if (std::gcd(n,c) > 1) return 0;
    if (n%3 == 0) return 1;
    if (is_prime(n)) return full ? 2 : 3;
    return std::gcd(n,full) == 1 ? 4 : 5;
}

static void experiment(int h) {
    Counts intermediate, final, classes[6];
    std::array<bool, 6> example{};
    for (int n = 5; n < 128; n += 2) {
        std::vector<bool> wanted(std::max(8,n)+1);
        for (int m = 1; m <= 8; ++m) wanted[m] = true;
        for (int m = n; m; m /= 2) wanted[m] = true;
        std::vector<Poly> literal(wanted.size());
        literal[0] = {1};
        for (size_t j = 1; j < wanted.size(); ++j)
            literal[j] = multiply(literal[j-1], {residue(1-int(j),n),1}, n);
        for (int c = 0; c < n; ++c) {
            Poly cubic{residue(-c,n),0,0,1}, modulus{1};
            for (int j = 0; j < h; ++j) modulus = multiply(modulus, cubic, n);
            std::vector<Poly> states(wanted.size());
            states[0] = {1};
            int scalar = 1;
            for (int len = 1; len < int(wanted.size()); ++len) {
                int j = len-1;
                scalar = residue(Wide(scalar)*(c-j*j*j),n);
                if (!wanted[len]) continue;
                int m = len/2;
                const auto &half = states[m];
                assert(!half.empty());
                Poly next = multiply(half, translate(half, m, n), n);
                if (len % 2) next = multiply(next, {residue(-2*m,n),1}, n);
                states[len] = reduce(next, modulus, n);
                Poly exact = reduce(literal[len], modulus, n);
                Poly approx = reduce(states[len], cubic, n);
                assert(norm(reduce(exact,cubic,n),c,n) == scalar);
                assert(determinant(exact,cubic,n) == scalar);
                int value = norm(approx,c,n);
                assert(determinant(states[len],cubic,n) == value);
                bool same = states[len] == exact;
                if (m < 3*h) assert(same);
                intermediate.add(same, value, scalar, n);
                if (len != n) continue;
                int group = category(n,c,scalar);
                final.add(same, value, scalar, n);
                classes[group].add(same, value, scalar, n);
                if (!example[group] && (std::gcd(value,n)==1) != (std::gcd(scalar,n)==1)) {
                    example[group] = true;
                    std::cout << "example " << group << " n c true reduced "
                              << n << " " << c << " " << scalar << " " << value << '\n';
                }
            }
        }
    }
    static const std::string names[] = {"nonunit", "ramified", "prime-noncube",
                                        "prime-root", "composite-no-root", "composite-local-root"};
    intermediate.print("lengths");
    final.print("final");
    for (int j = 0; j < 6; ++j) classes[j].print(names[j]);
    assert(final.spurious > 0);
    if (h == 1) assert(final.lost == 0);
}

int main() {
    std::cout << "counts: total wrong-poly wrong-norm true-unit spurious lost\n";
    for (int h : {1, 2, 4, 8}) {
        std::cout << "h " << h << '\n';
        experiment(h);
    }
}

