// Signed binomial Jacobi and gcd with small coefficients and very large shifts.
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

using Integer = mpz_class;
using Exponent = unsigned long;

static Exponent bits(const Integer &x) {
    return mpz_sizeinbase(x.get_mpz_t(), 2);
}

static Integer power(const Integer &base, Exponent exponent) {
    Integer result;
    mpz_pow_ui(result.get_mpz_t(), base.get_mpz_t(), exponent);
    return result;
}

static Integer pow_two_mod(Exponent shift, const Integer &modulus) {
    Integer result = 2;
    mpz_powm_ui(result.get_mpz_t(), result.get_mpz_t(), shift, modulus.get_mpz_t());
    return result;
}

static int jacobi(const Integer &x, const Integer &y) {
    return mpz_jacobi(x.get_mpz_t(), y.get_mpz_t());
}

struct Binomial {
    Integer a, b;
    Exponent shift;

    Integer mod(const Integer &m) const {
        if (m == 1) return 0;
        Integer value = (a*pow_two_mod(shift, m)+b) % m;
        if (value < 0) value += m;
        return value;
    }

    int sign() const {
        if (a == 0) return sgn(b);
        if (b == 0 || sgn(a) == sgn(b)) return sgn(a);
        Exponent leading = bits(a)+shift;
        if (leading != bits(b)) return leading > bits(b) ? sgn(a) : sgn(b);
        // Cancellation is possible only at a scale already in the input.
        return sgn((a << shift)+b);
    }

    Exponent height() const {
        return std::max(bits(a), bits(b));
    }
};

static Binomial literal(const Integer &x) {
    return {0, x, 0};
}

static int normalize_sign(Binomial &x) {
    int sign = x.sign();
    if (sign < 0) {
        x.a = -x.a;
        x.b = -x.b;
    }
    return sign;
}

struct Normal {
    Binomial core;
    Integer content;
    Exponent twos;
    int sign;
};

static Exponent strip_twos(Integer &x) {
    assert(x != 0);
    Exponent count = mpz_scan1(x.get_mpz_t(), 0);
    x >>= count;
    return count;
}

// For nonzero inputs return sign*2^twos*content*core. The core is
// positive, odd and primitive, with odd coefficients or the constant 1.
static Normal normalize(Binomial x) {
    int sign = normalize_sign(x);
    assert(sign != 0);
    if (x.a == 0 || x.b == 0) {
        Integer c = x.a == 0 ? x.b : x.a;
        Exponent twos = strip_twos(c)+(x.b == 0 ? x.shift : 0);
        return {literal(1), c, twos, sign};
    }
    Exponent left = x.shift+strip_twos(x.a), right = strip_twos(x.b);
    if (left == right) {
        Integer c = x.a+x.b;
        Exponent extra = strip_twos(c);
        return {literal(1), c, left+extra, sign};
    }
    if (left < right) {
        std::swap(left, right);
        std::swap(x.a, x.b);
    }
    Integer common = gcd(x.a, x.b);
    return {{x.a/common, x.b/common, left-right}, common, right, sign};
}

static int two_sign(const Binomial &y, Exponent exponent) {
    if (exponent % 2 == 0) return 1;
    Integer r = y.mod(8);
    return r == 3 || r == 5 ? -1 : 1;
}

static int reciprocity(const Binomial &x, const Binomial &y) {
    return x.mod(4) == 3 && y.mod(4) == 3 ? -1 : 1;
}

// The denominator is an odd positive core, possibly much larger than x.
static int small_symbol(Integer x, const Binomial &y) {
    if (x == 0) return Binomial{y.a, y.b-1, y.shift}.sign() == 0;
    int sign = x < 0 && y.mod(4) == 3 ? -1 : 1;
    x = abs(x);
    sign *= two_sign(y, strip_twos(x));
    if (x == 1) return sign;
    if (x % 4 == 3 && y.mod(4) == 3) sign = -sign;
    return sign*jacobi(y.mod(x), x);
}

struct Answer {
    Binomial divisor;
    int symbol;
};

struct Stats {
    Exponent steps = 0, cutoff = 0, coefficient = 0, terminal = 0;
};

static Answer primitive(Binomial x, Binomial y, Stats &stats, bool force) {
    if (x.shift == 0 || y.shift == 0) return {literal(1), 1};
    Integer budget = Integer(x.shift)*y.height()+Integer(y.shift)*x.height();
    Integer root = sqrt(budget);
    stats.cutoff = force ? 0 : root.get_ui()+(root*root < budget);
    int sign = 1;
    if (x.shift < y.shift) {
        sign *= reciprocity(x, y);
        std::swap(x, y);
    }
    while (y.shift > stats.cutoff) {
        ++stats.steps;
        Exponent q = x.shift/y.shift, r = x.shift % y.shift;
        // C^q x modulo C*2^v+D has coefficients A*(-D)^q and B*C^q.
        if (q % 2) sign *= small_symbol(y.a, y);
        Binomial z{x.a*power(-y.b, q), x.b*power(y.a, q), r};
        stats.coefficient = std::max(stats.coefficient, z.height());
        assert(force || z.height() <= stats.cutoff);
        if (r == 0) {
            Integer value = z.a+z.b;
            stats.terminal = bits(value);
            sign *= small_symbol(value, y);
            if (value == 0) return {y, sign};
            return {literal(gcd(value, y.mod(abs(value)))), sign};
        }
        Integer content = gcd(z.a, z.b);
        z.a /= content;
        z.b /= content;
        assert(gcd(content, y.mod(content)) == 1);
        if (normalize_sign(z) < 0) content = -content;
        sign *= small_symbol(content, y)*reciprocity(z, y);
        assert(Integer(y.shift)*z.height()+Integer(r)*y.height() <= budget);
        x = std::move(y);
        y = std::move(z);
    }
    Integer denominator = (y.a << y.shift)+y.b;
    stats.terminal = bits(denominator);
    Integer residue = x.mod(denominator);
    return {literal(gcd(residue, denominator)), sign*jacobi(residue, denominator)};
}

// Compute gcd(c, x/G) without expanding an exact shared binomial G.
// For G=U-V and x=+-(U^j-V^j), double the length of the geometric sum.
static Integer remaining(const Integer &c, const Binomial &x, const Binomial &g) {
    if (c == 1) return 1;
    if (g.shift == 0) return gcd(c, x.mod(c*g.b)/g.b);
    assert(x.shift % g.shift == 0);
    Exponent j = x.shift/g.shift;
    Integer u = (g.a*pow_two_mod(g.shift, c)) % c, v = -g.b % c;
    Integer up = 1, vp = 1, sum = 0;
    for (Exponent bit = 1ul << (bits(Integer(j))-1); bit; bit >>= 1) {
        sum = sum*(up+vp) % c;
        up = up*up % c;
        vp = vp*vp % c;
        if (j & bit) {
            sum = (sum*u+vp) % c;
            up = up*u % c;
            vp = vp*v % c;
        }
    }
    return gcd(c, sum);
}

static Answer evaluate(const Binomial &x, const Binomial &y, Stats &stats,
                       bool force = false) {
    if (y.sign() <= 0 || y.mod(2) != 1) throw std::invalid_argument("positive odd modulus required");
    if (x.sign() == 0) return {y, small_symbol(0, y)};
    Normal a = normalize(x), b = normalize(y);
    Answer result = primitive(a.core, b.core, stats, force);
    result.symbol *= small_symbol(a.content*a.sign, b.core)*two_sign(b.core, a.twos);
    if (b.content != 1) result.symbol *= jacobi(x.mod(b.content), b.content);
    Integer common = gcd(a.content, b.content);
    Integer factor = common*remaining(a.content/common, b.core, result.divisor)
                           *remaining(b.content/common, a.core, result.divisor);
    result.divisor.a *= factor;
    result.divisor.b *= factor;
    return result;
}

static void check(const Binomial &x, const Binomial &y, bool force) {
    Stats stats;
    Answer result = evaluate(x, y, stats, force);
    Integer p = (x.a << x.shift)+x.b, q = (y.a << y.shift)+y.b;
    Integer g = (result.divisor.a << result.divisor.shift)+result.divisor.b;
    assert(g == gcd(p, q) && result.symbol == jacobi(p, q));
}

static void controls() {
    unsigned count = 0;
    for (Exponent v = 1; v <= 15; ++v)
        for (int c = -3; c <= 3; ++c)
            for (int d = -3; d <= 3; ++d) {
                Binomial y{c, d, v};
                if (y.sign() <= 0 || y.mod(2) == 0) continue;
                for (Exponent u = 1; u <= 15; ++u)
                    for (int a = -3; a <= 3; ++a)
                        for (int b = -3; b <= 3; ++b) {
                            Binomial x{a, b, u};
                            check(x, y, false);
                            check(x, y, true);
                            ++count;
                        }
            }
    unsigned extra = 0;
    for (Exponent u = 2, v = 1; u <= 4096; ) {
        for (int sign : {-1, 1}) {
            check({21, sign*35, u}, {65, -sign*15, v}, false);
            check({21, sign*35, u}, {65, -sign*15, v}, true);
            extra += 2;
        }
        Exponent next = u+v;
        v = u;
        u = next;
    }
    for (Exponent j : {1, 2, 3, 5, 8, 13})
        for (Exponent k : {1, 2, 3, 5, 8, 13})
            for (int s : {-1, 1}) {
                check({105*power(3, j), -105*power(5*s, j), j*127},
                      {231*power(3, k), -231*power(5*s, k), k*127}, false);
                ++extra;
            }
    std::cout << "small pairs " << count << " both cutoffs, extra " << extra << '\n';
}

int main(int argc, char **argv) {
    if (argc == 2 && std::string(argv[1]) == "--check") {
        controls();
        return 0;
    }
    if (argc != 1) return 2;
    // Stream a b s c d n for (a*2^s+b)/(c*2^n+d).
    Binomial x, y;
    while (std::cin >> std::ws && !std::cin.eof()) {
        Integer s, n;
        if (!(std::cin >> x.a >> x.b >> s >> y.a >> y.b >> n)) {
            std::cerr << "Expected six integers per query\n";
            return 2;
        }
        const Exponent limit = std::numeric_limits<Exponent>::max()/4;
        if (s < 0 || n < 0 || s > limit || n > limit ||
            x.height() > limit || y.height() > limit) {
            std::cerr << "Shift or coefficient width outside supported range\n";
            return 2;
        }
        x.shift = s.get_ui();
        y.shift = n.get_ui();
        Stats stats;
        Answer answer;
        try {
            answer = evaluate(x, y, stats);
        } catch (const std::invalid_argument &error) {
            std::cerr << error.what() << '\n';
            return 2;
        }
        const Binomial &g = answer.divisor;
        std::cout << answer.symbol << ' ' << g.a << ' ' << g.b << ' ' << g.shift
                  << ' ' << stats.steps << ' ' << stats.cutoff << ' '
                  << stats.coefficient << ' ' << stats.terminal << '\n';
    }
}

