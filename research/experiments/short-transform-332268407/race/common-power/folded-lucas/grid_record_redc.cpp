// Division-free trace-chain hot loop for N = 2^s a^2 (2^p-1)^2 - 1.
#include <gmpxx.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

using Big = mpz_class;

Big reduced(const Big& x, const Big& n) {
    Big residue;
    mpz_mod(residue.get_mpz_t(), x.get_mpz_t(), n.get_mpz_t());
    return residue;
}

class SparseTrace {
    Big low, work, two;

    // Since N = -1 mod 2^s, the low s bits are the cancellation digit.
    void cancel_block(Big& x) {
        auto digit = low.get_mpz_t();
        auto value = x.get_mpz_t();
        mpz_tdiv_r_2exp(digit, value, s);
        mpz_mul_ui(digit, digit, k);
        mpz_tdiv_q_2exp(value, value, s);
        mpz_add(value, value, digit);
        mpz_mul_2exp(digit, digit, p+1);
        mpz_sub(value, value, digit);
        mpz_mul_2exp(digit, digit, p-1);
        mpz_add(value, value, digit);
    }

    void reduce(Big& x) {
        for (int i = 0; i < 3; ++i) {
            cancel_block(x);
        }
    }

public:
    const unsigned long p, s, k;
    const Big n;

    SparseTrace(unsigned long exponent, unsigned long shift, unsigned long a)
        : p(exponent), s(shift), k(a*a), n(make_modulus(p, s, a)) {
        if (4*n >= (Big(1) << (3*s))) {
            throw std::invalid_argument("The radix must exceed 4N");
        }
        two = encode(2);
    }

    static Big make_modulus(unsigned long p, unsigned long s, unsigned long a) {
        if (p < 2 || s < 3 || a == 0 || a >= (1UL << 29)) {
            throw std::invalid_argument("Invalid grid parameters");
        }
        Big square = (Big(1) << (2*p)) - (Big(1) << (p+1)) + 1;
        return ((square*(a*a)) << s)-1;
    }

    Big encode(const Big& x) const {
        return reduced(x << (3*s), n);
    }

    Big decode(Big x) {
        // Signed chain state has |x| < 2N, including the midpoint negation.
        if (x < 0) x += 2*n;
        reduce(x);
        if (x >= n) x -= n;
        return x;
    }

    void advance(Big& x) {
        mpz_mul(work.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
        reduce(work);
        mpz_sub(x.get_mpz_t(), work.get_mpz_t(), two.get_mpz_t());
    }
};

void direct(Big& x, Big& work, const Big& n) {
    mpz_mul(work.get_mpz_t(), x.get_mpz_t(), x.get_mpz_t());
    mpz_sub_ui(work.get_mpz_t(), work.get_mpz_t(), 2);
    mpz_mod(x.get_mpz_t(), work.get_mpz_t(), n.get_mpz_t());
}

Big initial_trace(const SparseTrace& grid) {
    Big seed;
    for (unsigned long d = 3; d < 1000; d += 2) {
        if (mpz_gcd_ui(nullptr, grid.n.get_mpz_t(), d) == 1 &&
            mpz_ui_kronecker(d*d+4, grid.n.get_mpz_t()) == -1) {
            seed = d*d+2;
            break;
        }
    }
    if (!seed) throw std::runtime_error("No trace seed found");
    Big left = 2, right = seed;
    for (char bit : Big(grid.k).get_str(2)) {
        Big mid = reduced(left*right-seed, grid.n);
        if (bit == '1') {
            left = mid;
            right = reduced(right*right-2, grid.n);
        } else {
            right = mid;
            left = reduced(left*left-2, grid.n);
        }
    }
    return left;
}

bool chain(SparseTrace& grid, const Big& start, bool sparse, std::array<Big, 3>& saved) {
    Big x = sparse ? grid.encode(start) : start;
    Big work;
    auto run = [&](unsigned long count) {
        for (unsigned long i = 0; i < count; ++i) {
            if (sparse) grid.advance(x);
            else direct(x, work, grid.n);
        }
    };
    auto read = [&]() { return sparse ? grid.decode(x) : reduced(x, grid.n); };
    run(grid.s-1);
    x = -x;
    saved[0] = read();
    run(grid.p+1);
    saved[1] = read();
    run(grid.p-1);
    saved[2] = read();
    const auto& [a, j, e] = saved;
    return reduced(a*a + j*j + e*e - a*j*e - 4, grid.n) == 0;
}

void verify_chains() {
    unsigned long count = 0, primes = 0;
    for (unsigned long p : {27UL, 31UL, 61UL, 127UL, 521UL, 1279UL, 4093UL}) {
        const unsigned long s = p + (p < 100 ? 26 : 66);
        std::vector<unsigned long> labels;
        const unsigned long stop = p <= 127 ? 768 : 4;
        for (unsigned long a = 3; a < stop; a += 6) labels.push_back(a);
        if (p >= 127) labels.push_back(26320299);
        for (unsigned long a : labels) {
            SparseTrace grid(p, s, a);
            Big x = initial_trace(grid);
            std::array<Big, 3> reference, test;
            const bool expected = chain(grid, x, false, reference);
            const bool actual = chain(grid, x, true, test);
            assert(actual == expected && test == reference);
            if (p <= 127) {
                assert(actual == (mpz_probab_prime_p(grid.n.get_mpz_t(), 32) > 0));
            }
            primes += actual;
            ++count;
        }
    }
    std::cout << "Full chains, positive decisions: " << count << ", " << primes << '\n';
}

void benchmark(unsigned long p, unsigned long steps, gmp_randclass& random) {
    SparseTrace grid(p, p+66, 26320299);
    Big start = random.get_z_range(grid.n);
    Big encoded = grid.encode(start);
    Big scratch;
    const std::vector<Big> probes = {0, 1, 2, grid.n-1, grid.n-2, grid.n/2, start};
    for (const auto& probe : probes) {
        Big x = grid.encode(probe);
        assert(grid.decode(x) == probe);
        for (int sign : {1, -1}) {
            Big y = sign*x;
            grid.advance(y);
            assert(grid.decode(y) == reduced(probe*probe-2, grid.n));
        }
    }
    for (int sign : {1, -1}) {
        Big y = sign*(2*grid.n-1);
        Big z = grid.decode(y);
        grid.advance(y);
        assert(grid.decode(y) == reduced(z*z-2, grid.n));
    }
    Big x = start, y = encoded;
    for (int i = 0; i < 8; ++i) {
        direct(x, scratch, grid.n);
        grid.advance(y);
        assert(grid.decode(y) == x);
    }
    std::array<std::vector<double>, 2> costs;
    for (int pair = 0; pair < 6; ++pair) {
        for (int run = 0; run < 2; ++run) {
            const int which = run ^ (pair & 1);
            const auto before = std::clock();
            if (which) {
                for (unsigned long i = 0; i < steps; ++i) grid.advance(y);
            } else {
                for (unsigned long i = 0; i < steps; ++i) direct(x, scratch, grid.n);
            }
            const double micros = 1e6*(std::clock()-before)/CLOCKS_PER_SEC;
            costs[which].push_back(micros/steps);
        }
        assert(grid.decode(y) == x);
    }
    auto median = [](auto& data) {
        std::sort(data.begin(), data.end());
        return (data[2]+data[3])/2;
    };
    const double baseline = median(costs[0]), sparse = median(costs[1]);
    std::cout << mpz_sizeinbase(grid.n.get_mpz_t(), 2) << ' ' << steps << ' '
              << baseline << ' ' << sparse << ' ' << baseline/sparse << '\n';
}

void full_step(gmp_randclass& random) {
    // This midpoint survived the shifted screen and uses the trace 3^2+2.
    SparseTrace grid(110564921, 111062969, 8212239);
    assert(mpz_ui_kronecker(13, grid.n.get_mpz_t()) == -1);
    std::cout << "Bits " << mpz_sizeinbase(grid.n.get_mpz_t(), 2) << std::endl;
    {
        Big seed = grid.encode(11);
        grid.advance(seed);
        assert(grid.decode(seed) == 119);
    }
    // The Montgomery map permutes residues. Draw in that representation
    // and decode a copy to start the independent generic reduction.
    Big state = random.get_z_range(grid.n);
    Big check = grid.decode(state);
    Big work;
    const auto before = std::clock();
    grid.advance(state);
    const auto middle = std::clock();
    direct(check, work, grid.n);
    const auto after = std::clock();
    Big result = grid.decode(state);
    if (result != check) throw std::logic_error("Full-width residue mismatch");
    std::cout << "Sparse seconds " << double(middle-before)/CLOCKS_PER_SEC
              << ", direct seconds " << double(after-middle)/CLOCKS_PER_SEC
              << ", verified low word " << result.get_ui() << '\n';
}

int main(int argc, char** argv) {
#ifdef NDEBUG
    throw std::logic_error("Assertions are required");
#endif
    static_assert(sizeof(unsigned long) >= 8, "Requires a 64-bit GMP word");
    gmp_randclass random(gmp_randinit_default);
    random.seed(20261218);
    std::cout << "GMP " << gmp_version << '\n';
    if (argc == 2 && std::string_view(argv[1]) == "--full-step") {
        full_step(random);
        return 0;
    }
    verify_chains();
    std::cout << "Bits, steps per batch, direct us, sparse us, ratio\n";
    std::cout << std::fixed << std::setprecision(3);
    benchmark(521, 4096, random);
    benchmark(1279, 2048, random);
    benchmark(4093, 256, random);
    benchmark(32767, 32, random);
    benchmark(333333, 4, random);
}
