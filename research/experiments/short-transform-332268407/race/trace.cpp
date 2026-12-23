#include "inputs.h"
#include <array>
#include <bit>

// Known factor control, deliberately much shorter than a full B1 exponent.
// The divisor q has q-1 = E*r. Only E and the interval enter the GPU work.
constexpr unsigned long E = 4476547499790758200ul;
constexpr unsigned r = 3319117, wheel = 30, center = 3319110;
const Big factor("14858184907863001984509401");
static_assert(exponent == 335079413 && center % wheel == 0);
constexpr uint64_t words = short_n, narrow = 20 * words - exponent;
constexpr uint64_t bound = 2 * ((words - narrow) * 524289ull * 524289ull
                                + narrow * 262145ull * 262145ull);
static_assert(bound < (MOD_P - (1ull << 58)) / 2);
static_assert(bound + (1ull << 46) < INT64_MAX);

void require(bool condition, const char* detail) {
    if (!condition) throw std::runtime_error(detail);
}

Big mod_power(const Big& value, const Big& index) {
    Big result;
    mpz_powm(result.get_mpz_t(), value.get_mpz_t(), index.get_mpz_t(), factor.get_mpz_t());
    return result;
}

Big trace_mod_q(unsigned index) {
    const Big power = Big(E) * index;
    return (mod_power(3, power) + mod_power(3, -power)) % factor;
}

double rest(engine_gpu_flat& gpu, Clock::time_point start) {
    gpu.sync();
    const auto elapsed = Clock::now() - start;
    std::this_thread::sleep_for(3 * elapsed);
    return std::chrono::duration<double, std::milli>(elapsed).count();
}

// With V_1 in 0 and V_0=2 in 4, produce V_n and V_(n+1) in 1 and 2.
// V_(2j+1) = V_j V_(j+1) - V_1, V_(2j) = V_j^2 - 2.
void ladder(engine_gpu_flat& gpu, unsigned long n) {
    gpu.copy(1, 4);
    gpu.copy(2, 0);
    for (auto bit = std::bit_floor(n); bit; bit >>= 1) {
        auto start = Clock::now();
        const size_t even = (n & bit) ? 2 : 1;
        gpu.set_multiplicand(3, even);
        gpu.raw()->trace_step(3 - even, 3, 0);
        gpu.raw()->trace_step(even, even, 4);
        rest(gpu, start);
    }
}

void check_trace(engine_gpu_flat& gpu, unsigned reg, unsigned index) {
    const Big value = read_reg(gpu, reg) % factor;
    require(value == trace_mod_q(index), "trace differs from independent powers modulo q");
    std::cout << "PASS V_" << index << " mod q " << value << '\n';
}

// G and B are ordinary signed registers. Normalize G-B before transforming.
void plain(engine_gpu_flat& gpu, size_t acc, size_t giant, size_t baby, size_t tmp) {
    gpu.copy(tmp, giant);
    gpu.raw()->trace_finish(tmp, baby);
    gpu.set_multiplicand(tmp, tmp);
    gpu.mul(acc, tmp);
}

// Inputs are immutable spectra. A rejected batch is replayed from the
// backup. Multiplying a difference by 1 normalizes it without risk of wrap.
template<size_t Count>
bool batch(engine_gpu_flat& gpu, size_t acc, size_t giant, const std::array<size_t, Count>& babies,
           size_t backup, size_t unit) {
    auto* device = gpu.raw();
    gpu.copy(backup, acc);
    device->clear_flag();
    for (size_t baby : babies) device->trace_factor(acc, giant, baby);
    if (!device->flagged()) return false;
    gpu.copy(acc, backup);
    const size_t tmp = backup;
    device->clear_flag();
    for (size_t baby : babies) {
        gpu.copy(tmp, unit);
        device->trace_factor(tmp, giant, baby);
        gpu.set_multiplicand(tmp, tmp);
        gpu.mul(acc, tmp);
    }
    require(!device->flagged(), "normalization failed during replay");
    return true;
}

void check_wrap(engine_gpu_flat& gpu, const Big& modulus) {
    const Big h = near_half_input();
    upload(gpu, 0, h);
    gpu.copy(1, 0);
    upload(gpu, 2, modulus - h);
    upload(gpu, 4, Big(1));
    const auto start = Clock::now();
    gpu.set_multiplicand(1, 1);
    gpu.set_multiplicand(2, 2);
    const std::array<size_t, 1> baby{2};
    require(batch(gpu, 0, 1, baby, 3, 4), "overflow guard missed near-half case");
    rest(gpu, start);
    // Independent Mersenne reduction avoids a full GMP division.
    const Big product = 2 * (h * h);
    Big expected = (product & modulus) + (product >> exponent);
    while (expected >= modulus) expected -= modulus;
    expect(gpu, 0, expected, "guarded overflow replay against GMP");
}

void historical(engine_gpu_flat& gpu, const Big& modulus) {
    require(mod_power(2, exponent) == 1 && Big(E)*r == factor - 1, "bad factor control");
    require(mod_power(3, E) != 1 && mod_power(3, factor-1) == 1, "invalid order control");
    // M_p = 1 (mod 3) for odd p.
    upload(gpu, 0, 3 + (2*modulus + 1)/3);
    upload(gpu, 4, Big(2));
    ladder(gpu, E);
    gpu.copy(0, 1);
    gpu.copy(7, 1);
    check_trace(gpu, 7, 1);
    ladder(gpu, 7);
    gpu.copy(5, 1);
    check_trace(gpu, 5, 7);
    ladder(gpu, 13);
    gpu.copy(6, 1);
    check_trace(gpu, 6, 13);
    ladder(gpu, wheel);
    gpu.copy(0, 1);
    check_trace(gpu, 0, wheel);
    ladder(gpu, center/wheel - 2);
    gpu.set_multiplicand(3, 0);
    gpu.raw()->trace_step(2, 3, 1);
    check_trace(gpu, 2, center);

    // All four primes in (center-15, center+15] use these three offsets.
    // Place the pair ±7 last so the prefix is a negative control.
    const std::array<size_t, 3> babies{7, 6, 5};
    gpu.copy(0, 2);
    auto start = Clock::now();
    plain(gpu, 0, 2, 7, 3);
    plain(gpu, 0, 2, 6, 3);
    rest(gpu, start);
    const Big giant = trace_mod_q(center);
    const Big prefix = read_reg(gpu, 0) % factor;
    require(prefix != 0 && (giant * (giant - trace_mod_q(1)) *
            (giant - trace_mod_q(13)) - prefix) % factor == 0, "bad negative control");
    std::cout << "PASS before pair mod q " << prefix << '\n';
    plain(gpu, 0, 2, 5, 3);
    const Big reference = read_reg(gpu, 0);
    require(reference > 0 && reference < modulus && reference % factor == 0, "missed factor");
    upload(gpu, 4, Big(1));
    start = Clock::now();
    gpu.copy(0, 2);
    gpu.set_multiplicand(2, 2);
    for (size_t baby : babies) gpu.set_multiplicand(baby, baby);
    require(!batch(gpu, 0, 2, babies, 1, 4), "unexpected trace replay");
    rest(gpu, start);
    expect(gpu, 0, reference, "full product versus normalized differences");
    std::cout << "PASS known divisor " << factor << " of M" << exponent
              << " and nonzero stage-two product, paired " << center-7 << " " << center+7 << '\n';
}

// Use fixed, dense trace inputs in both paths. Repeat the same offset to
// isolate the cost of reusing a spectrum with a small register budget.
void timing(engine_gpu_flat& gpu) {
    // Historical left G and B as spectra. Multiplication by unity restores
    // their ordinary signed digits in 1 and 3. Keep 5 as the cached baby.
    gpu.copy(1, 4);
    gpu.mul(1, 2);
    gpu.copy(3, 4);
    gpu.mul(3, 5);
    const std::array<size_t, 6> babies{5, 5, 5, 5, 5, 5};
    gpu.copy(0, 1);
    gpu.copy(6, 1);
    for (unsigned round = 0; round < 6; ++round) {
        for (unsigned pass = 0; pass < 2; ++pass) {
            const bool reuse = (round + pass) % 2;
            gpu.sync();
            auto start = Clock::now();
            if (reuse) {
                gpu.set_multiplicand(2, 1);
                require(!batch(gpu, 6, 2, babies, 7, 4), "unexpected timed replay");
            } else {
                for (size_t j = 0; j < babies.size(); ++j) plain(gpu, 0, 1, 3, 2);
            }
            const double ms = rest(gpu, start);
            std::printf("SAMPLE %u %s %.5f\n", round, reuse ? "spectral" : "normalized", ms/babies.size());
        }
    }
    const Big reference = read_reg(gpu, 0);
    require(reference > 0 && reference % factor == 0, "invalid timed reference");
    expect(gpu, 6, reference, "36 timed products");
}

int main() try {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const Big modulus = (Big(1) << exponent) - 1;
    engine_gpu_flat gpu(exponent, 8, 0, false);
    gpu.raw()->prepare_trace();
    check_wrap(gpu, modulus);
    historical(gpu, modulus);
    timing(gpu);
} catch (const std::exception& ex) {
    std::fprintf(stderr, "trace check failed: %s\n", ex.what());
    return 2;
}
