#pragma once

// Host checkpoint boundary for the two-group generalized Fermat square.
// Include the generated signed exit for this radix. Link with -lgmpxx -lgmp.
#include <gfn_skip_export.cuh>
#include <gmpxx.h>
#include <array>
#include <chrono>
#include <stdexcept>
#include <vector>

namespace scale_bridge {
using Big = mpz_class;
using U = uint32_t;
using W = uint64_t;
using Z = __int128;
using Clock = std::chrono::steady_clock;
using skip_export::narrow;
constexpr U fields = skip_refresh::fields;
static_assert(fields == 11);

struct Source {
    const U* words;          // eleven planes of N words, d / 2^64 in each field
    const uint8_t* parity;   // parity of the signed digits
};
enum class Direction { import, unscale };

template<U N>
struct Result {
    std::vector<U> words = std::vector<U>(fields*N);
    std::vector<uint8_t> parity = std::vector<uint8_t>(N);
    Big wrap;
    double allocate_ms, prefactor_ms, convert_ms, verify_ms;

    Source view() const { return {words.data(), parity.data()}; }
};

inline void assign(Big& out, Z value) {
    const auto magnitude = static_cast<unsigned __int128>(value < 0 ? -value : value);
    mpz_import(out.get_mpz_t(), 1, 1, sizeof(magnitude), 0, 0, &magnitude);
    if (value < 0) out = -out;
}

inline Big inverse(const Big& value, const Big& modulus) {
    Big result;
    if (!mpz_invert(result.get_mpz_t(), value.get_mpz_t(), modulus.get_mpz_t()))
        throw std::runtime_error("noninvertible scale bridge constant");
    return result;
}

template<U N>
class Bridge {
    static_assert(N >= 2 && N <= skip_refresh::size && (N & (N-1)) == 0);
    Big limb, radix, scale = 1, multiplier;
    std::array<W, fields> encode;

    void read(Source source, U i, Big& digit, Big& high) const {
        const U* src = source.words+i;
        const auto p = skip_export::unpack<N>(src);
        const Z u = p.low, v = p.high + skip_export::C*p.outgoing;
        if (p.outgoing < -1 || p.outgoing > 1 ||
            u < -skip_export::half || u >= skip_export::half ||
            p.high < -skip_export::half || p.high >= skip_export::half ||
            !skip_export::in_range(u, v) || source.parity[i] != (U(u)&1) ||
            !skip_export::check_image<N>(src, skip_export::Words(u), skip_export::Words(v)))
            throw std::runtime_error("invalid signed image or parity");
        assign(digit, u);
        assign(high, v);
        mpz_addmul(digit.get_mpz_t(), limb.get_mpz_t(), high.get_mpz_t());
    }

    void write(Result<N>& output, U i, const Big& digit) const {
        if (abs(digit) > radix) throw std::runtime_error("scale bridge output out of range");
        for (U j=0; j<fields; ++j) {
            const U q = narrow[j];
            output.words[j*N+i] = U(mpz_fdiv_ui(digit.get_mpz_t(), q)*encode[j]%q);
        }
        output.parity[i] = uint8_t(mpz_odd_p(digit.get_mpz_t()));
    }

    // The first six planes give Y mod S directly. Fold the 2^64 field
    // decoding and -(C^N+1)^-1 into one scalar after the CRT.
    Big prefactor(Source source) const {
        Big sum = 0;
        for (U j=0; j<6; ++j) {
            const U q = narrow[j];
            const W c = mpz_fdiv_ui(radix.get_mpz_t(), q);
            W h = 0;
            for (U i=N; i-- > 0;) {
                const int32_t word = int32_t(source.words[j*N+i]);
                if (word <= -int32_t(q) || word >= int32_t(q))
                    throw std::runtime_error("invalid prefactor word");
                h = (h*c + (word < 0 ? U(word)+q : U(word)))%q;
            }
            const Big part = scale/q;
            sum += part*inverse(part, q)*U(h);
        }
        Big wrap = (sum*multiplier)%scale;
        if (2*wrap > scale) wrap -= scale;
        return wrap;
    }

    static void split(Big& value, const Big& base, const Big& half, Big& quot, Big& rem) {
        value += half;
        mpz_fdiv_qr(quot.get_mpz_t(), rem.get_mpz_t(), value.get_mpz_t(), base.get_mpz_t());
        rem -= half;
    }

    void multiply(Source source, Result<N>& out) const {
        const Big half = radix/2;
        Big high, digit, value, carry = 0, rem;
        Big first[2];
        for (U i=0; i<N; ++i) {
            read(source, i, digit, high);
            value = scale*digit+carry;
            split(value, radix, half, carry, rem);
            if (i < 2) first[i] = rem;
            else write(out, i, rem);
        }
        // Fold w*C^N = -w using exactly two digits. No ripple at the seam.
        out.wrap = carry;
        value = carry;
        split(value, radix, half, carry, rem);
        write(out, 0, first[0]-rem);
        write(out, 1, first[1]-carry);
    }

    void divide(Source source, Result<N>& out) const {
        const Big half = scale/2;
        Big high, digit, value, carry = out.wrap, quot;
        for (U i=N; i-- > 0;) {
            read(source, i, digit, high);
            value = radix*carry+digit;
            if (i == 0) value += out.wrap;
            split(value, scale, half, quot, carry);
            write(out, i, quot);
        }
        if (carry != 0) throw std::runtime_error("scale bridge remainder");
    }

public:
    Bridge() {
        assign(limb, skip_export::C);
        radix = limb*limb;
        const Big factor = Big(1)<<64;
        for (U j=0; j<fields; ++j) {
            if (j < 6) scale *= narrow[j];
            encode[j] = inverse(factor, narrow[j]).get_ui();
        }
        Big power;
        mpz_powm_ui(power.get_mpz_t(), radix.get_mpz_t(), N, scale.get_mpz_t());
        multiplier = scale - (factor*inverse(power+1, scale))%scale;
    }

    // Prove Y - S*X + w*(C^N+1) == 0 over the integers in the opposite
    // form to either conversion. Recheck the words and parity of both images.
    void verify(Source source, Source output, Direction direction, const Big& wrap) const {
        Big x, y, high, value, carry = wrap, rem;
        const bool importing = direction == Direction::import;
        for (U i=0; i<N; ++i) {
            read(importing ? source : output, i, x, high);
            read(importing ? output : source, i, y, high);
            if (abs(importing ? y : x) > radix)
                throw std::runtime_error("invalid output range");
            value = y - scale*x + carry;
            mpz_tdiv_qr(carry.get_mpz_t(), rem.get_mpz_t(), value.get_mpz_t(), radix.get_mpz_t());
            if (rem != 0) throw std::runtime_error("scale bridge digit mismatch");
        }
        if (carry != -wrap) throw std::runtime_error("scale bridge wrap mismatch");
    }

    // No output escapes until verification succeeds. The source remains
    // available for retry even when a malformed digit occurs late in a pass.
    Result<N> convert(Source source, Direction direction) const {
        const auto start = Clock::now();
        Result<N> result;
        const auto staged = Clock::now();
        if (direction == Direction::unscale) result.wrap = prefactor(source);
        const auto prepared = Clock::now();
        if (direction == Direction::unscale) divide(source, result);
        else multiply(source, result);
        const auto converted = Clock::now();
        verify(source, result.view(), direction, result.wrap);
        const auto verified = Clock::now();
        using Milliseconds = std::chrono::duration<double, std::milli>;
        result.allocate_ms = Milliseconds(staged-start).count();
        result.prefactor_ms = Milliseconds(prepared-staged).count();
        result.convert_ms = Milliseconds(converted-prepared).count();
        result.verify_ms = Milliseconds(verified-converted).count();
        return result;
    }
};
} // namespace scale_bridge
