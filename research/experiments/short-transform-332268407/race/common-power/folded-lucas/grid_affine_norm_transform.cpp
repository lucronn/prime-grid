// Integer squares modulo Z^(2L)-Z^L+1, split over the Goldilocks field.
#include "grid_gold_transform.hpp"

using Signed = std::int64_t;

static Word field(Signed v) {
    return v < 0 ? prime - Word(-v) : Word(v);
}

static Signed centered(Word value) {
    return value > prime / 2 ? -Signed(prime-value) : Signed(value);
}

static void square_channels(Array& low, Array& high) {
    const std::size_t length = low.size();
    const Word twist = power(7, (prime-1)/(6*length));
    const Word opposite = power(twist, prime-2);
    const Word eta = power(twist, length);
    const Word conjugate = subtract(1, eta);
    const Word root = power(twist, 6);
    Word up = 1, down = 1;
    for (std::size_t i = 0; i < length; ++i) {
        Word a = low[i], b = high[i];
        low[i] = multiply(up, add(a, multiply(eta, b)));
        high[i] = multiply(down, add(a, multiply(conjugate, b)));
        up = multiply(up, twist);
        down = multiply(down, opposite);
    }

    const Word inverse = power(root, prime-2);
    for (Array* channel : {&low, &high}) {
        transform(*channel, root, false);
        for (Word& value : *channel) value = multiply(value, value);
        transform(*channel, inverse, true);
    }

    const Word gap_inverse = power(subtract(eta, conjugate), prime-2);
    up = down = power(length, prime-2);
    for (std::size_t i = 0; i < length; ++i) {
        Word first = multiply(low[i], down);
        Word second = multiply(high[i], up);
        high[i] = multiply(subtract(first, second), gap_inverse);
        low[i] = subtract(first, multiply(eta, high[i]));
        up = multiply(up, twist);
        down = multiply(down, opposite);
    }
}

// Each incoming block is biased by a half-radix at every digit.
// Reserve a second block for the high digits of the local product.
static void load_blocks(Array& channel, std::size_t width, const Byte* input) {
    for (std::size_t start = 0; start < channel.size(); start += 2*width) {
        for (std::size_t i = start; i < start+width; i += 2, input += 5) {
            Word pair = 0;
            for (int j = 0; j < 5; ++j) pair |= Word(input[j]) << (8*j);
            channel[i] = field(Signed(pair & (radix-1)) - Signed(radix/2));
            channel[i+1] = field(Signed(pair >> 20) - Signed(radix/2));
        }
    }
}

static void store_blocks(const Array& channel, std::size_t width, Byte* output) {
    for (std::size_t start = 0; start < channel.size(); start += 2*width) {
        Wide carry = 0;
        for (std::size_t i = start; i < start+2*width; i += 2, output += 5) {
            Word pair = 0;
            for (int j = 0; j < 2; ++j) {
                carry += centered(channel[i+j]);
                Word digit = Word(carry) & (radix-1);
                pair |= digit << (20*j);
                carry = (carry-digit)/radix;
            }
            for (int j = 0; j < 5; ++j) output[j] = Byte(pair >> (8*j));
        }
        for (int j = 0; j < 8; ++j) *output++ = Byte(Word(carry) >> (8*j));
    }
}

extern "C" int packed_square(std::size_t t, std::size_t width, const Byte* input, Byte* output) {
    if (!t || (t & (t-1)) || width < 2 || (width & (width-1)) ||
        width > (1u << 23) || t > (1u << 23)/width) return 1;
    try {
        Array low(2*t*width), high(2*t*width);
        load_blocks(low, width, input);
        load_blocks(high, width, input + t*width*5/2);
        square_channels(low, high);
        store_blocks(low, width, output);
        store_blocks(high, width, output+t*(5*width+8));
        return 0;
    } catch (const std::bad_alloc&) {
        return 2;
    }
}

extern "C" int word_step(std::size_t t, Digit base, Digit multiplier, Digit* state) {
    if (t < 2 || t > (1u << 23) || (t & (t-1)) ||
        base < 8 || base > 1210784 || multiplier < 1 || multiplier > (1 << 21)) return 1;
    const Digit limit = (base+1)/2 + 3;
    if (Wide(6)*t*limit*limit >= prime) return 1;
    try {
        Array low(t), high(t);
        for (std::size_t i = 0; i < 2*t; ++i) {
            if (state[i] < -limit || state[i] > limit) return 3;
            (i < t ? low : high)[i % t] = field(state[i]);
        }
        square_channels(low, high);
        Wide carry = 0;
        for (std::size_t i = 0; i < 2*t; ++i) {
            Word component = i < t ? low[i] : high[i-t];
            carry = balance(carry+Wide(multiplier)*centered(component), base, state[i]);
        }
        // The carry at degree 2t is added at t and subtracted at zero.
        while (carry < -3 || carry > 3) {
            Wide wrap = carry;
            carry = -wrap;
            for (std::size_t start : {std::size_t(0), t}) {
                if (start == t) carry += wrap;
                for (std::size_t i = start; carry && i < start+t; ++i)
                    carry = balance(carry+state[i], base, state[i]);
            }
        }
        state[0] -= Digit(carry);
        state[t] += Digit(carry);
        return 0;
    } catch (const std::bad_alloc&) {
        return 2;
    }
}
