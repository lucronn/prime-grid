// Single-thread replay of the fused negacyclic correction at length 2^24.
#include "grid_gold_transform.hpp"

// Two 20-bit digits are stored in each five-byte group, least significant first.
static bool load(Array& values, const Byte* bytes, bool negative, Word twist) {
    Word carry = 0, weight = 1;
    for (std::size_t i = 0; i < values.size(); i += 2, bytes += 5) {
        Word pair = 0;
        for (unsigned j = 0; j < 5; ++j) pair |= Word(bytes[j]) << (8*j);
        for (unsigned j = 0; j < 2; ++j) {
            Word digit = (pair & (radix-1)) + carry;
            pair >>= 20;
            carry = digit > radix/2;
            if (carry) digit = subtract(digit, radix);
            if (negative) digit = subtract(0, digit);
            values[i+j] = multiply(digit, weight);
            weight = multiply(weight, twist);
        }
    }
    return carry == 0;
}

static void store(const Array& values, Word inverse_twist, Byte* bytes) {
    Word weight = power(values.size(), prime-2);
    __int128_t carry = 0;
    for (std::size_t i = 0; i < values.size(); i += 2, bytes += 5) {
        Word pair = 0;
        for (unsigned j = 0; j < 2; ++j) {
            Word c = multiply(values[i+j], weight);
            weight = multiply(weight, inverse_twist);
            carry += c > prime/2 ? __int128_t(c)-prime : __int128_t(c);
            Word digit = Word(carry) & (radix-1);
            pair |= digit << (20*j);
            carry = (carry-digit)/radix;
        }
        for (unsigned j = 0; j < 5; ++j) bytes[j] = Byte(pair >> (8*j));
    }
    for (unsigned j = 0; j < 8; ++j) bytes[j] = Byte(Word(carry) >> (8*j));
}

extern "C" int correction(std::size_t length, const Byte* v, const Byte* m, const Byte* n,
                          bool negative_m, Byte* out) {
    if (length < 2 || length > (1u << 24) || (length & (length-1))) return 1;
    try {
        Word twist = power(7, (prime-1)/(2*length));
        if (power(twist, length) != prime-1) return 2;
        Word root = multiply(twist, twist);
        Array a(length), b(length), c(length);
        // The sign of v disappears on squaring.
        if (!load(a, v, false, twist) || !load(b, m, negative_m, twist) ||
            !load(c, n, false, twist)) return 3;
        transform(a, root, false);
        transform(b, root, false);
        transform(c, root, false);
        for (std::size_t i = 0; i < length; ++i) {
            a[i] = subtract(multiply(a[i], a[i]), multiply(b[i], c[i]));
        }
        transform(a, power(root, prime-2), true);
        store(a, power(twist, prime-2), out);
        return 0;
    } catch (const std::bad_alloc&) {
        return 4;
    }
}
