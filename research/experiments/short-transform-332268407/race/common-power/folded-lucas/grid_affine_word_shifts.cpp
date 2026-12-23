// A weighted negacyclic square for n = b^D 2^s + 1, with an exact parity lift.
#include "grid_gold_transform.hpp"

// Each row contains columns k = 1,...,count. Odd k were struck by 65537.
// For p-1 = 2^a d, only k = 2j0 times an odd number can be struck.
// Walk one period of the allowed columns once for all bases together.
extern "C" int strike_rows(const Digit* bases, std::size_t rows, std::size_t count,
                           const Digit* plans, std::size_t length, Byte* keep) {
    if (!rows || rows > 255 || !length || !count) return -1;
    try {
        std::vector<Byte> head(1u << 23);
        std::vector<Byte> next(rows);
        std::vector<Word> keys(rows);
        for (std::size_t index = 0; index < length; ++index, plans += 5) {
            const Word p = plans[0], odd = plans[1], j0 = plans[2];
            Word target = plans[3], factor = plans[4];
            if (!p || p >= head.size() || !odd || odd > p || !j0 || j0 > p ||
                target >= p || factor >= p) return -1;
            for (std::size_t row = 0; row < rows; ++row) {
                Word key = bases[row] % p;
                for (int bit = 0; bit < 24; ++bit) key = (key*key) % p;
                keys[row] = key;
                next[row] = head[key];
                head[key] = Byte(row+1);
            }
            const Word stride = 4*j0*odd;
            for (Word i = 0; i < odd; ++i) {
                // The negative power at position i strikes the reflected column.
                const Word first = 2*j0*(2*(odd-i)-1);
                for (Byte node = head[target]; node; node = next[node-1]) {
                    Byte* row = keep+(node-1)*count;
                    for (Word k = first; k <= count; k += stride) row[k-1] = 0;
                }
                target = (target*factor) % p;
            }
            for (Word key : keys) head[key] = 0;
        }
        return 0;
    } catch (const std::bad_alloc&) {
        return -2;
    }
}

// Return the number of coefficients that need the extra parity bit.
extern "C" int shift_square(std::size_t size, Digit base, std::size_t shift,
                            Digit multiplier, Digit* state) {
    if (size < 2 || size > (1u << 24) || (size & (size-1)) || shift > size/2 ||
        base < 8 || base > 1048568 || (base & 1) ||
        (multiplier != 1 && multiplier != 3)) return -1;
    const Digit bound = base/2+3;
    if (Wide(4)*size*bound*bound >= prime) return -1;
    // root_two^(2^24) = 2. Both constants are verified by the replay.
    const Word root_two = 4882691093261110209ULL;
    const Word rho = power(root_two, (1u << 24)/size);
    const Word psi = power(7, (prime-1)/(2*size));
    const Word twist = multiply(psi, power(rho, prime-1-shift));
    const Word root = multiply(psi, psi);
    const Word inverse = power(twist, prime-2);
    const Word weights[2] = {twist, add(twist, twist)};
    const Word reciprocals[2] = {inverse, power(weights[1], prime-2)};
    // The rounding error at i, in units of 1/size, determines the next radix.
    auto error = [size, shift](std::size_t i) { return (0-i*shift) & (size-1); };
    try {
        Array values(size);
        std::vector<Byte> parity(size/2);
        Word weight = 1;
        for (std::size_t i = 0; i < size; ++i) {
            std::size_t gap = error(i);
            bool extra = gap < shift;
            Digit limit = (base << extra)/2+3;
            Digit x = state[i];
            if (x < -limit || x > limit) return -2;
            if (gap < size/2) parity[i % (size/2)] ^= Byte(Word(x) & 1);
            values[i] = multiply(weight, x < 0 ? prime-Word(-x) : Word(x));
            weight = multiply(weight, weights[extra]);
        }
        transform(values, root, false);
        for (Word& value : values) value = multiply(value, value);
        transform(values, power(root, prime-2), true);

        int lifted = 0;
        Wide carry = 0;
        weight = power(size, prime-2);
        for (std::size_t i = 0; i < size; ++i) {
            bool extra = error(i) < shift;
            Word residue = multiply(values[i], weight);
            Word bit = (i & 1) ? 0 : parity[i/2];
            bool negative = (residue & 1) != bit;
            Wide coefficient = negative ? Wide(residue)-prime : Wide(residue);
            if (negative != (residue > prime/2)) ++lifted;
            carry = balance(carry+coefficient*multiplier, base << extra, state[i]);
            weight = multiply(weight, reciprocals[extra]);
        }
        while (carry < -3 || carry > 3) {
            carry = -carry;
            for (std::size_t i = 0; carry && i < size; ++i) {
                bool extra = error(i) < shift;
                carry = balance(carry+state[i], base << extra, state[i]);
            }
        }
        state[0] -= Digit(carry);
        return lifted;
    } catch (const std::bad_alloc&) {
        return -3;
    }
}
