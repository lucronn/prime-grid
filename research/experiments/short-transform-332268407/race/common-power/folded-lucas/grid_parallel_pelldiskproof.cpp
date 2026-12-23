// Three forward and three inverse transforms for a signed Proth update.
#include "grid_gold_transform.hpp"
#include <algorithm>

namespace {
struct Plan {
    const Word root;
    const Word inverse;
    const Word scale;
    Array upper;
    Array constant;
    bool ready = false;

    explicit Plan(std::size_t n)
        : root(power(7, (prime-1)/n)), inverse(power(root, prime-2)),
          scale(power(n, prime-2)), upper(n) {}

    void load(Array& out, const Byte* bytes, std::size_t digits) const {
        // Every five bytes encode two unsigned 20-bit limbs.
        std::fill(out.begin()+digits, out.end(), 0);
        for (std::size_t i = 0; i < digits; i += 2, bytes += 5) {
            Word pair = 0;
            for (unsigned j = 0; j < 5; ++j) pair |= Word(bytes[j]) << (8*j);
            out[i] = pair & (radix-1);
            out[i+1] = pair >> 20;
        }
        transform(out, root, false);
    }

    void emit(Array& values, Byte* out) const {
        transform(values, inverse, true);
        Wide carry = 0;
        for (std::size_t i = 0; i < values.size(); i += 2, out += 5) {
            Word pair = 0;
            for (unsigned j = 0; j < 2; ++j) {
                Word c = multiply(values[i+j], scale);
                carry += c > prime/2 ? Wide(c)-prime : Wide(c);
                Word digit = Word(carry) & (radix-1);
                pair |= digit << (20*j);
                carry = (carry-digit)/radix;
            }
            for (unsigned j = 0; j < 5; ++j) out[j] = Byte(pair >> (8*j));
        }
        // Store the signed carry explicitly for a negative last product.
        for (unsigned j = 0; j < 8; ++j) out[j] = Byte(Word(carry) >> (8*j));
    }
};
}  // namespace

extern "C" Plan* disk_new(std::size_t length) {
    if (length < 4 || length > (1u << 24) || (length & (length-1))) return nullptr;
    try {
        return new Plan(length);
    } catch (const std::bad_alloc&) {
        return nullptr;
    }
}

extern "C" void disk_free(Plan* plan) {
    delete plan;
}

extern "C" bool disk_pair(Plan* plan, const Byte* left, const Byte* right,
                          Byte* square, Byte* cross) {
    try {
        std::size_t n = plan->upper.size();
        Array low(n), work(n);
        plan->load(low, left, n/2);
        plan->load(plan->upper, right, n/2);
        for (std::size_t i = 0; i < n; ++i) {
            work[i] = multiply(low[i], low[i]);
            low[i] = multiply(low[i], plan->upper[i]);
        }
        plan->emit(work, square);
        plan->emit(low, cross);
        plan->ready = true;
        return true;
    } catch (const std::bad_alloc&) {
        return false;
    }
}

extern "C" bool disk_finish(Plan* plan, const Byte* multiplier,
                            const Byte* remainder, Byte* result) {
    if (!plan->ready) return false;
    try {
        std::size_t n = plan->upper.size();
        if (plan->constant.empty()) {
            // Delay setup until the first pair has released its scratch space.
            plan->constant.resize(n);
            plan->load(plan->constant, multiplier, n/2);
        }
        Array work(n);
        plan->load(work, remainder, n);
        for (std::size_t i = 0; i < n; ++i) {
            Word v = plan->upper[i];
            work[i] = subtract(multiply(v, v), multiply(plan->constant[i], work[i]));
        }
        plan->emit(work, result);
        plan->ready = false;
        return true;
    } catch (const std::bad_alloc&) {
        return false;
    }
}
