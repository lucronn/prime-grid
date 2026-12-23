// Host scheduler for the two direct GFN comparisons. A backend supplies
// buffer operations. No register holding a sample is used as scratch.
#pragma once
#include <algorithm>
#include <gmpxx.h>
#include <stdexcept>
#include <vector>

namespace long_rows {
enum Buffer { accumulator, seed, witness, cached, saved, result };

struct Row {
    int first, block, k, run;

    mpz_class correction(const std::vector<mpz_class>& chunks) const {
        if (first < 1 || first > block || block < 2 || (k != 0 && k != 1) ||
            run < 1 || run > block-k || chunks.size() < 2)
            throw std::invalid_argument("invalid direct row");
        mpz_class value = 0;
        for (size_t j = 0; j < chunks.size(); ++j) {
            const auto width = static_cast<size_t>(j ? block : first);
            if (chunks[j] < 0 || mpz_sizeinbase(chunks[j].get_mpz_t(), 2) > width)
                throw std::invalid_argument("oversized GFN chunk");
            value <<= k;
            value += chunks[j];
        }
        return value;
    }

    template<class Backend>
    void evaluate(const std::vector<mpz_class>& chunks, Backend& ops) const {
        const mpz_class c = correction(chunks);
        const auto shift = first + k*(chunks.size()-1);
        const auto top = std::max({shift, size_t(block-run), mpz_sizeinbase(c.get_mpz_t(), 2)-1});

        // Build J^(2^run-1) using binary doubling and single extensions.
        ops.copy(cached, accumulator);
        int size = 1;
        for (int bit = 30-__builtin_clz(unsigned(run)); bit >= 0; --bit) {
            ops.copy(saved, cached);
            for (int i = 0; i < size; ++i) ops.square(cached, false);
            ops.multiply(cached, saved);
            size *= 2;
            if ((run >> bit)&1) {
                ops.square(cached, false);
                ops.multiply(cached, accumulator);
                ++size;
            }
        }
        if (size != run) throw std::logic_error("bad cached power");

        bool ready = false;
        auto inject = [&](Buffer source) {
            if (ready) ops.multiply(result, source);
            else ops.copy(result, source);
            ready = true;
        };
        const auto tail_end = size_t(k + (block-k)%run);
        for (size_t i = top;; --i) {
            const bool scaled = mpz_tstbit(c.get_mpz_t(), i);
            if (i < top) ops.square(result, scaled);
            else if (scaled) inject(witness);
            if (i == shift) inject(seed);
            if (i >= size_t(k) && i < size_t(block)) {
                if ((block-i)%run == 0) inject(cached);
                if (i < tail_end) inject(accumulator);
            }
            if (!ready) throw std::logic_error("missing leading factor");
            if (i == 0) break;
        }
    }
};
} // namespace long_rows
