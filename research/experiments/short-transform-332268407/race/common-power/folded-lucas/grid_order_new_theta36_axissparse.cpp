// Collect all prefix parities without a d-entry residue table.
#include "grid_order_new_theta36_axisprefix.cpp"

struct Event {
    Index band;
    Index ordinal;
    Index bin;
};

static Word first_odd(Word lower, Word multiplier) {
    return (root(multiplier*lower)+1) | Word(1);
}

// For 0 <= c < d and 1 <= w <= d, output[h] is the XOR of the first
// h marks starting at c with step d. Reduced arithmetic only.
extern "C" int sparse_prefix(Word c, Word d, Index w, std::uint8_t* output, Word* counts) {
    if (!w || w >= (1U << 25) || w > d || c >= d || d > (1ULL << 54)/w)
        return 0;
    std::fill(output, output+w+1, 0);
    std::fill(counts, counts+4, 0);
    const Word span = root(d*w);
    std::vector<Event> events;
    events.reserve(2*w);
    for (Index carry = 0; carry <= 1 && carry < w; ++carry) {
        const Word target = c+carry*d;
        const Word end = carry ? d : c+1;
        for (Word lo = carry ? c+1 : 0; lo < end; lo += span) {
            ++counts[0];
            const Word hi = std::min(end-lo, span)+lo-1;
            const Word lower = target-hi;
            const Word upper = target-lo;
            const Word bin_width = (upper-lower)/w+1;
            const auto bin = [lower, bin_width](Word s) {
                return Index((s-lower)/bin_width);
            };
            events.clear();
            for (Index j = 1; j < w-carry; ++j) {
                Index ordinal = 0;
                for (Word y = first_odd(j*d+lower, 2); y*y <= 2*(j*d+upper)+1; y += 2) {
                    const Word s = (y*y-1)/2-j*d;
                    events.push_back({j, ordinal++, bin(s)});
                }
            }
            if (events.size() >= 2*w) return 0;
            counts[1] = std::max<Word>(counts[1], events.size());
            counts[2] += events.size();
            // Reconstruct the full key only for ties in the coarse bin.
            const auto residue = [d, lower](Event event) {
                const Word base = event.band*d;
                const Word y = first_odd(base+lower, 2)+2*event.ordinal;
                return (y*y-1)/2-base;
            };
            std::sort(events.begin(), events.end(), [&](Event a, Event b) {
                if (a.bin != b.bin) return a.bin < b.bin;
                return residue(a) < residue(b);
            });
            for (Index i = 0; i < w-carry; ++i) {
                const Word base = i*d;
                for (Word x = first_odd(base+lo, 24); x*x <= 24*(base+hi)+1; x += 2) {
                    if (x % 3 == 0) continue;
                    ++counts[3];
                    const Word s = target-((x*x-1)/24-base);
                    // The zero y band can exceed the event budget. Query it directly.
                    const Word y = root(2*s+1);
                    if (y*y == 2*s+1) output[1+i+carry] ^= 1;
                    const Index bucket = bin(s);
                    auto match = std::lower_bound(events.begin(), events.end(), s,
                        [&](Event event, Word key) {
                            if (event.bin != bucket) return event.bin < bucket;
                            return residue(event) < key;
                        });
                    while (match != events.end() && match->bin == bucket && residue(*match) == s) {
                        const Index slot = i+match->band+carry;
                        if (slot < w) output[1+slot] ^= 1;
                        ++match;
                    }
                }
            }
        }
    }
    for (Index h = 1; h <= w; ++h) output[h] ^= output[h-1];
    return 1;
}
