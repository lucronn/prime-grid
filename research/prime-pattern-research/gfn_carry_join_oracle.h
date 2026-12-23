#pragma once

// Materialize every intermediate of the centered columns in signed 64 bits.
// The cooperative code instead fuses pairs of layers with low-word arithmetic.
namespace reference {
using Wide = std::int64_t;

inline S checked_word(Wide x) {
    if (x < INT32_MIN || x > INT32_MAX)
        throw std::overflow_error("centered column word");
    return S(x);
}

inline Wide fold_nearest(Wide x, S q) {
    return x - q*((x+(Wide(1)<<29)) >> 30);
}

inline Wide multiply_nearest(Wide x, oriented::Root w, S q) {
    const Wide quotient = (x*w.quotient+(Wide(1)<<31)) >> 32;
    return checked_word(x*w.value-q*quotient);
}

template<bool Inverse, int Base, int Depth>
void centered_level(S* row, S q, const Bank* bank, int start) {
    const auto roots = detail::layer_roots<Inverse,Base,Depth>(bank,start);
    constexpr int half = 8 >> Depth;
    for (int group=0; group<(1<<Depth); ++group) {
        const auto w = roots.group[group];
        for (int offset=0; offset<half; ++offset) {
            const int i = 2*half*group+offset;
            const int j = i+half;
            const Wide a = row[i], b = row[j];
            if constexpr (Inverse) {
                const bool swap = group&1;
                const Wide sum = checked_word(a+b);
                const Wide diff = checked_word(Depth<2 || swap ? a-b : b-a);
                const Wide plain = Depth%2 ? fold_nearest(sum,q) : sum;
                const Wide weighted = multiply_nearest(diff,w,q);
                row[i] = checked_word(swap ? weighted : plain);
                row[j] = checked_word(swap ? plain : weighted);
            } else {
                const bool reverse = group&2;
                const Wide x = reverse ? b : a;
                const Wide plain = Depth%2 ? x : fold_nearest(x,q);
                const Wide weighted = multiply_nearest(reverse ? a : b,w,q);
                row[i] = checked_word(reverse ? plain-weighted : plain+weighted);
                row[j] = checked_word(reverse ? -plain-weighted : plain-weighted);
            }
        }
    }
    if constexpr (Inverse && Depth>0) centered_level<true,Base,Depth-1>(row,q,bank,start);
    if constexpr (!Inverse && Depth<3) centered_level<false,Base,Depth+1>(row,q,bank,start);
}

template<bool Inverse, int Levels, int Base>
void centered_scalar(S* row, S q, const Bank* bank, int start) {
    if constexpr (Base==1) {
        static_assert(Levels==1);
        scalar_run<Inverse,Levels,Base>(row,q,bank,start);
    } else {
        static_assert(Levels==4 && (Base==2 || Base==32));
        centered_level<Inverse,Base,Inverse ? 3 : 0>(row,q,bank,start);
    }
}

inline int aliases(const U* old, const U* revised, int count, S q) {
    int changed = 0;
    for (int i=0; i<count; ++i) {
        const Wide difference = Wide(S(revised[i]))-Wide(S(old[i]));
        if (difference % q != 0) {
            std::cerr << "Field " << q << ", index " << i << ", signed words "
                      << S(old[i]) << " and " << S(revised[i]) << std::endl;
            throw std::runtime_error("inconsistent field residues");
        }
        changed += difference != 0;
    }
    return changed;
}
} // namespace reference
