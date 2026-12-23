#include "gfn_dither_export.cuh"
#include <cassert>
#include <chrono>
#include <cstdio>
#include <vector>

using namespace dither_export;
#ifdef FULL_EXPORT
constexpr U n = 1u<<21;
#else
constexpr U n = 256;
#endif
std::vector<U> src(11*n), dst(12*n);
std::vector<uint8_t> parity(n);
std::vector<int8_t> witness(n);

void stage() {
    int shared[threads];
    for (U block=0; block*stride<n; ++block) {
        for (U lane=0; lane<threads; ++lane)
            convert_lane<n>(src.data(),dst.data(),witness.data(),block,lane,shared);
    }
}

bool valid(U i) {
    return verify<n>(src.data(),parity.data(),dst.data(),witness.data(),i);
}

void corrupt() {
    for (U j=0; j<12; ++j) {
        const U i = j*(n-1)/11;
        auto& word = dst[(j/2)*(2*n)+2*i+(j&1)];
        word ^= 1;
        assert(!valid(i));
        word ^= 1;
    }
    for (U i : {0u,n-1}) {
        const int8_t saved = witness[i];
        witness[i] = saved == 1 ? -1 : 1;
        assert(!valid(i) && !valid((i+1)%n));
        witness[i] = 2;
        assert(!valid(i));
        witness[i] = saved;
        assert(valid(i));
    }
}

#ifdef FULL_EXPORT
// Full-size independent images with predictable signed wrap and alternating
// high carries, including both sides of the base-C rounding boundaries.
Z low(U i) {
    return (Z(i)*378872918117591317ULL+2*i+9)%C-half;
}

Z high(U i) {
    return (Z(i)*757745836235182639ULL+7*i+5)%(2*C)-C;
}

U canonical(Z x, U q) {
    const I r = I(x%q);
    return U(r < 0 ? r+q : r);
}

int main() {
    for (U j=0; j<11; ++j) {
        const I q = narrow[j];
        const I inv = (q-1)*(q-1) >> 32;
        const Z scale = inv*inv%q;
        const Z upper = (C%q)*scale%q;
        for (U i=0; i<n; ++i) {
            src[j*n+i] = canonical(low(i)*scale+high(i)*upper,q);
            parity[i] = U(low(i))&1;
        }
    }
    using Clock = std::chrono::steady_clock;
    using Milliseconds = std::chrono::duration<double,std::milli>;
    const auto start = Clock::now();
    stage();
    const auto mid = Clock::now();
    for (U i=0; i<n; ++i) assert(valid(i));
    const auto end = Clock::now();
    int previous = 0;
    const auto carry = [](Z v) { return int(v>=half)-int(v < -half); };
    previous = -carry(high(n-1));
    for (U i=0; i<n; ++i) {
        const int h = carry(high(i));
        assert(witness[i] == h);
        for (U j=0; j<6; ++j) {
            assert(dst[2*j*n+2*i] == canonical(low(i)+previous,wide[j]));
            assert(dst[2*j*n+2*i+1] == canonical(high(i)-C*h,wide[j]));
        }
        previous = h;
    }
    corrupt();
    std::printf("D %u, %u wide words, stage/validate/total ms %.4f %.4f %.4f\n",
                PACKED_D,12*n,Milliseconds(mid-start).count(),Milliseconds(end-mid).count(),
                Milliseconds(end-start).count());
}
#else
int main() {
    if (std::fread(src.data(),sizeof(U),src.size(),stdin) != src.size()
        || std::fread(parity.data(),1,n,stdin) != n || std::getc(stdin) != EOF) return 2;
    stage();
    for (U i=0; i<n; ++i) if (!valid(i)) return 2;
    corrupt();
    return std::fwrite(dst.data(),sizeof(U),dst.size(),stdout) == dst.size() ? 0 : 1;
}
#endif
