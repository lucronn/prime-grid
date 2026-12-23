// Replay the generated octet and compact carries, then the signed export and redraw.
#include <gfn_oct_carry.cuh>
#include <gfn_short_carry.cuh>
#include <gfn_pair_export.cuh>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>

namespace {
namespace ex = pair_export;
namespace rf = pair_refresh;
using U = uint32_t;
using S = int32_t;
using I = int64_t;
using Image = std::vector<U>;
using Draws = std::vector<uint16_t>;

template<class T>
void read(std::vector<T>& data) {
    assert(std::fread(data.data(),sizeof(T),data.size(),stdin) == data.size());
}

template<class T>
void write(const std::vector<T>& data) {
    assert(std::fwrite(data.data(),sizeof(T),data.size(),stdout) == data.size());
}

// Input lanes encode d/2^64. The physical inverse outputs c*(2^21/8)/2^160.
// For this oracle retain the factor 2^-14 after squaring even at short n.
Image field_square(const Image& state, U n, bool negative) {
    Image result(state.size());
    for (U j=0; j<11; ++j) {
        const U q = rf::primes[j];
        const I scale = q-((q-1)>>14);
        assert(((scale << 14) % q) == 1);
        for (U k=0; k<n; ++k) {
            __int128 sum = 0;
            for (U i=0; i<n; ++i) {
                const I x = S(state[j*n+i]);
                const I y = S(state[j*n+((k-i)&(n-1))]);
                sum += i<=k ? x*y : -x*y;
            }
            I word = (I(sum%q)*scale)%q;
            if (word<0) word += q;
            if (negative && word) word -= q;
            result[j*n+k] = U(word);
        }
    }
    return result;
}

template<class Lift, class Recover, class Divide, class Emit>
Image carry(const Image& square, const Draws& draws, Recover lift, Divide divide, Emit emit) {
    const U n = U(draws.size());
    Lift first{};
    using Slope = decltype(lift(square.data(),nullptr,n,0,first));
    using Quotient = decltype(divide(first,Slope{},0,0));
    constexpr U lanes = oct_carry::threads;
    static_assert(lanes == short_carry::threads && lanes == oct_carry::payload+2);
    std::array<Lift,lanes> x;
    std::array<Slope,lanes> slopes;
    std::array<Quotient,lanes> z;
    Image output(square.size());
    for (U start=0; start<n; start+=lanes-2) {
        for (U lane=0; lane<lanes; ++lane) {
            const U i = (start+lane-2)&(n-1);
            slopes[lane] = lift(square.data(),nullptr,n,i,x[lane]);
        }
        for (U lane=1; lane<lanes; ++lane) {
            const U i = (start+lane-2)&(n-1);
            z[lane] = divide(x[lane],slopes[lane-1],i,draws[i]);
        }
        for (U lane=2; lane<lanes && start+lane-2<n; ++lane) {
            const U i = start+lane-2;
            emit(x[lane],z[lane],z[lane-1],output.data(),n,i,i);
        }
    }
    return output;
}

template<int A>
Image step(const Image& square, const Draws& draws, bool compact) {
    if (compact)
        return carry<short_carry::Lift>(square,draws,short_carry::lift<true,A>,
                                        short_carry::quotient<true,A>,short_carry::emit_at<A>);
    return carry<oct_carry::Lift>(square,draws,oct_carry::lift<true,A>,
                                  oct_carry::quotient<true,A>,oct_carry::emit_at<A>);
}

template<U n>
void redraw(Image& state, const Draws& draws) {
    Image result(state.size());
    S shared[rf::threads];
    for (U block=0; block*rf::stride<n; ++block)
        for (U lane=0; lane<rf::threads; ++lane)
            rf::refresh_lane<n>(state.data(),nullptr,draws.data(),result.data(),
                                nullptr,block,lane,shared);
    state.swap(result);
}

template<U n>
bool stage(Image& state, bool report) {
    Image wide(12*n);
    std::vector<int8_t> witness(n);
    int shared[ex::threads];
    for (U block=0; block*ex::stride<n; ++block)
        for (U lane=0; lane<ex::threads; ++lane)
            ex::convert_lane<n>(state.data(),wide.data(),witness.data(),block,lane,shared);
    auto valid = [&](U i) {
        return ex::verify<n>(state.data(),nullptr,wide.data(),witness.data(),i);
    };
    for (U i=0; i<n; ++i)
        if (!valid(i)) return false;
    if (report) {
        write(wide);
        state.back() ^= 1;
        assert(!valid(n-1));
        state.back() ^= 1;
        wide.back() ^= 1;
        assert(!valid(n-1));
        wide.back() ^= 1;
        const auto old = witness.back();
        witness.back() = old == 0 ? 1 : 0;
        assert(!valid(0) && !valid(n-1));
        witness.back() = old;
        assert(valid(0) && valid(n-1));
    }
    return true;
}

template<U n>
void replay() {
    const int count = std::getchar();
    const int flags = std::getchar();
    assert(count>0 && flags>=0 && flags<16);
    Image state(11*n);
    Draws draws(n);
    std::vector<uint8_t> multipliers(count);
    read(state);
    read(draws);
    read(multipliers);
    assert(stage<n>(state,false));
    if (flags&2) redraw<n>(state,draws);
    write(state);
    assert(stage<n>(state,true));
    for (int i=0; i<count; ++i) {
        Image square = field_square(state,n,flags&4);
        const bool compact = (flags&1) && i+1<count;
        assert(multipliers[i] == 1 || multipliers[i] == 3);
        state = multipliers[i] == 1 ? step<1>(square,draws,compact)
                                    : step<3>(square,draws,compact);
        write(state);
        if (i==0 && (flags&8)) {
            std::putchar(int(stage<n>(state,false)));
            U local[11];
            for (U j=0; j<11; ++j) local[j] = state[j*n+1];
            std::putchar(2+rf::outgoing(local,65535));
        }
    }
    assert(stage<n>(state,true));
}
} // namespace

int main() {
    for (int code=std::getchar(); code!=EOF; code=std::getchar()) {
        if (code==5) replay<32>();
        else {
            assert(code==8);
            replay<256>();
        }
    }
    return std::ferror(stdin) || std::ferror(stdout);
}
