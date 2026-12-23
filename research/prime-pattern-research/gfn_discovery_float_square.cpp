// Exact binary32 butterflies and integer octet squares for four small fields.
#include "gfn_discovery_float_roots.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>

namespace {
using namespace float_ntt;
constexpr int size = 1<<21;
constexpr int groups = size/8;
static_assert(std::numeric_limits<float>::is_iec559 && std::numeric_limits<float>::digits==24);

template<bool Inverse, bool Lazy>
void layer(std::vector<float>& x, const std::vector<Root>& table, int m, Field f) {
    const int half = int(x.size())/(2*m);
    for (int j=0; j<m; ++j) {
        const Root w = table[Inverse ? 2*m-1-j : m+j];
        float* p = x.data()+2*half*j;
        for (int i=0; i<half; ++i) butterfly<Inverse>(p[i],p[i+half],w,f,Lazy);
    }
}

using Lanes = std::array<std::array<float,16>,512>;

template<bool Inverse, bool Small>
void host_columns(Split data, const Bank& bank) {
    Lanes x;
    float scratch[8192];
    for (int half=0; half<256; ++half) {
        const int offset = half*4*float_pack::span;
        for (int t=0; t<512; ++t) {
            for (int i=0; i<16; ++i) {
                const float v = float(data.load(offset+t+512*i));
                x[t][i] = Inverse ? v : bank.field.fold(v);
            }
            if constexpr (Inverse) inner<true,Small>(x[t].data(),scratch,bank,t);
            else first_layer<false,Small>(x[t].data(),bank.field,bank.first.packets[0][0][(t>>4)&1].a);
        }
        if constexpr (Inverse) {
            for (int t=0; t<512; ++t) load_outer<Small>(x[t].data(),scratch,bank,t);
        }
        const Lanes sent = x;
        for (int t=0; t<512; ++t)
            outer<Inverse,Small>(x[t].data(),scratch,bank,t,sent[t^16].data());
        for (int t=0; t<512; ++t) {
            if constexpr (!Inverse) inner<false,Small>(x[t].data(),scratch,bank,t);
            for (int i=0; i<16; ++i) {
                assert(std::abs(x[t][i])<0x1p23f && int(x[t][i])==x[t][i]);
                data.store(offset+t+512*i,int(x[t][i]));
            }
        }
    }
}

template<int From, int To>
void transpose(Lanes& x) {
    float scratch[8192];
    for (int t=0; t<512; ++t) transfer<false,From>(x[t].data(),scratch,t);
    for (int t=0; t<512; ++t) transfer<true,To>(x[t].data(),scratch,t);
}

template<bool Small>
void host_transform(Split data, const Bank& bank) {
    host_columns<false,Small>(data,bank);
    Lanes x;
    constexpr int stride = 16*4*float_pack::span;
    for (int physical=0; physical<512; physical+=2) {
        const int row = (physical%32)*16+physical/32;
        for (int t=0; t<512; ++t) {
            const int base = t/32*4*float_pack::span+physical*16+t%32;
            for (int i=0; i<16; ++i) x[t][i] = float(data.load(base+stride*i));
            run<false,Small>(x[t].data(),bank.field,bank.third,physical+((t>>4)&1));
        }
        transpose<256,16>(x);
        for (int t=0; t<512; ++t)
            run<false,Small>(x[t].data(),bank.field,bank.fourth,16*(row+16*(t/256))+t/16%16);
        transpose<16,1>(x);
        for (int t=0; t<512; ++t)
            terminal<Small>(x[t].data(),bank,256*(row+16*(t/256))+t%256);
        transpose<1,16>(x);
        for (int t=0; t<512; ++t)
            run<true,Small>(x[t].data(),bank.field,bank.fourth,16*(row+16*(t/256))+t/16%16);
        transpose<16,256>(x);
        for (int t=0; t<512; ++t) {
            run<true,Small>(x[t].data(),bank.field,bank.third,physical+((t>>4)&1));
            const int base = t/32*4*float_pack::span+physical*16+t%32;
            for (int i=0; i<16; ++i) {
                assert(std::abs(x[t][i])<0x1p23f && int(x[t][i])==x[t][i]);
                data.store(base+stride*i,int(x[t][i]));
            }
        }
    }
    host_columns<true,Small>(data,bank);
}

void transform_field(Split data, const std::vector<Root>& table, Field f) {
    std::vector<Bank> storage(1);
    auto& bank = storage.front();
    fill_bank(bank,table,f);
    if (f.q<0x1p23f) host_transform<true>(data,bank);
    else host_transform<false>(data,bank);
}

#ifndef CHAIN_REPLAY
void packed_transform(std::vector<float>& x, const std::vector<Root>& table, Field f) {
    std::vector<uint16_t> low(4*size);
    std::vector<int8_t> high(4*size);
    const Split data{low.data(),high.data()};
    auto index = [](int i) {
        return i%4096/16*4*float_pack::span+float_pack::position<false>(i/4096,i%16);
    };
    for (int i=0; i<size; ++i) {
        // The stress oracle supplies some residues outside signed 24 bits.
        const float value = std::abs(x[i])>=0x1p23f ? f.fold(x[i]) : x[i];
        data.store(index(i),int(value));
    }
    transform_field(data,table,f);
    for (int i=0; i<size; ++i) x[i] = float(data.load(index(i)));
}

void square(std::vector<float>& x, const std::vector<Root>& table, Field f,
            bool lazy, bool packed=false) {
    const int count = int(table.size());
    assert(count*8==int(x.size()) && (count==groups || count==4));
    if (packed) {
        assert(lazy && count==groups);
        return packed_transform(x,table,f);
    }
    const bool small = lazy && f.q < 0x1p23f;
    for (float& a : x) a = f.fold(a);
    int depth = 0;
    for (int m=1; m<count; m*=2, ++depth) {
        if ((small && depth%2==0) || (lazy && 2*m==count))
            layer<false,true>(x,table,m,f);
        else
            layer<false,false>(x,table,m,f);
    }
    for (int j=0; j<count; ++j)
        octet(x.data()+8*j,table[count/2+j/2],j&1,f);
    for (int m=count/2; m; m/=2) {
        if (small) layer<true,true>(x,table,m,f);
        else layer<true,false>(x,table,m,f);
    }
}

#endif

#if !defined(SHORT_REPLAY) && !defined(CHAIN_REPLAY)
void check_transposes() {
    std::array<bool,float_pack::span> seen{};
    for (int t=0; t<512; ++t) {
        const int row = t/16, col = t%16;
        const int lane = float_pack::position<false>(row,col);
        for (int d=0; d<16; ++d) {
            const int at = column_slot<true>(lane,d);
            const int inside = float_pack::position<true>((row&16)+d,col);
            assert(at==column_slot<false>(inside,row%16));
            assert(at>=0 && at<float_pack::span && !seen[at]);
            seen[at] = true;
            assert(address<16>(t,d)==float_pack::slot(t/256,row%16,d,col));
            assert(address<1>(t,d)==float_pack::slot(t/256,row%16,col,d));
        }
    }
}

// Split P(X) as sum X^r A_r(X^4). All four primes support the existing
// integer square at length 2^19. Polarization gives each doubled cross term.
void check_dense(int q, const std::vector<Root>& table, Field f) {
    constexpr int n = size/4;
    static_assert(n == 1<<19);
    std::mt19937 rng(20261222);
    std::vector<float> input(size);
    for (float& a : input) a = int(rng()%(2*q-1))-(q-1);
    auto observed = input;
    square(observed,table,f,true,true);

    std::array<std::vector<U>,4> diagonal;
    std::vector<int> expected(size);
    for (int r=0; r<4; ++r) {
        diagonal[r].resize(n);
        for (int i=0; i<n; ++i)
            diagonal[r][i] = (int(input[4*i+r])+q)%q;
        dither_ntt::square(diagonal[r].data(),q,19);
    }
    std::vector<U> pair(n);
    for (int r=0; r<4; ++r) {
        for (int s=r; s<4; ++s) {
            if (r!=s) {
                for (int i=0; i<n; ++i)
                    pair[i] = (int(input[4*i+r])+int(input[4*i+s])+2*q)%q;
                dither_ntt::square(pair.data(),q,19);
            }
            for (int i=0; i<n; ++i) {
                int term = int(diagonal[r][i]);
                if (r!=s) term = int(pair[i])-term-int(diagonal[s][i]);
                const int at = 4*i+r+s;
                expected[at%size] += at<size ? term : -term;
            }
        }
    }
    for (int i=0; i<size; ++i) {
        assert(std::abs(observed[i])<q && observed[i]==int(observed[i]));
        assert((I(observed[i])*(1<<14)-expected[i])%q==0);
    }
    std::cout << "Dense integer comparison, field and matched coefficients "
              << q << " " << size << "\n";
}

void check(int q) {
    const Field f{float(q),1.0f/q};
    const auto table = roots(q,groups);
    int damaged = 0, lost_low = 0;
    const int half = q/2;
    for (const Root w : table) {
        for (int a : {-q+1,-half-1,-half,-1,0,1,half,half+1,q-1}) {
            const float x = float(a);
            const int target = centered(I(a)*int(w.w),q);
            assert(f.fold(x)==centered(a,q));
            assert(f.fold(w.multiply<true>(x,f.q))==target);
            if (std::abs(a)<=half) {
                const float y = w.multiply<false>(x,f.q);
                assert(f.fold(y+half)==centered(target+half,q));
                assert(f.fold(y-half)==centered(target-half,q));
                lost_low += centered(I(x*w.w),q)!=target;
            }
        }
    }
    assert(lost_low>0);
    // The reference coefficient for a geometric progression has a closed
    // form. Three perturbations also exercise both wrap signs and endpoints.
    constexpr int pos[] = {0,17,size-1};
    const int replacement[] = {q-1,1-q,half};
    const I ratio = 20261223%q;
    std::vector<int> seq(size+1);
    std::vector<float> x(size);
    seq[0] = 1;
    for (int i=0; i<size; ++i) {
        x[i] = float(i%2 ? seq[i]-q : seq[i]);
        seq[i+1] = int(ratio*seq[i]%q);
    }
    I delta[3];
    for (int j=0; j<3; ++j) {
        delta[j] = replacement[j]-seq[pos[j]];
        x[pos[j]] = float(replacement[j]);
    }
    auto lazy = x;
    square(x,table,f,false);
    square(lazy,table,f,true);
    const I gain = power(2,q-1-14,q);
    for (int i=0; i<size; ++i) {
        const I wrap = I(seq[size])*seq[i]%q;
        I raw = I(i+1)*seq[i] - (size-1-i)*wrap;
        for (int j=0; j<3; ++j) {
            const int at = i-pos[j];
            raw += 2*delta[j]*(at<0 ? -seq[at+size] : seq[at]);
            for (int k=0; k<3; ++k) {
                const int a = pos[j]+pos[k];
                if (a%size==i) raw += delta[j]*delta[k]*(a<size ? 1 : -1);
            }
        }
        assert(x[i]==centered((raw%q)*gain,q));
        assert(std::abs(lazy[i])<q && f.fold(lazy[i])==x[i]);
        damaged += x[i]!=centered(raw,q);
    }
    assert(damaged>0);
    std::cout << "Field, matched coefficients, low-limb and gain mutations detected "
              << q << " " << size << " " << lost_low << " " << damaged << "\n";
    check_dense(q,table,f);
}
#endif
} // namespace

#ifdef NDEBUG
#error "Enable coefficient checks"
#endif
#ifdef CHAIN_REPLAY
void packed_square(Split data, int field, int q) {
    assert(std::fegetround()==FE_TONEAREST);
    const int y = field%2;
    const int index = q<(1<<23) ? field_index<true>(y) : field_index<false>(y);
    assert(index==field);
    const int offset = index*float_pack::span;
    transform_field({data.low+offset,data.high+offset},roots(q,groups),Field{float(q),1.0f/q});
}
#elif defined(SHORT_REPLAY)
extern "C" void short_square(int* data, int q) {
    assert(std::fegetround()==FE_TONEAREST);
    std::vector<float> x(data,data+32);
    square(x,roots(q,4),Field{float(q),1.0f/q},true);
    for (int i=0; i<32; ++i) {
        assert(std::abs(x[i])<q && x[i]==int(x[i]));
        // Rescale this four-octet replay to the physical transform gain.
        data[i] = centered(I(x[i])*(groups/4),q);
    }
}
#else
int main() {
    assert(std::fegetround()==FE_TONEAREST);
    check_transposes();
    for (int q : {5767169,7340033,13631489,14155777}) check(q);
}
#endif
