// Binary cyclic division for two partial sums of the Catalan descent.
// Build with clang++ -O3 -std=c++17 -mcpu=native contract.cpp -o contract on Apple Silicon.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef __ARM_FEATURE_CRYPTO
#include <arm_neon.h>
#endif

using Word = uint64_t;
using Bits = std::vector<Word>;
using Clock = std::chrono::steady_clock;

bool bit(const Bits& a, unsigned k) {
    return (a[k/64] >> (k%64)) & 1;
}

void toggle(Bits& a, unsigned k, bool value=true) {
    a[k/64] ^= Word(value) << (k%64);
}

void multiply_add(Word* out, Word x, Word y) {
#ifdef __ARM_FEATURE_CRYPTO
    auto product = vreinterpretq_u64_p128(vmull_p64(x,y));
    vst1q_u64(out,veorq_u64(vld1q_u64(out),product));
#else
    while (y) {
        unsigned i = __builtin_ctzll(y);
        out[0] ^= x<<i;
        if (i) out[1] ^= x>>(64-i);
        y &= y-1;
    }
#endif
}

// Ordinary carryless product. Inputs have n words, output 2n, scratch 4n.
void multiply(Word* out, const Word* a, const Word* b, size_t n, Word* work) {
    if (n<=4) {
        std::fill(out,out+2*n,0);
        for (size_t i=0; i<n; ++i)
            for (size_t j=0; j<n; ++j) multiply_add(out+i+j,a[i],b[j]);
        return;
    }
    size_t half = n/2;
    Word* sum_a = work;
    Word* sum_b = work+half;
    Word* cross = work+n;
    Word* next = work+2*n;
    multiply(out,a,b,half,next);
    multiply(out+n,a+half,b+half,half,next);
    for (size_t i=0; i<half; ++i) {
        sum_a[i] = a[i]^a[i+half];
        sum_b[i] = b[i]^b[i+half];
    }
    multiply(cross,sum_a,sum_b,half,next);
    for (size_t i=0; i<n; ++i) cross[i] ^= out[i]^out[n+i];
    for (size_t i=0; i<n; ++i) out[half+i] ^= cross[i];
}

Bits cyclic(const Bits& a, const Bits& b) {
    size_t n = a.size();
    if (n!=b.size() || !n || (n&(n-1))) throw std::logic_error("cyclic length");
    Bits temp(6*n);
    multiply(temp.data(),a.data(),b.data(),n,temp.data()+2*n);
    Bits result(n);
    for (size_t i=0; i<n; ++i) result[i] = temp[i]^temp[i+n];
    return result;
}

// In F2[x]/(x^D+1), w^2 depends only on w folded to D/2.
// If g is the inverse at D/2, then w*g^2 is the inverse at D.
Bits inverse(const Bits& w) {
    size_t n = w.size();
    if (n==1) {
        if (!__builtin_parityll(w[0])) throw std::logic_error("non-unit");
        Bits value(1,1);
        for (unsigned j=0; j<6; ++j) value = cyclic(cyclic(value,value),w);
        return value;
    }
    Bits shorter(n/2);
    for (size_t i=0; i<n/2; ++i) shorter[i] = w[i]^w[i+n/2];
    Bits child = inverse(shorter);
    Bits square(n);
    for (size_t i=0; i<n/2; ++i) multiply_add(&square[2*i],child[i],child[i]);
    return cyclic(w,square);
}

Bits small_norms(unsigned D) {
    Bits f(D/64);
    for (uint64_t x=1; x*x<2*D; x+=2)
        for (uint64_t y=2; x*x+y*y<2*D; y+=2)
            toggle(f,(x*x+y*y)/2);
    return f;
}

Bits characters(unsigned k, bool prefix) {
    const unsigned D=1u<<k, M=4*D;
    Bits w(D/64), delta(D/64);
    Bits f=small_norms(D);
    if (prefix) {
        // In descending order of a=2D-b the reads all use original F values.
        for (unsigned b=1; b<2*D; b+=2) {
            bool extra = false;
            for (unsigned d=3*b; d<2*D; d+=2*b)
                extra ^= bit(f,(2*D-d)/2);
            toggle(f,(2*D-b)/2,extra);
        }
    }
    auto norm = [&](unsigned a) {
        a %= M;
        return bit(f,std::min(a,M-a)/2);
    };
    unsigned a=1;
    for (unsigned j=0; j<D; ++j) {
        unsigned next = (5ULL*a)%(2*M);
        toggle(w,j,((a^next)&M)!=0);
        toggle(delta,j,norm(a)!=norm(next));
        a = next;
    }
    if (a!=M+1) throw std::logic_error("incorrect generator order");
    Bits rev = cyclic(delta,inverse(w));
    if (cyclic(rev,w)!=delta) throw std::logic_error("division failed");
    Bits g(D/64);
    a=1;
    for (unsigned j=0; j<D; ++j) {
        toggle(g,std::min(a,M-a)/2,bit(rev,(D-j)%D));
        a=(5ULL*a)%M;
    }
    return g;
}

Bits divisor_sums(const Bits& g, unsigned count) {
    const unsigned D = g.size()*64, M=4*D;
    Bits result(count/64);
    for (unsigned j=0; j<count; ++j) {
        unsigned b=(2*j+1)%M;
        if (!bit(g,std::min(b,M-b)/2)) continue;
        // Positive odd multiples of 2j+1 give the odd terms of the Lambert sum.
        for (unsigned s=j; s<count; s+=2*j+1) toggle(result,s);
    }
    return result;
}

int main(int argc,char** argv) {
    if (argc!=3 && !(argc==4 && std::string(argv[3])=="--prefix")) return 1;
    unsigned k = std::stoul(argv[1]), width = std::stoul(argv[2]);
    if (k<6 || k>27 || width<6 || width>27) return 2;
    auto begin = Clock::now();
    Bits g=characters(k,argc==4);
    auto divided = Clock::now();
    Bits output=divisor_sums(g,1u<<width);
    auto done=Clock::now();
    for (auto buffer : {&g,&output})
        std::cout.write(reinterpret_cast<const char*>(buffer->data()),buffer->size()*8);
    std::cerr << std::chrono::duration<double>(divided-begin).count() << ' '
              << std::chrono::duration<double>(done-divided).count() << '\n';
    return !std::cout;
}
