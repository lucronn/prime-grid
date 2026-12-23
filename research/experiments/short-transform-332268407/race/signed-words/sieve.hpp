#pragma once
#include <cstdint>
using U = uint32_t;
using W = uint64_t;
constexpr U width = 8192, rows = 16384, first = 332192807;
constexpr U total = width*rows;
constexpr U no_factor = ~U(0);

#ifdef __CUDACC__
#define DEVICE __device__ __forceinline__
DEVICE U high(U a, U b) { return __umulhi(a,b); }
DEVICE int trailing(U x) { return __ffs(x)-1; }
DEVICE int leading(U x) { return __clz(x); }
DEVICE void mark(U* a, U idx, U q) { atomicMin(a+idx,q); }
#else
#define DEVICE inline
DEVICE U high(U a, U b) { return (W(a)*b)>>32; }
DEVICE int trailing(U x) { return __builtin_ctz(x); }
DEVICE int leading(U x) { return x ? __builtin_clz(x) : 32; }
void mark(U*, U idx, U q);
#endif

// 2^(-n) mod q. The odd add and the final doubling fit for q < 2^31.
DEVICE U inverse_power(U n, U q) {
    U x = 1;
    for (U bit = 1u<<28; bit; bit >>= 1) {
        x = W(x)*x % q;
        if (n & bit) x = (x + (x&1)*q)>>1;
    }
    return x;
}

DEVICE void hit(U* a, U row, int u, U q) {
    mark(a, row*width + (u+int(width)-1)/2, q);
}

// One odd signed representative is possible when q > 2*width.
// The parity sequence of r_n = -2^(-n) mod q packs 32 rows into a word.
// q*T+r_n = 2^32 r_(n+32) and 0 < r_n < q make the carry exactly one.
DEVICE U parity_word(U& r, U q, U neg_inverse) {
    U t = r*neg_inverse;
    r = 1 + high(q,t);
    return t;
}

DEVICE U select_rows(U previous, U current, int h) {
    // A transition followed backwards by h-1 non-transitions.
    U d = current ^ ((current<<1) | (previous>>31));
    if (h == 1) return d;
    int gap = h-1;
    U prior = previous ^ (previous<<1);
    int missing = gap-leading(prior);
    U crosses = (1u << (missing > 0 ? missing : 0))-1;
    U spread = d;
    for (int span=1; span<gap; span*=2) {
        int step = span < gap-span ? span : gap-span;
        spread |= spread<<step;
    }
    return d & ~((spread<<1) | crosses);
}

DEVICE void words(U q, int h, U* a) {
    U inv = q;    // q*q = 1 mod 8. Each Newton step doubles the precision.
    for (int i=0; i<4; ++i) inv *= 2-q*inv;
    U r = q-inverse_power(first-32,q);
    U prev = parity_word(r,q,-inv);
    for (U row=0; row<rows; row+=32) {
        U cur = parity_word(r,q,-inv);
        U mask = select_rows(prev,cur,h);
        while (mask) {
            U j = trailing(mask);
            U window = U(((W(cur)<<32) | prev)>>j);
            int residue = int(1+high(q,window));
            int u = ((cur>>j)&1) ? residue : residue-int(q);
            if (u > -int(width) && u < int(width)) hit(a,row+j,u,q);
            mask &= mask-1;
        }
        prev = cur;
    }
}

// Independent reverse traversal. At row b, center -2^(-first-b) in
// (-q/2,q/2). A hit at b+j gives the exact integer u*2^j there because
// 2^h*width <= q and j < h. The trailing zero count recovers j.
DEVICE void blocks(U q, U h, U* a) {
    U start = ((rows-1)/h)*h;
    U x = inverse_power(first+start,q);
    U scale = (W(1)<<(32+h))/q;
    for (int b=int(start); b>=0; b-=int(h)) {
        bool negative = x <= q/2;
        U center = negative ? x : q-x;
        U j = trailing(center);
        U k = center>>j;
        if (j < h && k < width && U(b)+j < rows)
            hit(a,b+j,negative ? -int(k) : int(k),q);
        // Quotient estimate is exact or one low, leaving a value below 2q.
        x = (x<<h) - high(x,scale)*q;
        if (x>=q) x-=q;
    }
}

DEVICE void single(U q, U* a) {
    U x = inverse_power(first+rows-1,q);
    for (int row=rows-1; row>=0; --row) {
        int u = (x&1) ? -int(x) : int(q-x);
        if (u > -int(width) && u < int(width)) hit(a,row,u,q);
        x += x;
        if (x>=q) x-=q;
    }
}

DEVICE void small(U q, U row, bool independent, U* a) {
    U x = inverse_power(first+row,q);
    if (independent) {
        for (int sign=-1; sign<=1; sign+=2) {
            U k = sign>0 ? q-x : x;
            if (!(k&1)) k+=q;
            for (; k<width; k+=2*q) hit(a,row,sign*int(k),q);
        }
    } else {
        U twice = width-1 + q-x;
        if (twice&1) twice+=q;
        for (U i=(twice/2)%q; i<width; i+=q)
            mark(a,row*width+i,q);
    }
}
