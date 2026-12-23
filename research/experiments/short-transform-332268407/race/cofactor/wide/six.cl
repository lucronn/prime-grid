// R=2^84. For q<2^78 and x<3q, unsigned REDC(x^2) is below
// q + 9q^2/R < 1.15q. A subsequent doubling leaves x < 3q.
// Each column before carrying has at most twelve 14-bit products.
// A carry less than 12*2^14 keeps each sum below 12*2^28.
inline void step84(uint *x, const uint *q, uint inv, uint shift) {
    uint z[12] = {
        x[0]*x[0],
        2*x[0]*x[1],
        2*x[0]*x[2] + x[1]*x[1],
        2*(x[0]*x[3]+x[1]*x[2]),
        2*(x[0]*x[4]+x[1]*x[3])+x[2]*x[2],
        2*(x[0]*x[5]+x[1]*x[4]+x[2]*x[3]),
        2*(x[1]*x[5]+x[2]*x[4])+x[3]*x[3],
        2*(x[2]*x[5]+x[3]*x[4]),
        2*x[3]*x[5]+x[4]*x[4],
        2*x[4]*x[5],
        x[5]*x[5],0
    };
    #pragma unroll
    for (uint i=0; i<6; ++i) {
        uint digit=(z[i]*inv)&MASK;
        z[i+1]+=(z[i]+digit*q[0])>>14;
        #pragma unroll
        for (uint j=1; j<6; ++j) z[i+j]+=digit*q[j];
    }
    // Double after carrying. Shifting unnormalized columns would wrap.
    uint prior=0;
    #pragma unroll
    for (uint i=0; i<6; ++i) {
        uint column=z[6+i];
        if (i<5) z[7+i]+=column>>14;
        uint digit=((column & MASK)<<shift)+prior;
        x[i]=digit&MASK;
        prior=digit>>14;
    }
}

inline ulong2 residue(uint p, ulong k, ulong initial, int bits) {
    ulong lo=(ulong)(uint)k*(2*p)+1;
    ulong hi=(k>>32)*(2*p)+(lo>>32);
    uint q[6]={(uint)lo&MASK,(uint)(lo>>14)&MASK,
               ((uint)(lo>>28)&15)|(((uint)hi&1023)<<4),
               (uint)(hi>>10)&MASK,(uint)(hi>>24)&MASK,(uint)(hi>>38)};
    uint inv=(3*(uint)lo)^2;
    inv*=2-inv*(uint)lo;
    inv*=2-inv*(uint)lo;
    // e=prefix(p+83)+1. The next bit b gives e'=2e-(1-b).
    // A square and an optional doubling thus maintain x = 2^(84-e).
    uint recoded=p+83;
    initial=1ul<<(83-(recoded>>bits));
    uint x[6]={(uint)initial&MASK,(uint)(initial>>14)&MASK,
               (uint)(initial>>28)&MASK,(uint)(initial>>42),0,0};
    for (int i=bits-1; i>=0; --i)
        step84(x,q,-inv,1-((recoded>>i)&1));

    uint low=x[0]|(x[1]<<14)|(x[2]<<28);
    ulong high=(x[2]>>4)|(x[3]<<10)|((ulong)x[4]<<24)|((ulong)x[5]<<38);
    #pragma unroll
    for (uint i=0; i<2; ++i) {
        if (high>hi || (high==hi && low>=(uint)lo)) {
            high-=hi+(low<(uint)lo);
            low-=(uint)lo;
        }
    }
    return (ulong2)(low,high);
}

__kernel void prime_powers(__global const ulong* input, __global ulong2* output,
                           uint p, ulong initial, int bits) {
    size_t i=get_global_id(0);
    output[i]=residue(p,input[i],initial,bits);
}
