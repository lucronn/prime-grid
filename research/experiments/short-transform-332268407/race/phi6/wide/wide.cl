// R=B^3=2^90. q odd, q<R/4, 0<=x<2q. One step returns
// (x^2 + u*q) / (R * 2^bit), with 0<=u<R*2^bit, hence <2q.
// Each intermediate below is <7*B^2+4*B < 2^63.
#define RADIX (1u << 30)
#define MASK (RADIX-1)

inline void square(uint* x, const uint* q, uint inv, uint bit) {
    uint a=x[0], b=x[1], c=x[2];
    ulong col0=(ulong)a*a;
    uint u0=(uint)col0*inv & MASK;
    ulong col1=(ulong)(2*a)*b + (ulong)u0*q[1] + ((col0+(ulong)u0*q[0])>>30);
    uint u1=(uint)col1*inv & MASK;
    ulong col2=(ulong)(2*a)*c+(ulong)b*b+(ulong)u0*q[2]+(ulong)u1*q[1]
               + ((col1+(ulong)u1*q[0])>>30);

    // When consuming a set exponent bit we cancel one more bit.
    // Column 3 includes u1*q2+u2*q1 in addition to the even 2*b*c.
    // As q0 is odd, u2 and col2 have identical parity.
    uint u2=(uint)col2*inv & ((RADIX<<bit)-1);
    u2 ^= (((u1&q[2]) ^ ((uint)col2&q[1])) & bit)<<30;
    ulong col3=(ulong)(2*b)*c+(ulong)u1*q[2]+(ulong)u2*q[1]
               + ((col2+(ulong)u2*q[0])>>30);
    ulong col4=(ulong)c*c+(ulong)u2*q[2]+(col3>>30);
    x[0]=(((uint)col3&MASK) | ((uint)col4<<30)) >> bit & MASK;
    x[1]=(uint)(col4>>bit)&MASK;
    x[2]=(uint)(col4>>(30+bit));
}

inline ulong2 residue(uint p, ulong k, ulong max_gap, int unused) {
    ulong lo=(ulong)(uint)k*(2*p)+1;
    ulong hi=(k>>32)*(2*p)+(lo>>32);
    uint q[3]={(uint)lo & MASK, ((uint)lo>>30 | (uint)hi<<2) & MASK, (uint)(hi>>28)};
    // k even and 4|m imply q=1 mod 16. The initial inverse has 8
    // correct bits; two Newton steps suffice for the 31-bit digit.
    uint v=2u-q[0];
    v*=2u-q[0]*v;
    v*=2u-q[0]*v;

    uint low=(uint)k & 31;
    uint gap=(uint)max_gap;
    if (low) gap=min(gap,30u-clz(low & (0u-low)));
    ulong power=((ulong)p<<gap)+90;
    int bits=58-clz(power);
    // After each prefix e of E+90, x represents 2^(90-e) mod q.
    ulong seed=1ul<<(90-(power>>bits));
    if (hi<(1ul<<28)) seed%=((hi<<32)|(uint)lo);
    uint x[3]={(uint)seed&MASK,(uint)(seed>>30),0};
    for (int i=bits-1;i>=0;--i)
        square(x,q,0u-v,(uint)(power>>i)&1u);
    uint a=x[0]|(x[1]<<30);
    ulong b=(x[1]>>2)|((ulong)x[2]<<28);
    if (b>hi || (b==hi && a>=(uint)lo)) {
        b-=hi+(a<(uint)lo);
        a-=(uint)lo;
    }
    return (ulong2)(a,b);
}
