// Insert inside pair_transform::detail after the four original layers.
// All products here use the actual oriented weights, including reciprocal roots.
struct Weights {
    S alpha, beta, gamma, delta, epsilon, zeta;
};

inline S symmetric(oriented::I x, S q) {
    const S r = S(x % q);
    if (r > q/2) return r-q;
    if (r < -q/2) return r+q;
    return r;
}

inline Weights weights(S alpha, S w, S u, S v, S q) {
    using oriented::I;
    const S beta = symmetric(I(alpha)*w,q);
    return {alpha,beta,symmetric(I(alpha)*u,q),symmetric(I(beta)*u,q),
            symmetric(I(alpha)*v,q),symmetric(-I(beta)*v,q)};
}

inline Weights choose_scale(S w, S u, S v, S q) {
    using oriented::I;
    const auto magnitude = [](S a) -> I { return a < 0 ? -I(a) : a; };
    for (S a=1; a<=32768; ++a) {
        const auto p = weights(a,w,u,v,q);
        const I top = a+magnitude(p.beta);
        const I y = magnitude(p.gamma)+magnitude(p.delta);
        const I z = magnitude(p.epsilon)+magnitude(p.zeta);
        if (50*(top+(y>z ? y : z)) < 19*I(q)) return p;
    }
    throw std::logic_error("missing small quartet scale");
}

// In the expanded bank the third run also carries the restoring scalar
// shared by all sixteen descendants. The compact bank restores a run earlier.
inline void setup_quartets(Bank* bank, U q, const Root* out) {
    using dither_ntt::detail::power;
    using oriented::I;
    const W radix = (W(1)<<32)%q;
    const W target = power(U(radix),QUARTET_COMPACT ? 5 : 4,q);
    W scales[1024]{};
    S restore[512];
    for (int b=2; b<=512; b*=16) {
        const int prior = (b-2)/15;
        for (int i=0; i<b; ++i) {
            const Root* f = out+b+i;
            const Weights p = choose_scale(f[0].value,f[b].value,f[2*b].value,S(q));
            const W parent = b == 2 ? 1 : scales[(b+i)/16];
            scales[b+i] = parent*U(p.alpha)%q;
            const Root head{p.alpha,p.beta};
            bank->twins[7*prior+i] = {{p.gamma,p.delta},{p.epsilon,p.zeta}};
            if (b == 512) {
                const U inv = power(U(scales[b+i]),q-2,q);
                restore[i] = symmetric(I(target*inv),S(q));
#if !QUARTET_COMPACT
                bank->scaled[i] = {head,{restore[i],-2*restore[i]}};
                continue;
#endif
            }
            bank->first[2+2*prior+i] = head;
        }
    }
    constexpr int b = 8192;
    constexpr int prior = (b-2)/15;
    for (int i=0; i<b; ++i) {
        // Read the natural rows before overwriting either mirrored entry.
        const Root* f = out+b+i;
        const Root* m = out+2*b-1-i;
        RootTwin* v = bank->twins+7*prior+i;
#if QUARTET_COMPACT
        const Weights first = weights(restore[i/16],f[0].value,f[b].value,f[2*b].value,S(q));
        bank->first[2+2*prior+i] = {first.alpha,first.beta};
        v[0] = {{first.gamma,first.delta},{first.epsilon,first.zeta}};
        constexpr S a = 1;
#else
        const S a = restore[i/16];
#endif
        const auto p = weights(a,f[3*b].value,f[7*b].value,f[8*b].value,S(q));
        const auto r = weights(a,f[4*b].value,m[12*b].value,m[11*b].value,S(q));
#if QUARTET_COMPACT
        // p.epsilon and r.gamma already occur in plane six. The two
        // opposite groups read the same pairs at the reflected index.
        v[2*b] = {{p.beta,p.gamma},{p.delta,p.zeta}};
        v[4*b] = {{r.beta,r.epsilon},{r.delta,r.zeta}};
#else
        // Reversing the parent interchanges the roles of its children.
        const auto s = weights(a,m[4*b].value,f[12*b].value,f[11*b].value,S(q));
        const auto t = weights(a,m[3*b].value,m[7*b].value,m[8*b].value,S(q));
        v[2*b] = {{p.beta,r.beta},{s.beta,t.beta}};
        v[4*b] = {{p.gamma,p.delta},{p.epsilon,p.zeta}};
        bank->third[i] = {{r.gamma,r.delta},{r.epsilon,r.zeta}};
        bank->extra[i] = {{s.gamma,s.delta},{s.epsilon,s.zeta}};
        bank->extra[b+i] = {{t.gamma,t.delta},{t.epsilon,t.zeta}};
#endif
    }
}

PAIR_INLINE oriented::I wide_add(S a, S b, oriented::I addend) {
#if defined(__CUDA_ARCH__) && defined(QUARTET_WIDE_MAD)
    oriented::I result;
    asm("mad.wide.s32 %0, %1, %2, %3;" : "=l"(result) : "r"(a), "r"(b), "l"(addend));
    return result;
#else
    return oriented::I(a)*b+addend;
#endif
}

PAIR_INLINE S quartet_finish(oriented::I t, S q) {
    const S m = S(U(t)*U(q-2));
    return S(wide_add(q,m,t)>>32);
}

// The reversed signs on outputs 1 and 3 are uniform until the terminal square.
PAIR_INLINE void quartet(S& a, S& c, S& b, S& d, Root head, RootTwin tail, S twice, S q) {
    using oriented::I;
    const S neg_beta = -2*head.quotient;
    const I p = wide_add(head.quotient,b,I(head.value)*a);
    const I y = wide_add(tail.a.quotient,d,wide_add(tail.a.value,c,p));
    const I z = wide_add(tail.b.quotient,d,wide_add(tail.b.value,c,p));
    const I other_y = wide_add(neg_beta,b,wide_add(twice,a,y));
    const I plus_z = wide_add(neg_beta,b,z);
    const I other_z = wide_add(twice,a,z);
#ifdef CHECK_QUARTET_INTEGERS
    const I n = I(head.quotient)*b - I(head.value)*a;
    assert(y == I(tail.a.quotient)*d + (I(tail.a.value)*c+p));
    assert(other_y == I(tail.a.quotient)*d + (I(tail.a.value)*c-p));
    assert(plus_z == I(tail.b.quotient)*d + (I(tail.b.value)*c-n));
    assert(other_z == I(tail.b.quotient)*d + (I(tail.b.value)*c+n));
    for (I sum : {y,other_y,plus_z,other_z}) {
        const I reduced = quartet_finish(sum,q);
        assert(reduced*(I(1)<<32) == sum+I(q)*S(U(sum)*U(q-2)));
        assert(reduced == I(oriented::finish(sum,q))-(U(sum)==0x80000000u ? q : 0));
    }
#endif
    a = quartet_finish(y,q);
    c = quartet_finish(other_y,q);
    b = quartet_finish(plus_z,q);
    d = quartet_finish(other_z,q);
}

#if QUARTET_COMPACT
PAIR_INLINE S unit_finish(oriented::I partial, U adjust, S q) {
    const S m = S(U(partial)*U(q-2)+adjust);
    return S(wide_add(q,m,partial)>>32);
}

template<bool Odd>
PAIR_INLINE void unit_quartet(S& a, S& c, S& b, S& d, RootTwin v, S shared, S q) {
    using oriented::I;
    const S beta = v.a.value;
    const S gamma = Odd ? shared : v.a.quotient;
    const S epsilon = Odd ? v.a.quotient : shared;
    const I p = wide_add(beta,b,I(1)<<31);
    const I y = wide_add(v.b.value,d,wide_add(gamma,c,p));
    const I z = wide_add(v.b.quotient,d,wide_add(epsilon,c,p));
    const I other_y = wide_add(-2*beta,b,y);
    const I plus_z = wide_add(-2*beta,b,z);
    const U adjust = U(q-2)*U(a)+(1u<<31);
#ifdef CHECK_QUARTET_INTEGERS
    S w=a, x=c, u=b, t=d;
    quartet(w,x,u,t,{1,beta},{{gamma,v.b.value},{epsilon,v.b.quotient}},-2,q);
#endif
    a = unit_finish(y,adjust,q);
    c = unit_finish(other_y,0u-adjust,q);
    b = unit_finish(plus_z,adjust,q);
    d = unit_finish(z,0u-adjust,q);
#ifdef CHECK_QUARTET_INTEGERS
    assert(a==w && c==x && b==u && d==t);
#endif
}
#endif

template<int Base>
PAIR_INLINE ColumnWords quartet_run(ColumnWords x, S q, const Bank* w, int start) {
    constexpr int prior = (Base-2)/15;
    const int i = start-Base;
    const RootTwin* v = w->twins+7*prior+i;
#if !QUARTET_COMPACT
    if constexpr (Base == 8192) {
        x = layer0<false,Base>(x,q,w,start);
        x = layer1<false,Base>(x,q,w,start);
        const Root restore = w->scaled[i/16].b;
        const S a = restore.value, twice = restore.quotient;
        const RootTwin beta = v[2*Base];
        // Conjugate by XOR h for quartet h, swapping parent and child inputs
        // and reversing the corresponding output permutation symmetrically.
        quartet(x.r0,x.r1,x.r2,x.r3,{a,beta.a.value},v[4*Base],twice,q);
        quartet(x.r5,x.r4,x.r7,x.r6,{a,beta.a.quotient},w->third[i],twice,q);
        quartet(x.r10,x.r11,x.r8,x.r9,{a,beta.b.value},w->extra[i],twice,q);
        quartet(x.r15,x.r14,x.r13,x.r12,{a,beta.b.quotient},w->extra[Base+i],twice,q);
    } else
#endif
    {
#if QUARTET_COMPACT
        const Root head = w->first[2+2*prior+i];
#else
        static_assert(Base == 2 || Base == 32 || Base == 512);
        const Root head = Base == 512 ? w->scaled[i].a : w->first[2+2*prior+i];
#endif
        const S twice = -2*head.value;
        const RootTwin tail = *v;
        quartet(x.r0,x.r4,x.r8,x.r12,head,tail,twice,q);
        quartet(x.r1,x.r5,x.r9,x.r13,head,tail,twice,q);
        quartet(x.r2,x.r6,x.r10,x.r14,head,tail,twice,q);
        quartet(x.r3,x.r7,x.r11,x.r15,head,tail,twice,q);
#if QUARTET_COMPACT
        if constexpr (Base == 8192) {
            const RootTwin* m = w->twins+7*prior+Base-1-i;
            constexpr int common = 7*prior+6*Base;
            const int j = Base-1-i;
            const RootTwin direct = w->twins[common+i];
            const RootTwin reverse = w->twins[common+j];
            unit_quartet<false>(x.r0,x.r1,x.r2,x.r3,v[2*Base],direct.a.value,q);
            unit_quartet<true>(x.r5,x.r4,x.r7,x.r6,v[4*Base],reverse.b.value,q);
            unit_quartet<true>(x.r10,x.r11,x.r8,x.r9,m[4*Base],direct.b.value,q);
            unit_quartet<false>(x.r15,x.r14,x.r13,x.r12,m[2*Base],reverse.a.value,q);
            return x;
        }
#endif
        x = layer2<false,Base>(x,q,w,start);
        x = layer3<false,Base>(x,q,w,start);
    }
    return x;
}
