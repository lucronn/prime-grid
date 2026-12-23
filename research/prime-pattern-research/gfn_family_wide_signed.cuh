// Included inside pair_transform::detail, alongside the generated control.
namespace wide {
constexpr int ninth = unit_slot + 1;
static_assert(ninth+3*256 <= single_capacity);

// A row of seven pairs supplies the 2 + 4 + 8 nodes below its first
// split. The ninth level has one forward and two signed inverse roots.
inline void pack(Bank* bank, U q, const std::vector<U>& powers) {
    auto weight = [&](int depth, int prefix, bool inverse) {
        const int span = 1 << depth;
        const U natural = powers[span+prefix];
        const U mirror = powers[2*span-1-prefix];
        const bool direct = depth%4==1 || depth%4==2;
        const U reflected = direct ? q-mirror : mirror;
        const bool use_natural = inverse ? (prefix&1)!=0 : (prefix&2)==0;
        return oriented::encode(use_natural ? natural : reflected, q);
    };
    auto opposite = [](Root w) -> Root { return {-w.value,-w.quotient}; };
    for (int inv=0; inv<2; ++inv) {
        for (int row=0; row<17; ++row) {
            const int depth = row ? 4 : 0;
            const int a = row ? row-1 : 0;
            if (row) {
                Root root = weight(4,a,inv);
                // The inverse uses a-b in every warp instead of b-a on even a.
                if (inv && !(a&1)) root = opposite(root);
                bank->first[2+16*inv+a] = root;
            }
            for (int level=1; level<=3; ++level) {
                for (int group=0; group<(1<<level); group+=2) {
                    const int node = (a<<level)+group;
                    const int plane = (1<<(level-1))-1 + group/2;
                    bank->twins[(7*inv+plane)*17+row] =
                        {weight(depth+level,node,inv),weight(depth+level,node+1,inv)};
                }
            }
        }
    }
    for (int p=0; p<256; ++p) {
        bank->first[ninth+p] = weight(8,p,false);
        const Root w = weight(8,p,true);
        for (int side=0; side<2; ++side) {
            // The register difference always starts with the local sibling.
            const bool negate = (p&1)==side;
            bank->first[ninth+256+256*side+p] = negate ? opposite(w) : w;
        }
    }
}

template<bool Inverse, bool Second, class Roots>
PAIR_INLINE void four(S* x, const Roots* table, int a) {
    const S q = table->first[0].value;
    const S nq = table->first[0].quotient;
    const int row = Second ? a+1 : 0;
    const Root top = table->first[Second ? 2+16*int(Inverse)+a : 1];
    const RootTwin* pairs = table->twins+7*17*int(Inverse)+row;
    const RootTwin parent = pairs[0];
    if constexpr (Inverse) {
        // Depths 3+2 or 7+6. These coincide with the old fused pairs.
        #pragma unroll
        for (int group=0; group<4; ++group) {
            S* v = x+4*group;
            const RootTwin child = pairs[(3+group)*17];
            const RootTwin both = pairs[(1+group/2)*17];
            const Root root = (group&1) ? both.b : both.a;
            if (group&1) {
                cross_inverse<true>(v[0],v[1],v[2],v[3],q,nq,child.a,child.b,root);
            } else {
                cross_inverse<false>(v[0],v[1],v[2],v[3],q,nq,child.a,child.b,root);
            }
        }
        #pragma unroll
        for (int i=0; i<4; ++i) {
            join<false>(x[i],x[i+4],parent.a,q,nq,false,true,true,true);
            join<false>(x[i+8],x[i+12],parent.b,q,nq,true,true,true,true);
        }
        #pragma unroll
        for (int i=0; i<8; ++i) {
            join<!Second>(x[i],x[i+8],top,q,nq,false,Second,false,false);
        }
    } else {
        #pragma unroll
        for (int i=0; i<8; ++i) {
            if constexpr (Second) {
                const U sign = 1u-U(a&2);
                const U plain = U(x[i]);
                const U term = U(oriented::times(x[i+8],top,q));
                x[i] = S(plain+sign*term);
                x[i+8] = S(sign*plain-term);
            } else {
                split(x[i],x[i+8],top,q,nq,false,true);
            }
        }
        #pragma unroll
        for (int i=0; i<4; ++i) {
            split(x[i],x[i+4],parent.a,q,nq,false,false);
            split(x[i+8],x[i+12],parent.b,q,nq,false,false);
        }
        #pragma unroll
        for (int group=0; group<4; ++group) {
            const RootTwin both = pairs[(1+group/2)*17];
            const Root weight = (group&1) ? both.b : both.a;
            S* v = x+4*group;
            #pragma unroll
            for (int i=0; i<2; ++i) {
                S left = v[i+(group&2)];
                S right = v[i+2-(group&2)];
                split(left,right,weight,q,nq,false,true);
                v[i] = left;
                v[i+2] = right;
            }
            const RootTwin child = pairs[(3+group)*17];
            split(v[0],v[1],child.a,q,nq,group&1,false);
            split(v[2],v[3],child.b,q,nq,group&1,false);
        }
    }
}

// data starts in the chosen strip parity, at field offset + 32*h.
template<bool Before, bool Inverse, int InputPitch=32, class Roots>
PAIR_INLINE void column(U* data, const U* src, const Roots* table, S* scratch, int lane) {
    const int a = lane>>5;
    const int c = lane&31;
    S x[16];
    if constexpr (Before) {
        #pragma unroll
        for (int i=0; i<16; ++i) x[i] = S(src[InputPitch*(2*a+32*i)+c]);
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const int mask = 4*(a&3);
            const int src = Inverse ? 512*i+lane : 512*a+32*(i^mask)+c;
            x[i] = scratch[src];
        }
    }
    four<Inverse,Before==Inverse>(x,table,a);
    if constexpr (Before) {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const int mask = 8*(a&1);
            const int dst = Inverse ? 512*a+32*(i^mask)+c : 512*i+lane;
            scratch[dst] = x[i];
        }
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) data[64*a+c+1024*i] = U(x[i]);
    }
}

struct Pair { S keep, send; };

// Negate only after the original signed rounding. sign is +1 for
// the even sibling, -1 for the odd sibling.
template<bool Reverse>
PAIR_INLINE Pair split_ninth(S plain, S other, Root w, S q, U sign) {
    const U term = U(oriented::times(other,w,q));
    if constexpr (Reverse) return {S(sign*U(plain)-term),S(0u-sign*U(plain)-term)};
    return {S(U(plain)+sign*term),S(U(plain)-sign*term)};
}

PAIR_INLINE Pair join_ninth(S local, S peer, Root signed_root, S q) {
    const S sum = local+peer;
    const S difference = local-peer;
    return {fold(sum,-q),floor_times(difference,signed_root,q)};
}

PAIR_INLINE int physical_pair(int p) { return 32*(p&15)+2*(p>>4); }
PAIR_INLINE int outer_r(int lane) { return 2*(lane>>6)+((lane>>3)&1); }
PAIR_INLINE int outer_c(int lane) { return ((lane>>2)&8)+(lane&7); }

template<int Pitch>
PAIR_INLINE int position(int p, int lane) {
    const int r = outer_r(lane);
    return (r>>1)*Pitch + 32*physical_pair(p) + 16*(r&1) + outer_c(lane);
}

// Before the exchange each side owns one value of g bit 2. The
// depth-nine forward input mask is 8*(p&1)+4*side. A local pair
// always lands at register bit 2 clear, its peer at bit 2 set.
template<bool Reverse, int Pitch>
PAIR_INLINE void front(Pair* out, const U* data, const Bank* bank, int p, int lane) {
    const int side = (lane>>4)&1;
    const int mask = 8*(p&1)+4*side;
    const int base = position<Pitch>(p,lane);
    const Root root = bank->first[ninth+p];
    const S q = bank->first[0].value;
    #pragma unroll
    for (int j=0; j<8; ++j) {
        const int i = j+(j&4);
        const int address = base+(i^mask)*(8*Pitch);
        const S plain = S(data[address+32*int(Reverse)]);
        const S other = S(data[address+32*int(!Reverse)]);
        out[j] = split_ninth<Reverse>(plain,other,root,q,1u-2u*side);
    }
}

template<int Pitch>
PAIR_INLINE void back(U* data, const Bank* bank, int p, int lane, const S* x, const S* peer) {
    const int side = (lane>>4)&1;
    const int base = position<Pitch>(p,lane)+64*Pitch*side;
    const Root w = bank->first[ninth+256+256*side+p];
    const S q = bank->first[0].value;
    #pragma unroll
    for (int j=0; j<8; ++j) {
        const Pair out = join_ninth(x[j],peer[j],w,q);
        data[base+8*Pitch*j+32*(p&1)] = U(out.keep);
        data[base+8*Pitch*j+32*(1-(p&1))] = U(out.send);
    }
}
// WIDE_NINE supplies the compact scalar_slot and vector_slot formulas.

template<bool Store, int Rotate>
PAIR_INLINE void quartet(S* x, TileWord* shared, int lane, int mask) {
    #pragma unroll
    for (int i=0; i<16; i+=4) {
        TileWord& word = shared[vector_slot(lane,i,mask)];
        if constexpr (Store) {
            word = TileWord{{x[i+Rotate],x[i+Rotate+1],x[i+(2^Rotate)],x[i+(2^Rotate)+1]}};
        } else {
            const TileWord value = word;
            #pragma unroll
            for (int k=0; k<4; ++k) x[i+(k^Rotate)] = value.v[k];
        }
    }
}

template<int Stride, bool Store, bool Boundary>
PAIR_INLINE void transfer(S* x, TileWord* shared, int lane, int mask) {
    if constexpr (Stride==16) {
        // Only the two outer transposes require a sibling-dependent order.
        if (Boundary && lane>=256) quartet<Store,2>(x,shared,lane,mask);
        else quartet<Store,0>(x,shared,lane,mask);
    } else {
        #pragma unroll
        for (int i=0; i<16; ++i) {
            const auto addr = scalar_slot<Stride>(lane,i,mask);
            S& at = shared[addr.group].v[addr.cell];
            if constexpr (Store) at = x[i];
            else x[i] = at;
        }
    }
}
} // namespace wide
