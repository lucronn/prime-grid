// Included inside four_wave after the ordinary seed helpers.
// The recovery temporaries use 372 words before insertion writes any links.
struct Cache {
    U words[3*slots+side];

    __device__ __forceinline__ void put(U slot, Digits x) {
        words[3*slot] = x.a;
        words[3*slot+1] = x.b;
        words[3*slot+2] = x.c;
    }

    __device__ __forceinline__ Digits get(U slot) const {
        Digits x;
        x.a = words[3*slot];
        x.b = words[3*slot+1];
        x.c = words[3*slot+2];
        return x;
    }

    __device__ __forceinline__ U& link(U i) { return words[3*slots+i]; }
    __device__ __forceinline__ U link(U i) const { return words[3*slots+i]; }
};

struct Table {
    Cache cache;
    Digits factor[2];
    U high[left_transforms], inverse[4];
    U head[buckets], bitmap[buckets], aligned[(side+31)/32];

    __device__ void insert(U i, U right) {
        const U h = right>>22;
        atomicOr(bitmap+h,1u<<((right>>17)&31));
        const U prior = atomicExch(head+h,i);
        cache.link(i) = ((right>>2)<<12) | prior;
#ifdef FOUR_WAVE_SERIAL
        if (!(i&31)) aligned[i>>5] = 0;
        aligned[i>>5] |= U((right&3)==0)<<(i&31);
#endif
    }

    // Fill the final partial warp with inactive keys for the ballot.
    __device__ void insert_warp(U i, U right) {
#ifndef FOUR_WAVE_SERIAL
        U mask;
        asm volatile("{ .reg .pred eq; setp.eq.u32 eq, %1, 0; "
                     "vote.sync.ballot.b32 %0, eq, 0xffffffff; }"
                     : "=r"(mask) : "r"(right&3));
        if (!(i&31)) aligned[i>>5] = mask;
#endif
        if (i<side) insert(i,right);
    }

    __device__ U key(const Position& p, U code, Digits* audit) const {
        const Digits raw = cache.get(code&1023), packed = cache.get((code>>10)&1023);
        const U top = high[code>>20];
        if (audit) {
            const Big u = Big(top)<<96 | Big(packed.c)<<64 | W(packed.b)<<32 | packed.a;
            *audit = p.multiply(raw,Digits(u*p.q));
        }
        const Big x = raw.value();
        return tag(U(x),U(x>>32),U(x>>64),packed.a,packed.b,packed.c,top);
    }

    __device__ void probe(const Position& p, const Plan& plan, U scale, U row, U left_tag,
                          Output* out, Hit* hits, U capacity) const {
        // The old join accepted B - floor4(A) <= 12 in unsigned arithmetic.
        const U lo = left_tag & ~3u, hi = lo+12;
        const U first = lo>>22, last = hi>>22;
        const U low = 1u<<((lo>>17)&31), high_bit = 1u<<((hi>>17)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U h = pass ? first : last;
            const U bits = pass ? low : high_bit | (first==last ? low : 0u);
            if (!(bitmap[h]&bits)) continue;
            U visited = 0;
            for (U col=head[h]; col!=end; col=cache.link(col)&end) {
                if (col>=side || ++visited>side) {
                    atomicAdd(&out->errors,1ULL);
                    return;
                }
                const U saved = (h<<22) | ((cache.link(col)>>12)<<2);
                if (saved-lo>12) continue;
                if (saved==hi && !(aligned[col>>5] & (1u<<(col&31)))) continue;
                atomicAdd(&out->checks,1ULL);
                if (!confirm(p,scale*fourth(plan.x[row]),fourth(plan.y[col]))) continue;
                const auto at = atomicAdd(&out->hits,1ULL);
                if (at<capacity) hits[at] = {W(p.q>>24),row,col};
                else atomicAdd(&out->errors,1ULL);
            }
        }
    }
};
static_assert(sizeof(Table)==32724);

template<U Threads>
__global__ void __launch_bounds__(Threads,2) screen(
        const W* positions, const Plan* data, U scale, Output* out, Hit* hits,
        U capacity, W sample, Digits* audit) {
    __shared__ Table table;
#ifdef FOUR_WAVE_SERIAL
    constexpr U lane = 0, stride = 1;
#else
    const U lane = threadIdx.x;
    constexpr U stride = Threads;
    static_assert(Threads%32==0);
    // Every warp ballot and loop stride assumes this exact block shape.
    if (blockDim.x!=Threads || blockDim.y!=1 || blockDim.z!=1) {
        if (!(lane || threadIdx.y || threadIdx.z)) atomicAdd(&out->errors,1ULL);
        return;
    }
#endif
    const Plan& plan = *data;
    const W t = positions[blockIdx.x];
    const Position p(4*t);
    if (!lane) {
        const Big inv = inverse128(p.q);
        #pragma unroll
        for (U i=0; i<4; ++i) table.inverse[i] = U(inv>>(32*i));
    }
    for (U i=lane; i<buckets; i+=stride) {
        table.head[i] = end;
        table.bitmap[i] = 0;
    }
    // SEED_LADDERS
#ifndef FOUR_WAVE_SERIAL
    if (scale!=4 && lane<2) asm volatile("bar.warp.sync 3;" ::: "memory");
#endif
    if (!lane) {
        table.cache.put(159,scale==4 ? table.factor[0]
                                    : p.multiply(table.factor[0],table.factor[1]));
    }
    __syncthreads();
    const U* words = table.inverse;
    const Big inv = Big(words[3])<<96 | Big(words[2])<<64 | W(words[1])<<32 | words[0];
    U first = 0;
    #pragma unroll
    for (U phase=0; phase<2; ++phase) {
        #pragma unroll
        for (U level=0; level<3; ++level) {
            const U stop = plan.stops[3*phase+level];
            const U offset = level<2 ? 160 : 0;
            for (U i=first+lane; i<stop; i+=stride) {
                const U op = plan.steps[i];
                const Digits a = table.cache.get(op&2047);
                const Digits b = table.cache.get((op>>11)&2047);
                table.cache.put(offset+(op>>22),p.multiply(a,b));
            }
            if (level<2) __syncthreads();
            first = stop;
        }

        // The first conversions use the same lane as their just-finished product.
        const U n = phase ? left_transforms : right_transforms;
        for (U i=lane; i<n; i+=stride) {
            const U op = plan.transform[(1-phase)*left_transforms+i];
            const Big v = inv*table.cache.get(op&1023).value();
            Digits packed;
            packed.a = U(v); packed.b = U(v>>32); packed.c = U(v>>64);
            table.cache.put(op>>10,packed);
            table.high[i] = U(v>>96);
        }
        __syncthreads();
        constexpr U rounded = (side+31)&~31u;
        for (U i=lane; i<(phase ? side : rounded); i+=stride) {
            const U rank = (1-phase)*side+i;
            U value = 0;
            if (i<side) value = table.key(p,plan.terms[rank],t==sample ? audit+rank : nullptr);
            if (phase==0) table.insert_warp(i,0u-value);
            else table.probe(p,plan,scale,i,value,out,hits,capacity);
        }
        if (phase==0) __syncthreads();
    }
}
} // namespace four_wave
