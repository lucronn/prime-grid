// Included after the unmodified cached join and its exact confirmation routine.
namespace fingerprint {
constexpr U columns = 54, rows = 116, half_pairs = 318;
constexpr U left_base = 3*397;
constexpr U right_base = 4*rows;
constexpr U scratch_size = right_base+3*half_pairs;
static_assert(left_base+4*columns <= scratch_size);
static_assert(split == 2092 && threads >= half_pairs);

struct Table {
    U data[scratch_size];
    U heads[buckets], links[side], bitmap[buckets];

    __device__ void put(U index, Digits v) {
        data[3*index] = v.a;
        data[3*index+1] = v.b;
        data[3*index+2] = v.c;
    }

    __device__ Digits get(U index) const {
        Digits v;
        v.a = data[3*index];
        v.b = data[3*index+1];
        v.c = data[3*index+2];
        return v;
    }

    __device__ Digits product(const Position& p, U code) const {
        return p.multiply(get(code&1023),get((code>>10)&1023));
    }

    // Store final pair operands in three 32-bit words instead of radix 2^29.
    __device__ void pair(U offset, Digits v) {
        const Big z = v.value();
        data[offset] = U(z);
        data[offset+1] = U(z>>32);
        data[offset+2] = U(z>>64);
    }

    template<U Size>
    __device__ void transform(U base, U i, Big u) {
        #pragma unroll
        for (U j=0; j<4; ++j) data[base+Size*j+i] = U(u>>(32*j));
    }

    __device__ void insert(U tag, U i) {
        const U bucket = tag>>21;
        atomicOr(&bitmap[bucket],1u<<((tag>>16)&31));
        const U prior = atomicExch(&heads[bucket],i);
        links[i] = ((tag>>1)<<12) | prior;
    }
};
static_assert(sizeof(Table)==32756);

__device__ __forceinline__ Big inverse128(Big q) {
    // q = 1 mod 2^22. The first approximation has 44 correct bits.
    Big inverse = 2-q;
    inverse *= 2-q*inverse;
    inverse *= 2-q*inverse;
    return inverse;
}

__device__ __forceinline__ U tag(U x0,U x1,U x2,U u0,U u1,U u2,U u3) {
    // Floor each partial independently. At a match the missing integer
    // carry from the two tags is in [0,9] (see the modular identity).
    return x0*u3+x1*u2+x2*u1+__umulhi(x0,u2)+__umulhi(x1,u1)+__umulhi(x2,u0);
}

template<bool Left>
__device__ __forceinline__ U lookup(const Table& table, U code, const Position& p,
                                    Digits* audit, Output* out) {
    const U single = (code>>10)&1023;
    const U pair = code&1023;
    const U offset = Left ? 3*pair : right_base+3*(pair-120);
    const U index = Left ? single-120 : (single<3 ? single-1 : single-4);
    constexpr U base = Left ? left_base : 0;
    constexpr U span = Left ? columns : rows;
    const U* v = table.data+offset;
    const U* u = table.data+base+index;
    if (audit) {
        const Big original = p.q*(Big(u[0]) | Big(u[span])<<32 |
                                  Big(u[2*span])<<64 | Big(u[3*span])<<96);
        const Big x = Big(v[0]) | Big(v[1])<<32 | Big(v[2])<<64;
        if (original>=p.q || x>=p.q) atomicAdd(&out->errors,1ULL);
        const Digits z = p.multiply(Digits(x),Digits(original));
        *audit = Left || !z.value() ? z : Digits(p.q-z.value());
    }
    return tag(v[0],v[1],v[2],u[0],u[span],u[2*span],u[3*span]);
}

__device__ __forceinline__ void probe(const Table& table, const Position& p,
                                     const Grid& grid, const Control& control,
                                     W k, U j, U r, Output* out, Hit* records) {
    const U lo = r-10;
    const U first = lo>>21, last = r>>21;
    const U low_bit = 1u<<((lo>>16)&31);
    const U high_bit = 1u<<((r>>16)&31);
    // Most intervals stay in one bitmap word. Only a bucket boundary
    // needs a second walk, even if the two bitmap bits differ.
    for (U pass=0; pass<=U(first!=last); ++pass) {
        const U bucket = pass ? first : last;
        const U bits = pass ? low_bit : (high_bit | (first==last ? low_bit : 0u));
        if (!(table.bitmap[bucket]&bits)) continue;
        U walked = 0;
        for (U i=table.heads[bucket]; i!=end;) {
            if (i>=side || ++walked>side) {
                atomicAdd(&out->errors,1ULL);
                return;
            }
            const U link = table.links[i];
            const U even = (bucket<<21) | ((link>>12)<<1);
            if (r-even<=10) {
                const bool plant = control.bits!=41 && k==control.k && !j && i<3;
                if (plant || grid.eligible(i,j)) {
                    atomicAdd(&out->checks,1ULL);
                    const U multiplier = control.bits==41 ? 1 : 5;
                    const Big x = original(grid,i,control,k,p.q);
                    if (confirm(p,x,multiplier*grid.value(side+j))) {
                        const auto at = atomicAdd(&out->hits,1ULL);
                        if (at<capacity) records[at] = {k,i,j};
                    }
                }
            }
            i = link&end;
        }
    }
}

struct Pending {
    Digits early, late;
    Big u;
};

__global__ void __launch_bounds__(threads,2) screen(
    const W* positions, const Grid* data, Control control, Output* out, Hit* records, Digits* audit) {
    __shared__ Table table;
#ifdef FINGERPRINT_SERIAL
    constexpr U start=0, step=1, copies=threads;
#else
    const U start=threadIdx.x;
    constexpr U step=threads, copies=1;
#endif
    const Grid& grid = *data;
    const W k = positions[blockIdx.x];
    const Position p(k);
    const bool sample = control.k==k;
    const U multiplier = control.bits==41 ? 1 : 5;
    for (U i=start; i<buckets; i+=step) {
        table.heads[i] = end;
        table.bitmap[i] = 0;
    }
    for (U i=start; i<119; i+=step) {
        const W base = grid.seeds[i]*(i<58 ? 1 : multiplier);
        Digits z = p.multiply(Digits(base*base),p.scale);
        #pragma unroll 1
        for (U n=0; n<20; ++n) z = inverse_gate::square(z,p.modulus,0);
        const Big v = z.value();
        table.put(grid.slots[i],Digits(v>=p.q ? v-p.q : v));
    }
    U first = 0;
    for (U level=0; level<levels; ++level) {
        __syncthreads();
        const U stop = grid.stops[level];
        for (U i=first+start; i<stop; i+=step) {
            const U code = grid.steps[i];
            table.put(code>>20,table.product(p,code));
        }
        first = stop;
    }
    __syncthreads();
    const Big inverse = inverse128(p.q);
    for (U i=start; i<223; i+=step)
        table.pair(3*(174+i),table.product(p,grid.pairs[i]));
    for (U i=start; i<columns; i+=step)
        table.transform<columns>(left_base,i,inverse*table.get(120+i).value());
    __syncthreads();
    for (U i=start; i<side; i+=step) {
        U t = lookup<true>(table,grid.cached[i],p,sample ? audit+i : nullptr,out);
        if (sample && multiplier==5 && i<3) {
            Digits z;
            z.a = control.a;
            z.b = control.b;
            z.c = control.c;
            const Big x = z.value(), u = inverse*p.one.value();
            t = tag(U(x),U(x>>32),U(x>>64),U(u),U(u>>32),U(u>>64),U(u>>96));
        }
        table.insert(t,i);
    }

    // Both row batches need the original 119 values. Consume them before
    // overlaying the scratch array. Hold one pair per lane across 583 probes.
    Pending pending[copies];
    for (U t=0; t<copies; ++t) {
        const U i = start+t;
        if (i<half_pairs) {
            pending[t].early = table.product(p,grid.pairs[223+half_pairs+i]);
            pending[t].late = table.product(p,grid.pairs[223+i]);
        }
        if (i<rows) pending[t].u = inverse*table.get(i<2 ? i+1 : i+4).value();
    }
    __syncthreads();
    for (U t=0; t<copies; ++t) {
        const U i = start+t;
        if (i<rows) table.transform<rows>(0,i,pending[t].u);
        if (i<half_pairs) table.pair(right_base+3*i,pending[t].early);
    }
    __syncthreads();
    for (U batch=0; batch<2; ++batch) {
        if (batch) {
            __syncthreads();
            for (U t=0; t<copies; ++t) {
                const U i = start+t;
                if (i<half_pairs) table.pair(right_base+3*i,pending[t].late);
            }
            __syncthreads();
        }
        for (U pos=(batch ? 0 : split)+start; pos<(batch ? split : side); pos+=step) {
            const U code = grid.cached[side+pos];
            const U j = code>>20;
            const U r = 0u-lookup<false>(table,code,p,sample ? audit+side+j : nullptr,out);
            probe(table,p,grid,control,k,j,r,out,records);
        }
    }
}
} // namespace fingerprint
