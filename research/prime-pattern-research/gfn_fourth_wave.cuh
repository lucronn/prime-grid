// Include after the original wave ladder, confirmation and output types.
namespace fourth {
constexpr U shared_primes = 254, prime_count = 304, levels = 13;
constexpr U left_high = 3*1030, right_high = 3*805, shift = 3*342;
constexpr U scratch = axes+2048, words = scratch+shift+right_high+256;
static_assert(threads==416 && axes==2400 && end==4095 && words==8145);
static_assert(scratch+left_high+243 <= words && shift >= 1024);

struct Plan {
    U prime[prime_count], offsets[prime_count], reciprocal[prime_count];
    U private_inverse[50], coefficient[5][256], bias[5][8];
    U forward[255], stops[levels], steps[1694], transforms[499], terms[2*axes];
    U values[2*axes];
};

struct Tables {
    Plan plan;
    uint16_t entries[283076];
};

#ifdef FOURTH_SERIAL
constexpr U stride = 1, root_stride = 32;
#else
constexpr U stride = threads, root_stride = threads;
#endif

__device__ __forceinline__ Digits get(const U* cache, U slot) {
    Digits d;
    d.a = cache[3*slot];
    d.b = cache[3*slot+1];
    d.c = cache[3*slot+2];
    return d;
}

__device__ __forceinline__ void put(U* cache, U slot, Digits d) {
    cache[3*slot] = d.a;
    cache[3*slot+1] = d.b;
    cache[3*slot+2] = d.c;
}

__device__ __forceinline__ Big inverse128(Big q) {
    Big u = 2-q;
    u *= 2-q*u;
    u *= 2-q*u;
    return u;
}

__device__ __forceinline__ U digit(const Tables& data, W k, U i) {
    const U p = data.plan.prime[i], reciprocal = data.plan.reciprocal[i];
    const U low = Position::reduce(U(k),p,reciprocal);
    const U high = Position::reduce(U(k>>32),p,reciprocal);
    const U residue = Position::reduce(low+high*(0u-p*reciprocal),p,reciprocal);
    return data.entries[data.plan.offsets[i]+residue];
}

// Eight warps sum five balanced coefficient columns each. The same
// unsigned wrap is used on the host and on device, including the top word.
__device__ __forceinline__ void roots(const Tables& data, W k, U lane, U* cache) {
    for (U i=lane; i<256; i+=root_stride) {
        const U group = i/32;
        U sums[5];
#ifdef FOURTH_SERIAL
        U inputs[32];
        for (U t=0; t<32; ++t) inputs[t] = i+t<shared_primes ? digit(data,k,i+t) : 0;
#else
        const U g = i<shared_primes ? digit(data,k,i) : 0;
#endif
        #pragma unroll
        for (U column=0; column<5; ++column) {
#ifdef FOURTH_SERIAL
            U sum = 0;
            for (U t=0; t<32; ++t) sum += inputs[t]*data.plan.coefficient[column][i+t];
#else
            U sum = g*data.plan.coefficient[column][i];
            #pragma unroll
            for (U delta=16; delta; delta>>=1) sum += __shfl_xor_sync(~0u,sum,delta);
#endif
            sums[column] = sum;
        }
        if ((i&31)==0) {
            U carry = 0;
            Big packed = 0;
            #pragma unroll
            for (U j=0; j<5; ++j) {
                const U value = sums[j]+data.plan.bias[j][group]+carry;
                packed |= Big(j==4 ? value : value&262143)<<(18*j);
                carry = value>>18;
            }
            const Big h = packed>>17;
            const Big x = (h+(Big(k*W(h))<<24))&(grouped::radix-1);
            put(cache,775+group,Digits(x));
        }
    }
}

__device__ __forceinline__ Big singleton(const Tables& data, const Position& p, W k, U i) {
    const U prime = data.plan.prime[shared_primes+i], inv = data.plan.private_inverse[i];
    Big numerator = grouped::radix/16+p.q*digit(data,k,shared_primes+i);
    const U a = U(numerator)*inv;
    numerator = (numerator-W(a)*prime)>>32;
    const U b = U(numerator)*inv;
    const U c = U((numerator-W(b)*prime)>>32)*inv;
    return Big(c)<<64 | W(b)<<32 | a;
}

template<bool Shallow>
__device__ __forceinline__ void seeds(const Tables& data, const Position& p, W k,
                                      U lane, U* cache) {
    for (U i=lane; i<314; i+=stride) {
        U slot, count;
        Digits z;
        if (i<255) {
            const U prime = i ? data.plan.prime[i-1] : 2;
            const W fourth = W(prime)*prime*prime*prime;
            const Big start = i ? Big(fourth)*fourth : Big(1)<<64;
            z = p.multiply(Digits(start),p.scale);
            slot = data.plan.forward[i];
            count = i ? 20 : 17;
        } else if (i==255) {
            z = Digits(Big(1)<<23);
            slot = 724;
            count = 17;
        } else {
            slot = i<264 ? 775+i-256 : 725+i-264;
            Big value = i<264 ? get(cache,slot).value() : singleton(data,p,k,i-264);
            if constexpr (Shallow) {
                W reduced = 0;
                for (int bit=86; bit>=0; --bit) {
                    reduced = 2*reduced+(U(value>>bit)&1);
                    if (reduced>=W(p.q)) reduced -= W(p.q);
                }
                value = reduced;
            } else if (value>=2*p.q) {
                // The largest private input is less than (1+2048/1621)q.
                value -= p.q;
            }
            z = Digits(value);
            count = 23;
        }
        put(cache,slot,ladder(p,z,count));
    }
}

// The four descending layers overwrite inputs used elsewhere in that layer.
// The deferred array has just one slot per hardware thread.
template<bool Right>
__device__ __forceinline__ void assemble(const Plan& plan, const Position& p,
                                         U lane, U* cache) {
    U first = Right ? plan.stops[9] : 0;
    #pragma unroll 1
    for (U level=Right ? 10 : 0; level<(Right ? levels : 10); ++level) {
        const U stop = plan.stops[level];
        const bool defer = !Right && level>=5 && level<=8;
        Digits pending[threads/stride];
        U target[threads/stride];
        for (U rank=0; rank<threads/stride; ++rank) {
            const U i = first+lane+rank*stride;
            if (i>=stop) break;
            const U code = plan.steps[i];
            const Digits x = get(cache,code&1023), y = get(cache,(code>>10)&1023);
            const Digits product = p.multiply(x,y);
            if (defer) {
                pending[rank] = product;
                target[rank] = code>>20;
            } else {
                put(cache,code>>20,product);
            }
        }
        if (defer) {
            __syncthreads();
            for (U rank=0; rank<threads/stride; ++rank) {
                if (first+lane+rank*stride>=stop) break;
                put(cache,target[rank],pending[rank]);
            }
        }
        __syncthreads();
        first = stop;
    }
}

template<bool Right>
__device__ __forceinline__ void transform(const Plan& plan, Big inverse, U lane, U* cache) {
    constexpr U high = Right ? right_high : left_high;
    for (U i=lane; i<(Right ? 256 : 243); i+=stride) {
        const U code = plan.transforms[(Right ? 243 : 0)+i];
        const Big u = get(cache,code&1023).value()*inverse;
        const U dst = 3*(code>>10);
        cache[dst] = U(u);
        cache[dst+1] = U(u>>32);
        cache[dst+2] = U(u>>64);
        cache[high+i] = U(u>>96);
    }
    __syncthreads();
}

__device__ __forceinline__ U tag(Big x, U u0, U u1, U u2, U u3) {
    const U a = U(x), b = U(x>>32), c = U(x>>64);
    return a*u3+b*u2+c*u1+__umulhi(a,u2)+__umulhi(b,u1)+__umulhi(c,u0);
}

template<bool Right>
__device__ __forceinline__ U terminal(const U* cache, U code, const Position& p,
                                      Digits* audit, Output* out) {
    const U* low = cache+3*(code&1023);
    const U high = cache[(Right ? right_high : left_high)+(code>>20)];
    const Digits x = get(cache,(code>>10)&1023);
    if (audit) {
        const Big u = Big(high)<<96 | Big(low[2])<<64 | W(low[1])<<32 | low[0];
        const Big y = u*p.q;
        if (x.value()>=p.q || y>=p.q) atomicAdd(&out->errors,1ULL);
        const Digits z = p.multiply(x,Digits(y));
        *audit = Right ? Digits(p.q-z.value()) : z;
    }
    return tag(x.value(),low[0],low[1],low[2],high);
}

template<bool Packed>
struct Table {
    static constexpr U count = Packed ? 2048 : 1024;
    static constexpr U drop = Packed ? 1 : 2;
    static constexpr U head_shift = 20+drop;
    static constexpr U bit_shift = head_shift-5;
    static constexpr U span = 9+(1u<<drop)-1;
    U data[words], inverse[4];

    __device__ U head(U bucket) const {
        if constexpr (Packed) return (data[axes+bucket/2]>>(16*(bucket&1)))&end;
        return data[axes+bucket];
    }

    __device__ void insert(U t, U i) {
        const U bucket = t>>head_shift;
        if constexpr (!Packed) atomicOr(data+axes+1024+bucket,1u<<((t>>bit_shift)&31));
        const U prior = atomicExch(data+axes+bucket,i);
        data[i] = ((t>>drop)<<12)|prior;
    }

    __device__ void finish(U lane, Output* out) {
        __syncthreads();
        if constexpr (Packed) {
            constexpr U groups = (1024+stride-1)/stride;
            U pairs[groups];
#ifndef FOURTH_SERIAL
            #pragma unroll
#endif
            for (U j=0; j<groups; ++j) {
                const U i = lane+j*stride;
                if (i<1024) pairs[j] = data[axes+2*i] | (data[axes+2*i+1]<<16);
            }
            __syncthreads();
#ifndef FOURTH_SERIAL
            #pragma unroll
#endif
            for (U j=0; j<groups; ++j) {
                const U i = lane+j*stride;
                if (i<1024) data[axes+i] = pairs[j];
            }
            __syncthreads();
            for (U b=lane; b<count; b+=stride) {
                U bits = 0, walked = 0;
                for (U i=head(b); i!=end; i=data[i]&end) {
                    if (i>=axes || ++walked>axes) {
                        atomicAdd(&out->errors,1ULL);
                        break;
                    }
                    bits |= 1u<<(data[i]>>27);
                }
                data[axes+1024+b] = bits;
            }
            __syncthreads();
        }
    }

    __device__ __forceinline__ void probe(const Position& p, const Plan& plan, Fixture control,
                                          W k, U j, U r, Output* out, Hit* records) const {
        const U lo = r-span, first = lo>>head_shift, last = r>>head_shift;
        const U low = 1u<<((lo>>bit_shift)&31), high = 1u<<((r>>bit_shift)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U b = pass ? first : last;
            const U bits = pass ? low : (high | (first==last ? low : 0u));
            if (!(data[axes+1024+b]&bits)) continue;
            U walked = 0;
            for (U i=head(b); i!=end; i=data[i]&end) {
                if (i>=axes || ++walked>axes) {
                    atomicAdd(&out->errors,1ULL);
                    break;
                }
                const U link = data[i];
                const U stored = (b<<head_shift)|((link>>12)<<drop);
                if (r-stored>span) continue;
                atomicAdd(&out->confirmations,1ULL);
                const bool plant = k==control.k && i<2;
                Big x = plan.values[i];
                if (plant) {
                    x = Big(control.high)<<64 | control.low;
                    if (i==1) x = p.q-x;
                }
                if (confirm(p,x,plan.values[axes+j],plant)) {
                    const auto at = atomicAdd(&out->hits,1ULL);
                    if (at<capacity) records[at] = {k,i,j};
                }
            }
        }
    }
};
static_assert(sizeof(Table<true>)==32596 && sizeof(Table<false>)==32596);

template<bool Packed, bool Shallow>
__global__ void __launch_bounds__(threads,2) screen(
        const W* positions, const Tables* data, Output* out, Hit* records,
        Fixture control, Digits* audit) {
    __shared__ Table<Packed> table;
#ifdef FOURTH_SERIAL
    constexpr U lane = 0;
#else
    const U lane = threadIdx.x;
#endif
    const W k = positions[blockIdx.x];
    const Position p(k);
    const Plan& plan = data->plan;
    const bool sample = k==control.k;
#ifndef FOURTH_SERIAL
    if (!sample) audit = nullptr;
#endif
    for (U i=lane; i<2048; i+=stride)
        table.data[axes+i] = !Packed && i>=1024 ? 0 : end;
    if (!lane) {
        const Big u = inverse128(p.q);
        #pragma unroll
        for (U j=0; j<4; ++j) table.inverse[j] = U(u>>(32*j));
    }
    U* cache = table.data+scratch;
    roots(*data,k,lane,cache);
    __syncthreads();
    seeds<Shallow>(*data,p,k,lane,cache);
    __syncthreads();
    assemble<false>(plan,p,lane,cache);
    const U* part = table.inverse;
    const Big inverse = Big(part[3])<<96 | Big(part[2])<<64 | W(part[1])<<32 | part[0];
    transform<false>(plan,inverse,lane,cache);
    for (U i=lane; i<axes; i+=stride) {
        U t = terminal<false>(cache,plan.terms[i],p,audit ? audit+i : nullptr,out);
        if (sample && i<3) {
            const Big injected = Big(control.high)<<64 | control.low;
            const Big u = inverse*p.one.value();
            t = tag(p.power(injected).value(),U(u),U(u>>32),U(u>>64),U(u>>96));
        }
        table.insert(t,i);
    }
    table.finish(lane,out);
    cache += shift;
    assemble<true>(plan,p,lane,cache);
    transform<true>(plan,inverse,lane,cache);
    for (U j=lane; j<axes; j+=stride) {
        const U t = terminal<true>(cache,plan.terms[axes+j],p,audit ? audit+axes+j : nullptr,out);
        table.probe(p,plan,control,k,j,0u-t,out,records);
    }
}
} // namespace fourth
