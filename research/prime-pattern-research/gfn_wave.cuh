// Included in the progression trial after the ordinary join and its host helpers.
#include "gfn_wave_plan.h"

struct WaveTables {
    grouped::Plan plan;
    uint16_t values[283076];
};

WaveTables* upload_wave() {
    static_assert(sizeof(grouped::Plan) == sizeof(wave_words));
    std::vector<WaveTables> host(1);
    auto& data = host.front();
    std::memcpy(&data.plan,wave_words,sizeof(wave_words));
    // Rebuild the small modular tables on the host to keep the source payload small.
    U count = 0;
    for (const auto& group : data.plan.groups) {
        for (U j=0; j<group.count; ++j) {
            const auto& f = group.factors[j];
            const U p = f.prime;
            require(f.offset == count && p <= 2017 && f.cofactor*p == group.product,
                    "invalid group metadata");
            std::vector<U> inv(p);
            inv[1] = 1;
            for (U r=2; r<p; ++r) inv[r] = p-(p/r)*inv[p%r]%p;
            const U negative = p-U(grouped::radix%p);
            for (U residue=0; residue<p; ++residue) {
                const U q = ((W(residue)<<24)+1)%p;
                const U index = q*(f.cofactor%p)%p;
                require(count < 283076,"table overflow");
                data.values[count++] = negative*inv[index]%p;
            }
        }
    }
    W hash = 0;
    for (uint16_t t : data.values) hash = fold(hash,t);
    require(count == 283076 && hash == wave_table_hash,"inverse table mismatch");
    auto* device = allocate<WaveTables>(1);
    check(cudaMemcpy(device,&data,sizeof(data),cudaMemcpyHostToDevice));
    return device;
}

// The first high-band input may exceed q. Its square is below qR.
// Each subsequent raw reduction is below 2q, so normalize only on exit.
__device__ __forceinline__ Digits ladder(const Position& p, Digits z, U steps) {
    #pragma unroll 1
    for (U i=0; i<steps; ++i) z = inverse_gate::square(z,p.modulus,0);
    const Big value = z.value();
    return Digits(value >= p.q ? value-p.q : value);
}

template<bool Shallow>
__device__ __forceinline__ Digits inverse_start(
        const Position& p, W k, const grouped::Group& group, const uint16_t* values) {
    const U product = group.product;
    U t = 0;
    #pragma unroll
    for (U j=0; j<3; ++j) {
        if (j<group.count) {
            const auto& f = group.factors[j];
            t += f.cofactor*values[f.offset+k%f.prime];
        }
    }
    if (t >= product) t -= product;
    if (t >= product) t -= product;
    U inverse = product;
    #pragma unroll
    for (U j=0; j<4; ++j) inverse *= 2-product*inverse;
    Big numerator = grouped::radix+p.q*t;
    const U low = U(numerator)*inverse;
    numerator = (numerator-W(low)*product) >> 32;
    const U middle = U(numerator)*inverse;
    const U high = U((numerator-W(middle)*product) >> 32)*inverse;
    Big value = (Big(high) << 64) | (W(middle) << 32) | low;
    if constexpr (Shallow) {
        // Only the two real transfer bands, where the high-band bound fails.
        // A bitwise remainder keeps this path independent of device 128-bit division.
        W reduced = 0;
        for (int shift=86; shift>=0; --shift) {
            reduced = 2*reduced+(U(value >> shift)&1);
            if (reduced >= W(p.q)) reduced -= W(p.q);
        }
        value = reduced;
    }
    return Digits(value);
}

template<bool Shallow>
__device__ __forceinline__ void seed_wave(
        const Position& p, W k, const WaveTables& data, Digits* cache) {
    const U lane = threadIdx.x;
    if (lane >= 391) return;
    Digits input;
    U slot, steps;
    if (lane < 255) {
        const U prime = data.plan.left.code[lane+1];
        const W fourth = W(prime)*prime*prime*prime;
        const Big start = prime == 2 ? Big(1) << 64 : Big(fourth)*fourth;
        input = p.multiply(Digits(start),p.scale);
        slot = grouped::forward+1+lane;
        steps = prime == 2 ? 17 : 20;
    } else if (lane == 255) {
        input = Digits(Big(1) << 23);
        slot = grouped::half;
        steps = 17;
    } else {
        input = inverse_start<Shallow>(p,k,data.plan.groups[lane-256],data.values);
        slot = grouped::inverse+lane-256;
        steps = 23;
    }
    cache[slot] = ladder(p,input,steps);
}

template<bool Left>
__device__ __forceinline__ void assemble_wave(
        const Position& p, const Axis& axis, Digits* cache) {
    U first = axis.seeds+1;
    for (U stop : axis.ends) {
        __syncthreads();
        for (U i=first+threadIdx.x; i<stop; i+=threads)
            cache[Left ? i-axis.seeds : i] = p.assemble(axis.code[i],cache);
        first = stop;
    }
    __syncthreads();
}

__device__ __forceinline__ void expand_wave(
        const Position& p, const grouped::Plan& plan, Digits* cache) {
    const U lane = threadIdx.x;
    // The insertion phase has finished reading the lower 600 slots.
    if (lane < 168) {
        const auto& group = plan.groups[lane/2];
        const U left = group.factors[lane%2 ? 0 : 2].left;
        cache[386+lane] = p.multiply(cache[grouped::inverse+lane/2],cache[left]);
    } else if (lane == 168) {
        cache[grouped::scale16] = ladder(p,cache[grouped::half],2);
    }
    __syncthreads();
    if (lane < 252) {
        const U index = lane/3;
        const U child = lane%3;
        const auto& group = plan.groups[index];
        const U other = group.factors[child == 1 ? 0 : 1].left;
        cache[group.factors[child].right] =
            p.multiply(cache[386+2*index+(child == 2)],cache[other]);
    } else if (lane < 254) {
        const auto& pair = plan.groups[84];
        cache[pair.factors[lane-252].right] =
            p.multiply(cache[grouped::inverse+84],cache[pair.factors[253-lane].left]);
    } else if (lane < 304) {
        const U index = 85+(lane-254);
        cache[plan.groups[index].factors[0].right] = cache[grouped::inverse+index];
    } else if (lane == 304) {
        cache[plan.two] = cache[grouped::half];
    }
    __syncthreads();
    if (lane < 80) {
        const auto& mark = plan.marks[lane];
        cache[mark.output] = p.multiply(cache[mark.input],cache[grouped::scale16]);
    }
    // assemble_wave begins with a barrier before any use or slot reuse.
}

template<bool Shallow>
__global__ void __launch_bounds__(threads,2) wave_join(
        const W* positions, const WaveTables* data, const U* parameters,
        Output* out, Hit* records, Fixture control, Digits* audit) {
    __shared__ Workspace table;
    const U lane = threadIdx.x;
    const W k = positions[blockIdx.x];
    const Position p(k);
    const Index index(k,parameters);
    const bool sample = k == control.k;
    const auto& plan = data->plan;
    for (U i=lane; i<buckets; i+=threads) table.heads[i] = end;
    seed_wave<Shallow>(p,k,*data,table.cache);
    assemble_wave<true>(p,plan.left,table.cache);
    for (U i=lane; i<axes; i+=threads) {
        const Digits key = p.assemble(plan.left.output[i],table.cache);
        if (sample) audit[i] = key;
        U tag = index.tag(key);
        if (sample && i<3) {
            const Big injected = (Big(control.high)<<64) | control.low;
            tag = index.tag(p.power(injected));
        }
        const U previous = atomicExch(&table.heads[tag&(buckets-1)],i);
        table.links[i] = ((tag >> 11) << 12) | previous;
    }
    __syncthreads();
    expand_wave(p,plan,table.cache);
    assemble_wave<false>(p,plan.right,table.cache);
    for (U j=lane; j<axes; j+=threads) {
        const Digits inverse = p.assemble(plan.right.output[j],table.cache);
        const Digits key(p.q-inverse.value());
        if (sample) audit[axes+j] = key;
        const U tag = index.tag(key);
        U i = table.heads[tag&(buckets-1)];
        U walked = 0;
        while (i != end) {
            if (i>=axes || ++walked>axes) {
                atomicAdd(&out->errors,1ULL);
                break;
            }
            const U link = table.links[i];
            if (link >> 12 == tag >> 11) {
                atomicAdd(&out->confirmations,1ULL);
                Big x = plan.left.value[i];
                if (sample && i<2) {
                    x = (Big(control.high)<<64) | control.low;
                    if (i==1) x = p.q-x;
                }
                if (confirm(p,x,plan.right.value[j],sample && i<2)) {
                    const auto at = atomicAdd(&out->hits,1ULL);
                    if (at<capacity) records[at] = {k,i,j};
                }
            }
            i = link&end;
        }
    }
}
