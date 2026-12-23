// One passing t per block, q = 1 + 2^23 t. The included arithmetic uses k = 2t.
// The preflight supplies the archived Position, inverse_gate, tag and confirm.
namespace square_wave {
using namespace progression;
constexpr U rows = 2675, cols = 2600, heads = 1024, end = 4095;
constexpr U slots = 984, powers = 247, transforms = 303;
constexpr U final_count = 470+transforms, cap = 1u << 19;

struct Plan {
    U seeds[powers][4], stops[7], steps[476];
    U finish[final_count], terms[rows+cols];
    U products, multiplier, column[cols], x[rows][4], y[cols], owner[rows][94];
};

struct Hit { W t; U row, col; };
struct Result { unsigned long long hits, checks, errors; };

struct Table {
    Digits cache[slots];
    U high[transforms], inverse[4], head[heads], bitmap[heads], link[rows];

    __device__ void insert(U i, U t) {
        const U h = t>>22;
        atomicOr(bitmap+h, 1u<<((t>>17)&31));
        const U prior = atomicExch(head+h, i);
        link[i] = ((t>>2)<<12) | prior;
    }

    __device__ U key(U code, const Position& p, Digits* audit) const {
        const Digits raw = cache[code&1023], low = cache[(code>>10)&1023];
        const U top = high[code>>20];
        if (audit) {
            const Big a = Big(raw.c)<<64 | W(raw.b)<<32 | raw.a;
            const Big u = Big(top)<<96 | Big(low.c)<<64 | W(low.b)<<32 | low.a;
            *audit = p.multiply(Digits(a),Digits(u*p.q));
        }
        return tag(raw.a,raw.b,raw.c,low.a,low.b,low.c,top);
    }

    __device__ void probe(const Plan& plan, const Position& p, U j, U r,
                          Result* out, Hit* records) const {
        const U lo = r-12, first = lo>>22, last = r>>22;
        const U left = 1u<<((lo>>17)&31), right = 1u<<((r>>17)&31);
        for (U pass=0; pass<=U(first!=last); ++pass) {
            const U h = pass ? first : last;
            const U bits = pass ? left : right | (first==last ? left : 0u);
            if (!(bitmap[h]&bits)) continue;
            U visited = 0;
            for (U i=head[h]; i!=end; i=link[i]&end) {
                if (i>=rows || ++visited>rows) {
                    atomicAdd(&out->errors,1ULL);
                    return;
                }
                const U saved = (h<<22) | ((link[i]>>12)<<2);
                if (r-saved>12) continue;
                const U col = plan.column[j];
                if (!(plan.owner[i][col/32] & (1u<<(col%32)))) continue;
                atomicAdd(&out->checks,1ULL);
                const U* v = plan.x[i];
                const Big x = Big(v[3])<<96 | Big(v[2])<<64 | W(v[1])<<32 | v[0];
                if (confirm(p,x,Big(plan.y[j])*plan.multiplier)) {
                    const auto at = atomicAdd(&out->hits,1ULL);
                    if (at<cap) records[at] = {W(p.q>>23),i,col};
                    else atomicAdd(&out->errors,1ULL);
                }
            }
        }
    }
};
static_assert(sizeof(Table)==31928);

template<U Threads>
__global__ void __launch_bounds__(Threads,2) screen(
        const W* positions, const Plan* data, Result* out, Hit* records, Digits* audit) {
    __shared__ Table table;
#ifdef SQUARE_SERIAL
    constexpr U lane = 0, stride = 1;
#else
    const U lane = threadIdx.x;
    constexpr U stride = Threads;
#endif
    const Plan& plan = *data;
    const U block = blockIdx.x;
    const Position p(2*positions[block]);
    for (U i=lane; i<heads; i+=stride) {
        table.head[i] = end;
        table.bitmap[i] = 0;
    }
    if (!lane) {
        const Big inverse = inverse128(p.q);
        #pragma unroll
        for (U j=0; j<4; ++j) table.inverse[j] = U(inverse>>(32*j));
    }
    for (U i=lane; i<powers; i+=stride) {
        const U* v = plan.seeds[i];
        Digits z;
        z.a = v[0]; z.b = v[1]; z.c = v[2];
        z = p.multiply(z,p.scale);
        const U code = v[3], start = (code>>10)&31, stop = code>>15;
        #pragma unroll 1
        for (U n=1; n<=stop; ++n) {
            z = inverse_gate::square(z,p.modulus,0);
            if (n>=start) {
                const Big a = z.value();
                table.cache[(code&1023)+n-start] = Digits(a>=p.q ? a-p.q : a);
            }
        }
    }
    __syncthreads();
    U first = 0;
    #pragma unroll
    for (U level=0; level<7; ++level) {
        const U stop = plan.stops[level];
        for (U i=first+lane; i<stop; i+=stride) {
            const U op = plan.steps[i];
            table.cache[op>>20] = p.multiply(table.cache[op&1023],table.cache[(op>>10)&1023]);
        }
        __syncthreads();
        first = stop;
    }

    // All products share a single multiply. The last 57 transforms begin
    // at rank 448. Disjoint destinations protect every concurrent source.
    const U* inv = table.inverse;
    const Big inverse = Big(inv[3])<<96 | Big(inv[2])<<64 | W(inv[1])<<32 | inv[0];
    for (U i=lane; i<final_count; i+=stride) {
        const U op = plan.finish[i];
        Digits z = table.cache[op&1023];
        if (i<plan.products) z = p.multiply(z,table.cache[(op>>10)&1023]);
        Big x = z.value();
        if (i<246 || (i>=448 && i<505)) {
            x *= inverse;
            table.high[i<246 ? i : 246+i-448] = U(x>>96);
        }
        Digits packed;
        packed.a = U(x); packed.b = U(x>>32); packed.c = U(x>>64);
        table.cache[op>>20] = packed;
    }
    __syncthreads();
    if (audit) audit += W(block)*(rows+cols);
    for (U i=lane; i<rows; i+=stride)
        table.insert(i,table.key(plan.terms[i],p,audit ? audit+i : nullptr));
    __syncthreads();
    for (U j=lane; j<cols; j+=stride) {
        const U t = table.key(plan.terms[rows+j],p,audit ? audit+rows+j : nullptr);
        table.probe(plan,p,j,0u-t,out,records);
    }
}
} // namespace square_wave
