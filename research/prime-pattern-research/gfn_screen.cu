// Fixed eligibility calibration for the two generalized Fermat bases.
// The 8192-position split strike table and compaction follow quartet_tf.cu.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <vector>

#include "gfn_screen.cuh"

namespace {
using namespace gfn_screen;
using Clock = std::chrono::steady_clock;
using Print = unsigned long long;
constexpr U width = 8192;
constexpr U limit = 8192;
constexpr U batch = 32768;
constexpr U capacity = 32;

struct Fixture {
    W k;
    W low;
    U high;
};

// Each synthetic root B satisfies B^(2^22) = -1 modulo 1+2^23*k.
constexpr Fixture positives[] = {
    {549755813795ULL,   0x35926671636cbcb2ULL, 0},
    {2199023255481ULL,  0xdfc2a6185cbbb477ULL, 0},
    {4398046511085ULL,  0xc9106a2accc2908dULL, 1},
    {17592186044411ULL, 0xf890bb215721aa82ULL, 6},
    {70368744177551ULL, 0x81377a19fda6557fULL, 18},
    {562949953421129ULL,0xf835331376fb87e5ULL, 163}
};

struct Sample {
    Big high, low, minus;
};

struct Hit {
    W k;
    U d;
};

struct Output {
    U count;
    Hit records[capacity];
};

void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

void check(cudaError_t error) {
    if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}

template<class T>
T* allocate(size_t count) {
    T* data;
    check(cudaMalloc(&data,count*sizeof(T)));
    return data;
}

__device__ __forceinline__ U reduce(U x, U p, U inverse) {
    const U z = x-__umulhi(x,inverse)*p;
    return z < p ? z : z-p;
}

__device__ __forceinline__ void report(Output* output, W k, U odd) {
    const U index = atomicAdd(&output->count,1u);
    if (index < capacity) output->records[index] = {k,odd};
}

template<bool Shared>
__global__ void screen(const uint4* rows, U row_count, W start, U odd, U* counts,
                       Output* output, Sample* sample, Fixture control) {
    __shared__ U struck[width/32], used;
    __shared__ unsigned short offsets[width];
    const U lane = threadIdx.x;
    const W first = start+W(blockIdx.x)*width;
    struck[lane] = 0;
    if (lane == 0) used = 0;
    __syncthreads();
    for (U i=lane; i<row_count; i+=256) {
        const uint4 row = rows[i];
        const U low = reduce(U(first),row.x,row.y);
        const U radix32 = 0u-row.y*row.x;
        // first < 2^49 and p < 8192. The sum below fits in 30 bits.
        const U base = reduce(low+U(first>>32)*radix32,row.x,row.y);
        const U origin = reduce(row.z,row.x,row.y);
        U j = row.z+(base > origin ? row.x : 0)-base;
        for (; j<width; j+=row.w) atomicOr(&struck[j>>5],1u<<(j&31));
    }
    __syncthreads();
    U keep = ~struck[lane];
    if (keep) {
        U slot = atomicAdd(&used,__popc(keep));
        while (keep) {
            offsets[slot++] = 32*lane+__ffs(keep)-1;
            keep &= keep-1;
        }
    }
    __syncthreads();
    if (lane == 0) counts[blockIdx.x] = used;
    for (U n=lane; n<used; n+=256) {
        const U j = offsets[n];
        const W k = first+j;
        const Position position(k);
        Big x = position.candidate(odd);
        if (control.k == k) x = position.positive_control((Big(control.high)<<64)|control.low);
        if (x == position.minus) report(output,k,odd);
        if (Shared) {
            const Big y = position.candidate(low_d);
            if (y == position.minus) report(output,k,low_d);
            if (sample) sample[j] = {x,y,position.minus};
        }
    }
}

// Independent host arithmetic uses ordinary residues. At most 73 bits are
// needed after a modular addition. No column product or reciprocal is reused.
Big twice(Big x, Big q) {
    x += x;
    return x >= q ? x-q : x;
}

Big ordinary(Big x, Big q) {
    x %= q;
    for (int i=0; i<22; ++i) {
        Big product = 0;
        for (Big y=x; y; y>>=1) {
            if (y&1) {
                product += x;
                if (product >= q) product -= q;
            }
            x = twice(x,q);
        }
        x = product;
    }
    return x;
}

Big encode(Big x, Big q) {
    for (int i=0; i<75; ++i) x = twice(x,q);
    return x;
}

Big base(U odd, W k, Fixture control) {
    if (odd == high_d && k == control.k) return (Big(control.high)<<64)|control.low;
    return Big(odd)<<53;
}

struct Result {
    W kept = 0;
    std::vector<std::pair<W,U>> hits;
};

struct Scan {
    std::vector<U> primes;
    uint4* rows;
    U row_count;
    U* counts = allocate<U>(batch);
    Output* output = allocate<Output>(1);
    Sample* samples = allocate<Sample>(width);

    Scan() {
        std::vector<uint4> host;
        for (U p=3; p<limit; p+=2) {
            bool prime = true;
            for (U j=3; j*j<=p; j+=2) if (p%j == 0) {
                prime = false;
                break;
            }
            if (!prime) continue;
            primes.push_back(p);
            U power = (1u<<23)%p;
            U inverse = 1;
            for (U e=p-2; e; e>>=1) {
                if (e&1) inverse = inverse*power%p;
                power = power*power%p;
            }
            const U origin = p-inverse;
            require(((W(origin)<<23)+1)%p == 0,"invalid strike");
            const U parts = (width+8*p-1)/(8*p);
            for (U i=0; i<parts; ++i)
                host.push_back(make_uint4(p,UINT32_MAX/p,origin+i*p,parts*p));
        }
        row_count = U(host.size());
        require(primes.size() == 1027 && row_count == 2696,"invalid strike table");
        rows = allocate<uint4>(row_count);
        check(cudaMemcpy(rows,host.data(),row_count*sizeof(uint4),cudaMemcpyHostToDevice));
    }

    template<bool Shared>
    Result run(W start, U blocks, U odd, bool audit=false, Fixture control={}) {
        require(blocks && blocks<=batch && start>=lower && start<=upper-W(blocks)*width,
                "outside wide position range");
        require(odd == high_d || (!Shared && odd == low_d),"wrong odd part");
        require(!audit || (Shared && blocks == 1),"invalid audit width");
        require(!control.k || (audit && start<=control.k && control.k<start+width),
                "position outside control");
        check(cudaMemset(output,0,sizeof(Output)));
        if (audit) check(cudaMemset(samples,255,width*sizeof(Sample)));
        screen<Shared><<<blocks,256>>>(rows,row_count,start,odd,counts,output,
                                      audit ? samples : nullptr,control);
        check(cudaGetLastError());
        Output results;
        std::vector<U> data(blocks);
        check(cudaMemcpy(data.data(),counts,blocks*sizeof(U),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&results,output,sizeof(results),cudaMemcpyDeviceToHost));
        require(results.count <= capacity,"hit overflow");
        Result result;
        for (U count : data) {
            require(count && count<=width,"invalid block count");
            result.kept += count;
        }
        for (U j=0; j<results.count; ++j) {
            const Hit item = results.records[j];
            require(start<=item.k && item.k<start+W(blocks)*width,"invalid hit position");
            require(item.d == odd || (Shared && item.d == low_d),"invalid hit base");
            const Big q = (Big(item.k)<<23)+1;
            require(ordinary(base(item.d,item.k,control),q) == q-1,"invalid hit");
            result.hits.emplace_back(item.k,item.d);
        }
        auto& hits = result.hits;
        std::sort(hits.begin(),hits.end());
        require(std::adjacent_find(hits.begin(),hits.end()) == hits.end(),"duplicate hit");
        return result;
    }

    void audit(W start, Fixture control={}) {
        Result result = run<true>(start,1,high_d,true,control);
        std::vector<Sample> host(width);
        check(cudaMemcpy(host.data(),samples,width*sizeof(Sample),cudaMemcpyDeviceToHost));
        U kept = 0;
        W checksum = 0;
        std::vector<std::pair<W,U>> expected;
        for (U j=0; j<width; ++j) {
            const W k = start+j;
            const Big q = (Big(k)<<23)+1;
            const Sample record = host[j];
            bool keep = true;
            for (U p : primes) if (q%p == 0) {
                keep = false;
                break;
            }
            if (!keep) {
                require(record.high == ~Big(0) && record.low == ~Big(0) &&
                        record.minus == ~Big(0),"unexpected power");
                continue;
            }
            ++kept;
            const Big x = ordinary(base(high_d,k,control),q);
            const Big y = ordinary(base(low_d,k,control),q);
            require(record.high == encode(x,q) && record.low == encode(y,q) &&
                    record.minus == q-encode(1,q),"residue mismatch");
            checksum += W(j+1)*(W(x)+3*W(y)+5*W(x>>64)+7*W(y>>64));
            if (y == q-1) expected.emplace_back(k,low_d);
            if (x == q-1) expected.emplace_back(k,high_d);
        }
        require(kept == result.kept && result.hits == expected,"audit coverage mismatch");
        if (control.k) {
            require(std::count(expected.begin(),expected.end(),std::make_pair(control.k,high_d)) == 1,
                    "missed positive control");
        }
        std::printf("AUDIT %llu %llu %u %016llx\n",Print(start),Print(control.k),kept,Print(checksum));
    }
};

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now()-start).count();
}

// Time each pair of candidates at identical positions, including host work.
// Alternating the order also covers both sides of each power-of-two boundary.
double compare(Scan& scan, U band, W first, U launches, U order) {
    const auto begin = Clock::now();
    double seconds[2] = {};
    W total = 0;
    for (U i=0; i<launches; ++i) {
        const W start = first+W(i)*batch*width;
        Result together, high, low;
        for (U mode : {order, 1u-order}) {
            const auto clock = Clock::now();
            if (mode == 0) {
                high = scan.run<false>(start,batch,high_d);
                low = scan.run<false>(start,batch,low_d);
            } else {
                together = scan.run<true>(start,batch,high_d);
            }
            seconds[mode] += elapsed(clock);
        }
        require(high.kept == low.kept && low.kept == together.kept,"different position counts");
        high.hits.insert(high.hits.end(),low.hits.begin(),low.hits.end());
        std::sort(high.hits.begin(),high.hits.end());
        require(high.hits == together.hits,"different hits");
        for (const auto& item : together.hits)
            std::printf("HIT %llu %u\n",Print(item.first),item.second);
        total += together.kept;
        order ^= 1;
    }
    std::printf("WINDOW %u %llu %llu %llu %.9f %.9f\n",band,Print(first),
                Print(W(launches)*batch*width),Print(total),seconds[0],seconds[1]);
    return elapsed(begin);
}
}  // namespace

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    const auto started = Clock::now();
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    Scan scan;
    for (U b=62; b<=72; ++b) {
        scan.audit(W(1)<<(b-24));
        scan.audit((W(1)<<(b-23))-width);
    }
    for (Fixture control : positives) scan.audit(control.k & ~W(width-1),control);
    const auto warm = scan.run<false>(lower,1,high_d);
    require(warm.kept == 1025,"first band count mismatch");
    std::printf("SETUP %.9f\n",elapsed(started));
    double estimate67 = 0;
    for (U b=62; b<=72; ++b) {
        const W lo = W(1)<<(b-24), hi = lo*2;
        double first = compare(scan,b,lo,1,b%2);
        double last = compare(scan,b,hi-W(batch)*width,1,1-b%2);
        if (b == 67) estimate67 = 32*std::max(first,last);
    }
    if (elapsed(started)+1.25*estimate67 < 74) {
        compare(scan,67,3*(W(1)<<42),32,1);
    } else {
        std::puts("LONG OMITTED");
    }
    std::printf("WALL %.9f\n",elapsed(started));
    std::puts("PASS SCREEN");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
