// Time two radix choices and both exponent phases in balanced order.
#define GFN_GRID_PAIR
#include "gfn_compact.cu"
#include "packed_schedule.h"
#include "packed_carry.cuh"
#include "packed_lazy_carry.cuh"

bool packed_verify_prefix(const uint32_t*, const uint32_t*);
bool packed_verify_equivalent(const uint32_t*, const uint32_t*, const uint8_t*);

namespace grids {
using transform::U;
using transform::W;
using transform::check;
using transform::fields;
using transform::words;
using tail_trial::require;
using compact::measure;

static_assert(quartet_schedule::witness == 3 && packed_schedule::witness == 3);
static_assert(quartet_radix::D % 3 != 0 && packed_radix::D % 3 != 0);

// Both layouts use the original transforms and differ only at the carry.
struct PackedTwo : tail_trial::Variant<2> {
    void step(unsigned multiplier) {
        lazy::columns<lazy::Shoup,false><<<dim3(512,fields),512>>>(work,input,table);
        tail_trial::middle<2><<<dim3(1024,fields),256>>>(work,table);
        lazy::columns<lazy::Shoup,true><<<dim3(512,fields),512>>>(work,work,table);
        packed_carry_lazy(work,input,parity,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};

struct PackedWide : transform::Engine<true> {
    void step(unsigned multiplier) {
        transform::columns<false,true><<<dim3(512,fields),512>>>(work,input,table);
        transform::middle<true><<<dim3(1024,fields),256>>>(work,table);
        transform::columns<true,true><<<dim3(512,fields),512>>>(work,work,table);
        constexpr unsigned threads = packed_carry::threads;
        constexpr unsigned blocks = (transform::size+threads-3)/(threads-2);
        if (multiplier == 1)
            packed_carry::carry<1024><<<blocks,threads>>>(work,input);
        else if (multiplier == 3)
            packed_carry::carry<3072><<<blocks,threads>>>(work,input);
        else
            throw std::invalid_argument("invalid packed multiplier");
        check(cudaGetLastError());
    }
};

template<bool Packed>
struct Phase {
    std::conditional_t<Packed,PackedTwo,tail_trial::Variant<2>> two;
    std::conditional_t<Packed,PackedWide,transform::Engine<true>> wide;

    void copy_from(const Phase& other) {
        check(cudaMemcpy(two.input,other.two.input,words*sizeof(U),cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(two.parity,other.two.parity,transform::size,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(wide.input,other.wide.input,words*sizeof(U),cudaMemcpyDeviceToDevice));
    }

    void advance(W bits, int count) {
        compact::apply_bits(two,bits,count);
        compact::apply_bits(wide,bits,count);
    }
};

// Share host scratch only after each complete synchronous readback.
struct Verifier {
    tail_trial::Image sample;
    std::vector<U> reference = std::vector<U>(words);

    template<bool Packed>
    void match(Phase<Packed>& state) {
        sample.read(state.two);
        state.wide.read(reference);
        const auto equivalent = Packed ? packed_verify_equivalent : verify_equivalent;
        require(equivalent(reference.data(),sample.residues.data(),sample.parity.data()),
                "two-term and wide states disagree");
    }

    template<bool Packed, class Prefix>
    void start(Phase<Packed>& mixed, Phase<Packed>& plain, const Prefix& prefix) {
        mixed.wide.seed();
        match(mixed);
        require(sample.parity[0] == 1,"incorrect seed parity");
        for (int f=0; f<fields; ++f)
            require(sample.residues[f*transform::size] == 3,"incorrect witness");
        mixed.advance(prefix.first >> 1,27);
        match(mixed);
        const auto before = reference;
        mixed.advance(prefix.first,1);
        match(mixed);
        const auto verify = Packed ? packed_verify_prefix : verify_prefix;
        require(verify(before.data(),reference.data()),"prefix mismatch");
        plain.copy_from(mixed);
        const auto expected = sample;
        match(plain);
        require(sample.matches(expected),"phase copy mismatch");
        const auto equivalent = Packed ? packed_verify_equivalent : verify_equivalent;
        sample.residues[0] ^= 1;
        require(!equivalent(reference.data(),sample.residues.data(),sample.parity.data()),
                "undetected changed field");
        sample.residues[0] ^= 1;
        sample.parity[0] ^= 1;
        require(!equivalent(reference.data(),sample.residues.data(),sample.parity.data()),
                "undetected changed parity");
        sample.parity[0] ^= 1;
        std::printf("START %d %08X GMP 0 27 28 COPY FIELD PARITY\n",int(Packed),prefix.first);
    }
};

void run() {
    Phase<false> cm, cp;
    Phase<true> pm, pp;
    Verifier verifier;
    verifier.start(cm,cp,quartet_schedule::prefix);
    verifier.start(pm,pp,packed_schedule::prefix);
    constexpr int orders[4][4] = {{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
    for (int i=0; i<8; ++i) {
        const W clipped = compact::pattern(i,quartet_schedule::prefix);
        const W packed = compact::pattern(i,packed_schedule::prefix);
        const double controls[] = {measure(cm.wide,clipped),measure(cp.wide,0),
                                   measure(pm.wide,packed),measure(pp.wide,0)};
        double times[4] = {};
        int order = 0;
        for (int j=0; j<4; ++j) {
            const int position = (i/4 ^ COMPACT_REVERSE) ? 3-j : j;
            const int mode = orders[i%4][position];
            order = order*10+mode;
            switch (mode) {
            case 0: times[mode] = measure(cm.two,clipped); break;
            case 1: times[mode] = measure(cp.two,0); break;
            case 2: times[mode] = measure(pm.two,packed); break;
            case 3: times[mode] = measure(pp.two,0); break;
            }
        }
        verifier.match(cm);
        verifier.match(cp);
        verifier.match(pm);
        verifier.match(pp);
        std::printf("MATCH %d %04d %012llX %012llX",28+compact::block_bits*(i+1),order,
                    (unsigned long long)clipped,(unsigned long long)packed);
        for (double t : times) std::printf(" %.7f",t);
        for (double t : controls) std::printf(" %.7f",t);
        std::puts("");
    }
}
} // namespace grids

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u %u W 3\n",device.name,device.major,device.minor,
                quartet_radix::D,packed_radix::D);
    grids::run();
    std::puts("PASS GRID PAIR");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
