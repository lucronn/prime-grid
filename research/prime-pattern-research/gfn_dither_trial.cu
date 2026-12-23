// Compare three representations of the same packed GFN exponent trajectory.
#define QUARTET_LAZY
#define main archived_quartet_main
#include "quartet_bench.cu"
#undef main
#define GFN_EMBED_ENGINES
#include "gfn_tail.cu"
#include "gfn_dither_transform.cuh"
#include "gfn_dither_carry.cuh"
#include "gfn_dither_refresh.cuh"
#include <chrono>
#include <random>

bool dither_equivalent(const uint32_t*,const uint8_t*,const uint32_t*,const uint8_t*);

namespace dither_trial {
using transform::U;
using transform::W;
using transform::check;
using tail_trial::require;
using quartet_schedule::prefix;
constexpr int size = dither_transform::size;
constexpr size_t bytes = dither_transform::words*sizeof(U);
constexpr int steps = 48;
static_assert(quartet_schedule::witness == 3 && PACKED_D == quartet_radix::D);
static_assert(size == dither_carry::size && size == dither_refresh::size);

template<class T>
T* allocate(size_t count) {
    T* ptr;
    check(cudaMalloc(&ptr,count*sizeof(T)));
    return ptr;
}

template<class F>
double elapsed(F work, int count) {
    cudaEvent_t begin, end;
    check(cudaEventCreate(&begin));
    check(cudaEventCreate(&end));
    check(cudaEventRecord(begin));
    work();
    check(cudaGetLastError());
    check(cudaEventRecord(end));
    check(cudaEventSynchronize(end));
    float ms;
    check(cudaEventElapsedTime(&ms,begin,end));
    check(cudaEventDestroy(begin));
    check(cudaEventDestroy(end));
    return ms/count;
}

struct Tables {
    uint2* roots = allocate<uint2>(dither_transform::words/2);
    uint16_t* draws = allocate<uint16_t>(size);
    std::vector<uint16_t> host = std::vector<uint16_t>(size);
    std::mt19937 rng{2026122107u};

    Tables() {
        const auto table = dither_transform::roots();
        check(cudaMemcpy(roots,table.data(),table.size()*sizeof(uint2),cudaMemcpyHostToDevice));
    }

    // Deterministic fixtures for replay. Count generation and upload on the host.
    double fill() {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        for (auto& value : host) value = uint16_t(rng());
        check(cudaMemcpy(draws,host.data(),size*sizeof(uint16_t),cudaMemcpyHostToDevice));
        // A synchronous pageable copy may return before the DMA finishes.
        check(cudaDeviceSynchronize());
        return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
    }
};

template<bool Paired>
struct Engine {
    Tables& tables;
    U* input = allocate<U>(dither_transform::words);
    U* work = allocate<U>(dither_transform::words);
    uint8_t* parity = allocate<uint8_t>(size);
    uint8_t* next = allocate<uint8_t>(size);

    explicit Engine(Tables& shared) : tables(shared) {}

    void seed() {
        check(cudaMemset(input,0,bytes));
        check(cudaMemset(parity,0,size));
        check(cudaMemset(parity,1,1));
        for (int j=0; j<dither_transform::fields; ++j) {
            const U q = dither_transform::primes[j];
            const W inv = transform::power((W(1)<<32)%q,q-2,q);
            const U initial = U((3*inv%q)*inv%q);
            check(cudaMemcpy(input+j*size,&initial,sizeof(U),cudaMemcpyHostToDevice));
        }
    }

    template<bool Other>
    void copy(const Engine<Other>& source) {
        check(cudaMemcpy(input,source.input,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(parity,source.parity,size,cudaMemcpyDeviceToDevice));
    }

    void step(U multiplier) {
        dither_transform::square(input,work,tables.roots);
        dither_carry::launch<Paired>(work,parity,tables.draws,input,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }

    // Replay the final carry from the same inverse and preceding parity.
    // The original timed endpoint is checked before the diagnostic runs.
    double replay(U multiplier) {
        return elapsed([&] {
            for (int i=0; i<8; ++i)
                dither_carry::launch<Paired>(work,next,tables.draws,input,parity,multiplier);
        },8);
    }
};

struct Phase {
    transform::Engine<true> wide;
    tail_trial::Variant<2> six;
    Engine<false> dense;
    Engine<true> paired;

    explicit Phase(Tables& tables) : dense(tables), paired(tables) {}

    void advance(W bits, int count) {
        tail_trial::advance(wide,bits,count);
        tail_trial::advance(six,bits,count);
        tail_trial::advance(dense,bits,count);
        tail_trial::advance(paired,bits,count);
    }

    void copy(const Phase& from) {
        check(cudaMemcpy(wide.input,from.wide.input,transform::words*sizeof(U),cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(six.input,from.six.input,transform::words*sizeof(U),cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(six.parity,from.six.parity,transform::size,cudaMemcpyDeviceToDevice));
        dense.copy(from.dense);
        paired.copy(from.paired);
    }
};

struct Image {
    std::vector<U> words = std::vector<U>(dither_transform::words);
    std::vector<uint8_t> parity = std::vector<uint8_t>(size);

    template<bool Paired>
    void read(const Engine<Paired>& e) {
        check(cudaMemcpy(words.data(),e.input,bytes,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(parity.data(),e.parity,size,cudaMemcpyDeviceToHost));
    }
};

struct Audit {
    Image actual, second;
    tail_trial::Image reference;
    std::vector<U> wide = std::vector<U>(transform::words);

    bool equivalent() const {
        return dither_equivalent(reference.residues.data(),reference.parity.data(),
                                 actual.words.data(),actual.parity.data());
    }

    void compare(Phase& phase) {
        phase.wide.read(wide);
        reference.read(phase.six);
        require(verify_equivalent(wide.data(),reference.residues.data(),reference.parity.data()),
                "six-field mismatch");
        actual.read(phase.dense);
        second.read(phase.paired);
        require(actual.words == second.words && actual.parity == second.parity,
                "paired carry mismatch");
        require(equivalent(),"eleven-field mismatch");
    }

    double refresh(Phase& phase) {
        auto& engine = phase.dense;
        const double ms = elapsed([&] {
            dither_refresh::launch(engine.input,engine.parity,engine.tables.draws,
                                    engine.work,engine.next);
        },1);
        std::swap(engine.input,engine.work);
        std::swap(engine.parity,engine.next);
        actual.read(engine);
        require(equivalent(),"refresh changed the residue");
        phase.paired.copy(engine);
        return ms;
    }

    void validate(Phase& phase) {
        phase.wide.seed();
        phase.dense.seed();
        phase.paired.seed();
        compare(phase);
        phase.dense.tables.fill();
        refresh(phase);
        phase.advance(prefix.first>>1,27);
        compare(phase);
        const auto before = wide;
        phase.advance(prefix.first,1);
        compare(phase);
        require(verify_prefix(before.data(),wide.data()),"GMP prefix mismatch");
        actual.words.back() ^= 1;
        require(!equivalent(),"undetected field damage");
        actual.words.back() ^= 1;
        actual.parity[0] ^= 1;
        require(!equivalent(),"undetected parity damage");
        actual.parity[0] ^= 1;
        const auto multiplier = quartet_schedule::multiplier;
        const double dense = phase.dense.replay(multiplier);
        const double paired = phase.paired.replay(multiplier);
        compare(phase);
        std::printf("START %08X GMP 0 27 28 FIELD PARITY CARRY %u %.7f %.7f\n",
                    prefix.first,multiplier,dense,paired);
    }
};

W pattern(int block) {
    W value = 0;
    for (int j=3*block; j<3*block+3; ++j)
        value = (value<<16)+((prefix.blocks[j/4]>>(48-16*(j%4)))&65535u);
    return value;
}

template<class E>
double price(E& engine, W word) {
    return elapsed([&] { tail_trial::advance(engine,word,steps); },steps);
}

template<bool Paired, int A>
void profile() {
    const auto kernel = dither_carry::carry<Paired,A>;
    cudaFuncAttributes attr{};
    check(cudaFuncGetAttributes(&attr,kernel));
    int occupancy = 0;
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
        &occupancy,kernel,dither_carry::threads,0));
    std::printf("KERNEL %d %d %d %zu %zu %d\n",int(Paired),A,attr.numRegs,
                attr.localSizeBytes,attr.sharedSizeBytes,occupancy);
}

void run() {
    Tables tables;
    Phase mixed(tables), plain(tables);
    Audit audit;
    audit.validate(mixed);
    plain.copy(mixed);
    audit.compare(plain);
    constexpr int order[4][4] = {{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
    for (int block=0; block<8; ++block) {
        for (int j=0; j<2; ++j) {
            const int suffix = j^(block&1)^DITHER_REVERSE;
            auto& phase = suffix ? plain : mixed;
            // Restore the appropriate protected six-field sample before reuse.
            audit.reference.read(phase.six);
            const double draw = tables.fill();
            const double refresh = audit.refresh(phase);
            const W word = suffix ? 0 : pattern(block);
            double ms[4] = {};
            int sequence = 0;
            for (int k=0; k<4; ++k) {
                const bool reverse = (block>=4)^suffix^DITHER_REVERSE;
                const int arm = order[block%4][reverse ? 3-k : k];
                sequence = sequence*10+arm;
                switch (arm) {
                case 0: ms[arm] = price(phase.six,word); break;
                case 1: ms[arm] = price(phase.dense,word); break;
                case 2: ms[arm] = price(phase.paired,word); break;
                case 3: ms[arm] = price(phase.wide,word); break;
                }
            }
            audit.compare(phase);
            std::printf("MATCH %d %d %04d %012llX %.7f %.7f",block,suffix,sequence,
                        (unsigned long long)word,draw,refresh);
            for (double value : ms) std::printf(" %.7f",value);
            std::puts("");
        }
    }
}
} // namespace dither_trial

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W 3\n",device.name,device.major,device.minor,quartet_radix::D);
    dither_trial::profile<false,1>();
    dither_trial::profile<false,3>();
    dither_trial::profile<true,1>();
    dither_trial::profile<true,3>();
    dither_trial::run();
    std::puts("PASS DITHER");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
