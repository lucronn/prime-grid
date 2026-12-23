// Compare short and complete parity intervals from one frozen redraw per pair.
#include "gfn_discovery_match.h"
#include "gfn_discovery_match_prepare.cuh"
#include "gfn_discovery_ordinary_check.cuh"
#include "gfn_discovery_continuous_boundary.cuh"

#include <chrono>
#include <memory>

namespace {
using publication::elapsed;
constexpr int rounds = 6;
constexpr int warm = 28;
constexpr int mixed = 1584;
constexpr int plain = 1537;
constexpr int counts[] = {mixed, plain};
constexpr int wraps[] = {0, 1, 1, 0, 0, 1};
static_assert(mixed == 48*33 && plain == 47*32+33);
static_assert(sizeof(exponent_bits) >= warm+mixed+2);
static_assert(boundary::plans[1].d == 538 && ref::multiplier == 538);

struct Snapshot {
    U* image = allocate<U>(words);
    uint8_t* bits = allocate<uint8_t>(length);

    void save(const U* input, const uint8_t* parity) {
        check(cudaMemcpy(image,input,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(bits,parity,length,cudaMemcpyDeviceToDevice));
    }

    void match(const U* input, const uint8_t* parity) const {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare<<<words/256,256>>>(image,input,input,bits,parity,parity,alarm);
        check(cudaGetLastError());
        U mismatch = ~0u;
        check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        require(!mismatch,"paired signed image or parity mismatch");
    }

    ~Snapshot() {
        cudaFree(image);
        cudaFree(bits);
    }
};

struct Experiment {
    publication::Trial state;
    U* ordinary[3] = {};
    U factors[2][mixed] = {};
    int triples[2] = {};
    Snapshot endpoints[rounds][2];
    Snapshot cold[rounds][2][2];
    int completed = 0;
    int measured = 0;
    bool active = false;

    ~Experiment() {
        for (auto* image : ordinary) if (image) cudaFree(image);
    }

    // Fork the ordinary trajectory from the literal-3 warmup. Never feed it
    // a compact image, a compact carry, or the timed multiplier array.
    void references() {
        constexpr size_t size = 12*length*sizeof(U);
        ordinary_ntt::init();
        auto* scratch = allocate<ordinary_carry::I>(ordinary_carry::stride*length);
        for (auto& image : ordinary) image = allocate<U>(12*length);
        check(cudaMemset(ordinary[0],0,size));
        const U three = 3;
        for (int j=0; j<12; ++j)
            check(cudaMemcpy(ordinary[0]+j*length,&three,sizeof(U),cudaMemcpyHostToDevice));
        const double warm_ms = elapsed([&] {
            ordinary_check::advance(ordinary[0],scratch,1,warm,true);
        });
        std::printf("REFERENCE 0 %d %.6f\n",warm,warm_ms);
        for (int phase=0; phase<2; ++phase) {
            auto* output = ordinary[phase+1];
            check(cudaMemcpy(output,ordinary[0],size,cudaMemcpyDeviceToDevice));
            const double ms = elapsed([&] {
                ordinary_check::advance(output,scratch,1+warm,counts[phase],phase==0);
            });
            std::printf("REFERENCE %d %d %.6f\n",phase+1,warm+counts[phase],ms);
        }
        check(cudaFree(scratch));
        ordinary_ntt::release();
    }
};

std::unique_ptr<Experiment> trial;
} // namespace

namespace cadence {
double clock_ms() {
    const auto now = std::chrono::steady_clock::now();
    static const auto origin = now;
    return std::chrono::duration<double,std::milli>(now-origin).count();
}

void prepare() {
    require(!trial,"cadence already prepared");
    prepare_warm();
    trial = std::make_unique<Experiment>();
    const auto& plan = boundary::plans[1];
    check(cudaMemcpyToSymbol(publication::active,&plan,sizeof(plan)));
    for (int phase=0; phase<2; ++phase) {
        for (int i=0; i<counts[phase]; ++i) {
            const char bit = phase ? '0' : exponent_bits[1+warm+i];
            require(bit=='0' || bit=='1',"invalid exponent character");
            trial->factors[phase][i] = bit=='1' ? 3 : 1;
            trial->triples[phase] += bit=='1';
        }
    }
    require(trial->triples[0]==799 && trial->triples[1]==0,"incorrect cadence exponent");
    trial->references();
}

void begin(int round, int phase) {
    require(trial && !trial->active && trial->completed < 2*rounds &&
            round==trial->completed/2 && phase==trial->completed%2,"unexpected cadence group");
    auto& state = trial->state;
    const int wrap = wraps[round]^phase;
    check(cudaMemcpy(state.image,start[wrap],bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(state.bits,start_bits[wrap],length,cudaMemcpyDeviceToDevice));
    const double entry = elapsed([&] { state.publish_checked(); });
    const double generation = elapsed([&] { publication::generate(state.table); });
    const double redraw = elapsed([&] { state.refresh_checked(); });
    std::printf("BEGIN %d %d %d %.6f %.6f %.6f\n",round,phase,wrap,entry,generation,redraw);
    trial->measured = 0;
    trial->active = true;
}

void measure(int round, int phase, char arm) {
    require(trial && trial->active && round==trial->completed/2 &&
            phase==trial->completed%2,"unexpected parity interval");
    const bool fused = ((round+phase+trial->measured)&1)==0;
    require(arm==(fused ? 'F' : 'S'),"incorrect parity execution order");

    // Both paths operate on the same working addresses. The common fresh
    // image and host midpoint vector are read-only until both have finished.
    auto& state = trial->state;
    check(cudaMemcpy(state.image,state.fresh,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(state.bits,state.freshBits,length,cudaMemcpyDeviceToDevice));
    check(cudaMemset(arms[1].next,255,length));
    publication::upload(state.draws,state.table);
    Buffers live{state.image,work,roots,state.draws,state.bits,arms[1].next};
    const int steps = counts[phase];
    const U* factors = trial->factors[phase];
    check(cudaDeviceSynchronize());
    const double before = clock_ms();
    float gpu = 0;
    {
        // Include both event lifetimes in the host clock, as in ring_slice.
        parity_segment::Event first, last;
        check(cudaEventRecord(first.handle));
        if (fused) {
            parity_segment::advance(live,factors,steps,true);
        } else {
            const int width = phase ? 32 : 33;
            for (int slice=0; slice<47; ++slice)
                parity_segment::advance(live,factors+slice*width,width,true);
            parity_segment::advance(live,factors+47*width,33,true);
        }
        check(cudaEventRecord(last.handle));
        check(cudaEventSynchronize(last.handle));
        check(cudaEventElapsedTime(&gpu,first.handle,last.handle));
    }
    const double after = clock_ms();
    require(std::isfinite(gpu) && gpu>0 && after>before,"invalid cadence timing");
    std::printf("TIMED %d %d %c %d %d %.6f %.6f %.6f\n",round,phase,arm,steps,
                trial->triples[phase],double(gpu),after-before,(before+after)/2);

    // The last plain square writes the alternate plane. Charge its copy
    // to publication so the cold and paired checks use the right owner.
    require(live.input==state.image &&
            live.parity==(phase ? arms[1].next : state.bits) &&
            live.next==(phase ? state.bits : arms[1].next),"incorrect final parity owner");
    const double publish = elapsed([&] {
        if (phase) check(cudaMemcpy(state.bits,live.parity,length,cudaMemcpyDeviceToDevice));
        state.publish_checked();
    });
    const double restore_ms = elapsed([&] { state.restore_checked(); });
    trial->cold[round][phase][fused].save(state.cold,state.coldBits);
    auto& endpoint = trial->endpoints[round][phase];
    if (trial->measured==0) endpoint.save(state.image,state.bits);
    else endpoint.match(state.image,state.bits);
    std::printf("BOUNDARY %d %d %c %.6f %.6f\n",round,phase,arm,publish,restore_ms);
    if (++trial->measured==2) {
        ++trial->completed;
        trial->active = false;
    }
}

void finish() {
    require(trial && !trial->active && trial->completed==2*rounds,"incomplete cadence replay");
    for (int wrap=0; wrap<2; ++wrap) {
        ordinary_check::compare_image(start[wrap],start_bits[wrap],trial->ordinary[0]);
        std::printf("CHECK WARM %d %d\n",wrap,length);
    }
    // Equality of every paired word and parity byte was required during
    // scoring. Verify the common endpoint and both cold imports separately.
    for (int round=0; round<rounds; ++round) {
        for (int phase=0; phase<2; ++phase) {
            const U* expected = trial->ordinary[phase+1];
            const auto& paired = trial->endpoints[round][phase];
            ordinary_check::compare_image(paired.image,paired.bits,expected);
            std::printf("CHECK PAIR %d %d %d %d\n",round,phase,words,length);
            for (int index=0; index<2; ++index) {
                const auto& cold = trial->cold[round][phase][index];
                ordinary_check::compare_image(cold.image,cold.bits,expected);
                std::printf("CHECK COLD %d %d %c %d\n",round,phase,index ? 'F' : 'S',length);
            }
        }
    }
    trial.reset();
    free_buffers();
}
} // namespace cadence
