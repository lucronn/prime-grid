// Compare two exit cadences across three connected protected intervals.
#include "gfn_discovery_match_prepare.cuh"
#include "gfn_discovery_ordinary_check.cuh"
#include "gfn_discovery_continuous_boundary.cuh"
#include <array>

namespace {
using publication::elapsed;
constexpr int interval = 1584;
constexpr int piece = interval/4;
constexpr int periods = 3;
constexpr int warm = 28;
constexpr int passes = 4;
static_assert(sizeof(exponent_bits)==warm+interval*periods+2 && piece==12*33);
static_assert(boundary::plans[1].d==538 && ref::multiplier==538);
using Inputs = std::array<std::vector<uint16_t>, periods>;

struct Snapshot {
    U* image = allocate<U>(words);
    uint8_t* bits = allocate<uint8_t>(length);

    void save(const U* input, const uint8_t* parity) {
        check(cudaMemcpy(image,input,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(bits,parity,length,cudaMemcpyDeviceToDevice));
    }

    void match(const Snapshot& other) const {
        check(cudaMemset(alarm,0,sizeof(U)));
        compare<<<words/256,256>>>(image,other.image,other.image,bits,other.bits,other.bits,alarm);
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

// Generate every reference before timing so the slow check cannot interrupt
// a compact trajectory. The ordinary path never consumes a compact image.
void reference(U* (&images)[periods+1]) {
    constexpr size_t size = 12*length*sizeof(U);
    ordinary_ntt::init();
    auto* scratch = allocate<ordinary_carry::I>(ordinary_carry::stride*length);
    for (auto& image : images) image = allocate<U>(12*length);
    check(cudaMemset(images[0],0,size));
    const U three = 3;
    for (int j=0; j<12; ++j)
        check(cudaMemcpy(images[0]+j*length,&three,sizeof(U),cudaMemcpyHostToDevice));
    int position = 1;
    for (int block=0; block<=periods; ++block) {
        if (block)
            check(cudaMemcpy(images[block],images[block-1],size,cudaMemcpyDeviceToDevice));
        const int count = block ? interval : warm;
        const double ms = elapsed([&] {
            ordinary_check::advance(images[block],scratch,position,count,true);
        });
        position += count;
        std::printf("REFERENCE %d %d %.6f\n",block,position-1,ms);
    }
    check(cudaFree(scratch));
    ordinary_ntt::release();
}

void timed_steps(publication::Trial& state, int pass, int block, bool fused) {
    Buffers live{state.fresh,work,roots,state.draws,state.freshBits,arms[1].next};
    U factors[interval];
    int triples = 0;
    const int offset = 1+warm+block*interval;
    for (int i=0; i<interval; ++i) {
        const char bit = exponent_bits[offset+i];
        require(bit=='0' || bit=='1',"exponent character");
        triples += bit=='1';
        factors[i] = bit=='1' ? 3 : 1;
    }
    parity_segment::Event events[5];
    const double wall = elapsed([&] {
        check(cudaEventRecord(events[0].handle));
        if (fused) {
            parity_segment::advance(live,factors,interval,true);
            check(cudaEventRecord(events[4].handle));
        } else {
            for (int i=0; i<interval; i+=33) {
                parity_segment::advance(live,factors+i,33,true);
                if ((i+33)%piece==0) check(cudaEventRecord(events[(i+33)/piece].handle));
            }
        }
    });
    require(live.input==state.fresh && live.parity==state.freshBits &&
            live.next==arms[1].next,"incorrect parity ownership");
    const auto duration = [&](int i, int j) {
        float ms = 0;
        check(cudaEventElapsedTime(&ms,events[i].handle,events[j].handle));
        require(std::isfinite(ms) && ms>0,"invalid interval time");
        return ms;
    };
    std::printf("STEPS %d %d %c %d %d %.6f %.6f",pass,block,fused?'F':'S',
                offset,triples,duration(0,4),wall);
    if (!fused)
        for (int i=0; i<4; ++i) std::printf(" %.6f",duration(i,i+1));
    std::puts("");
    // Hand the completed signed state to the publisher. Its old input
    // becomes scratch only after the redraw has completed in disjoint memory.
    std::swap(state.image,state.fresh);
    std::swap(state.bits,state.freshBits);
}

void experiment() {
    prepare_warm();
    publication::GpuSensor sensor;
    publication::Trial state;
    const auto& plan = boundary::plans[1];
    check(cudaMemcpyToSymbol(publication::active,&plan,sizeof(plan)));
    Snapshot snapshots[passes][periods], cold[passes];
    Inputs tables;
    for (auto& table : tables) table.resize(length);
    U* ordinary[periods+1];
    reference(ordinary);

    for (int pass=0; pass<passes; ++pass) {
        const bool fused = pass==1 || pass==2;
        const int pair = pass/2;
        if (pass%2==0) {
            for (int block=0; block<periods; ++block) {
                const double random_ms = elapsed([&] { publication::generate(tables[block]); });
                std::printf("GENERATE %d %d %.6f\n",pair,block,random_ms);
            }
        }
        check(cudaMemcpy(state.image,start[pair],bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(state.bits,start_bits[pair],length,cudaMemcpyDeviceToDevice));
        sensor.sample(pass,0);
        const double entry = elapsed([&] { state.publish_checked(); });
        std::printf("ENTRY %d %.6f\n",pass,entry);
        for (int block=0; block<periods; ++block) {
            state.table.swap(tables[block]);
            const double refresh = elapsed([&] { state.refresh_checked(); });
            state.table.swap(tables[block]);
            timed_steps(state,pass,block,fused);
            const double publish = elapsed([&] { state.publish_checked(); });
            const double save = elapsed([&] { snapshots[pass][block].save(state.image,state.bits); });
            std::printf("BOUNDARY %d %d %.6f %.6f %.6f\n",pass,block,refresh,publish,save);
            sensor.sample(pass,block+1);
        }
        const double restore_ms = elapsed([&] { state.restore_checked(); });
        cold[pass].save(state.cold,state.coldBits);
        std::printf("COLD %d %.6f\n",pass,restore_ms);
    }

    for (int pair=0; pair<2; ++pair) {
        ordinary_check::compare_image(start[pair],start_bits[pair],ordinary[0]);
        std::printf("CHECK WARM %d %d\n",pair,length);
        for (int block=0; block<periods; ++block) {
            const auto& image = snapshots[2*pair][block];
            image.match(snapshots[2*pair+1][block]);
            ordinary_check::compare_image(image.image,image.bits,ordinary[block+1]);
            std::printf("CHECK PAIR %d %d %d %d %d\n",pair,block,warm+(block+1)*interval,words,length);
        }
    }
    for (int pass=0; pass<passes; ++pass) {
        ordinary_check::compare_image(cold[pass].image,cold[pass].bits,ordinary[periods]);
        std::printf("CHECK COLD %d %d\n",pass,length);
    }
    for (auto* image : ordinary) check(cudaFree(image));
    free_buffers();
}
} // namespace

int main() {
    try {
        experiment();
        std::puts("PASS CONTINUOUS PARITY");
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
