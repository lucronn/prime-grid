// Both transforms receive the exact same input, addresses, draws and multipliers.
#include "gfn_discovery_skipped_common.cuh"
#include "gfn_skipped_segment.cuh"

namespace {
constexpr char first_arm[] = "SKKSKSSK";
static_assert(sizeof(first_arm)==rounds+1 && 2*rounds*(mixed+plain)==49936);
static_assert(folded_transform::fields==fields && folded_transform::size==length);

struct Challenger {
    folded_transform::Bank* bank = nullptr;
    Snapshot starts[2];

    Challenger() {
        const double setup = elapsed([&] {
            folded_segment::resources();
            bank = allocate<folded_transform::Bank>(fields);
            const auto table = folded_transform::roots();
            check(cudaMemcpy(bank,table.data(),fields*sizeof(*bank),cudaMemcpyHostToDevice));
        });
        std::printf("SETUP K %.6f\n",setup);
        for (int a : {1,3}) {
            auto kernel = a==1 ? folded_ring::pipeline<1> : folded_ring::pipeline<3>;
            cudaFuncAttributes attr{};
            check(cudaFuncGetAttributes(&attr,kernel));
            int active = 0;
            check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                &active,kernel,folded_ring::block_threads,folded_ring::shared_bytes));
            std::printf("SKIPPED KERNEL %d %d %d %d\n",a,attr.numRegs,int(folded_ring::shared_bytes),active);
        }
        // Repeat the shifted witness independently, retaining both seam outcomes.
        U prefix[warm];
        for (int i=0; i<warm; ++i) prefix[i] = exponent_bits[i+1]=='1' ? 3 : 1;
        for (int phase=0; phase<2; ++phase) {
            auto& image = starts[phase];
            check(cudaMemset(image.image,0,bytes));
            check(cudaMemset(image.bits,0,length));
            check(cudaMemset(image.bits+length-1,witness_parity,1));
            for (int j=0; j<fields; ++j)
                check(cudaMemcpy(image.image+(j+1)*length-1,witness+j,sizeof(U),cudaMemcpyHostToDevice));
            folded_segment::Buffers live{image.image,work,bank,draws[phase],image.bits,arms[1].next};
            folded_segment::advance(live,prefix,warm,true);
            require(live.parity==image.bits,"wrong K warm parity owner");
            std::printf("WARM K %d %d %d\n",phase,warm,int(image.identical(start[phase],start_bits[phase])));
        }
    }

    ~Challenger() { cudaFree(bank); }
};

// ADL selects the matching transform and root type at compile time.
template<class Engine>
void measure(int round, int phase, int index, Engine live) {
    const char arm = index ? 'K' : 'S';
    auto& state = trial->state;
    check(cudaMemcpy(state.image,state.fresh,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(state.bits,state.freshBits,length,cudaMemcpyDeviceToDevice));
    check(cudaMemset(live.next,255,length));
    publication::upload(state.draws,state.table);
    const U* factors = trial->factors[phase];
    const int width = phase ? 32 : 33;
    check(cudaDeviceSynchronize());
    const double before = cadence::clock_ms();
    float gpu = 0;
    {
        parity_segment::Event first, last;
        check(cudaEventRecord(first.handle));
        for (int slice=0; slice<47; ++slice)
            advance(live,factors+slice*width,width,true);
        advance(live,factors+47*width,33,true);
        check(cudaEventRecord(last.handle));
        check(cudaEventSynchronize(last.handle));
        check(cudaEventElapsedTime(&gpu,first.handle,last.handle));
    }
    const double after = cadence::clock_ms();
    require(std::isfinite(gpu) && gpu>0 && after>before,"invalid skipped timing");
    std::printf("TIMED %d %d %c %d %d %.6f %.6f %.6f\n",round,phase,arm,counts[phase],
                trial->triples[phase],double(gpu),after-before,(before+after)/2);
    require(live.input==state.image && live.parity==(phase ? arms[1].next : state.bits) &&
            live.next==(phase ? state.bits : arms[1].next),"incorrect final parity owner");
    const double publish = elapsed([&] {
        if (phase) check(cudaMemcpy(state.bits,live.parity,length,cudaMemcpyDeviceToDevice));
        state.publish_checked();
    });
    const double restore_ms = elapsed([&] { state.restore_checked(); });
    trial->endpoints[round][phase][index].save(state.image,state.bits);
    trial->cold[round][phase][index].save(state.cold,state.coldBits);
    std::printf("BOUNDARY %d %d %c %.6f %.6f\n",round,phase,arm,publish,restore_ms);
    ++trial->measured;
}

void experiment() {
    cadence::prepare();
    Challenger challenger;
    publication::GpuSensor sensor;
    auto& state = trial->state;
    for (int r=0; r<rounds; ++r) {
        for (int p=0; p<2; ++p) {
            cadence::begin(r,p);
            for (int slot=0; slot<2; ++slot) {
                sensor.sample(2*r+p,slot);
                const int index = (first_arm[r]=='K')^p^slot;
                if (index) {
                    folded_segment::Buffers live{state.image,work,challenger.bank,
                                                 state.draws,state.bits,arms[1].next};
                    measure(r,p,index,live);
                } else {
                    Buffers live{state.image,work,roots,state.draws,state.bits,arms[1].next};
                    measure(r,p,index,live);
                }
            }
            sensor.sample(2*r+p,2);
            require(trial->measured==2 && trial->active,"missing comparison");
            ++trial->completed;
            trial->active = false;
        }
    }
    for (int i=0; i<2; ++i) {
        ordinary_check::compare_image(start[i],start_bits[i],trial->ordinary[0]);
        auto& other = challenger.starts[i];
        ordinary_check::compare_image(other.image,other.bits,trial->ordinary[0]);
        std::printf("CHECK WARM %d SK %d\n",i,length);
    }
    for (int r=0; r<rounds; ++r) {
        for (int p=0; p<2; ++p) {
            const auto& pair = trial->endpoints[r][p];
            const U* expected = trial->ordinary[p+1];
            const bool same = pair[0].identical(pair[1].image,pair[1].bits);
            std::printf("RAW %d %d %d %d %d\n",r,p,words,length,int(same));
            // Different signed representatives are legal. Verify both independently.
            for (int i=0; i<2; ++i) {
                const auto& cold = trial->cold[r][p][i];
                ordinary_check::compare_image(pair[i].image,pair[i].bits,expected);
                ordinary_check::compare_image(cold.image,cold.bits,expected);
                std::printf("CHECK LIVE COLD %d %d %c %d\n",r,p,i ? 'K' : 'S',length);
            }
        }
    }
    trial.reset();
    free_buffers();
}
} // namespace

int main() {
    try {
        experiment();
        std::puts("PASS SKIPPED PARITY");
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
