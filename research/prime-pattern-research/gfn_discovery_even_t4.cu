// One call per interval, common K checkpoint format, independent arithmetic checks.
#include "gfn_discovery_skipped_common.cuh"
#include "gfn_skipped_segment.cuh"
#include "gfn_even_scale.cuh"

namespace {
constexpr char first_arm[] = "KBBKBKKB";
static_assert(sizeof(first_arm)==rounds+1 && 2*rounds*(mixed+plain)==49936);
static_assert(folded_transform::fields==fields && folded_transform::size==length);

template<bool Forward>
void convert(U* image) {
    if constexpr (Forward) check(cudaMemset(alarm,0,sizeof(U)));
    even_scale::convert<Forward><<<dim3(length/256,fields),256>>>(image,alarm);
    check(cudaGetLastError());
}

void require_clean() {
    U status = ~0u;
    check(cudaMemcpy(&status,alarm,sizeof(U),cudaMemcpyDeviceToHost));
    require(status==0,"out-of-range input to scale conversion");
}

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
        std::printf("SETUP B %.6f\n",setup);
        for (int a : {1,3}) {
            auto kernel = a==1 ? folded_ring::pipeline<1> : folded_ring::pipeline<3>;
            cudaFuncAttributes attr{};
            check(cudaFuncGetAttributes(&attr,kernel));
            int active = 0;
            check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(
                &active,kernel,folded_ring::block_threads,folded_ring::shared_bytes));
            std::printf("SKIPPED KERNEL %d %d %d %d\n",a,attr.numRegs,int(folded_ring::shared_bytes),active);
        }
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
            convert<true>(image.image);
            folded_segment::advance(live,prefix,warm,true);
            convert<false>(image.image);
            require_clean();
            require(live.parity==image.bits,"wrong B warm parity owner");
            std::printf("WARM B %d %d %d\n",phase,warm,int(image.identical(start[phase],start_bits[phase])));
        }
    }

    ~Challenger() { cudaFree(bank); }
};

float duration(const parity_segment::Event& begin, const parity_segment::Event& end) {
    float ms = 0;
    check(cudaEventElapsedTime(&ms,begin.handle,end.handle));
    require(std::isfinite(ms) && ms>0,"invalid GPU duration");
    return ms;
}

template<bool Short, class Engine>
void measure(int round, int phase, Engine live) {
    constexpr char arm = Short ? 'B' : 'K';
    auto& state = trial->state;
    check(cudaMemcpy(state.image,state.fresh,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(state.bits,state.freshBits,length,cudaMemcpyDeviceToDevice));
    check(cudaMemset(live.next,255,length));
    publication::upload(state.draws,state.table);
    parity_segment::Event first, entered, leaving, last;
    check(cudaDeviceSynchronize());
    const double before = cadence::clock_ms();
    check(cudaEventRecord(first.handle));
    if constexpr (Short) {
        convert<true>(live.input);
        check(cudaEventRecord(entered.handle));
    }
    advance(live,trial->factors[phase],counts[phase],true);
    if constexpr (Short) {
        check(cudaEventRecord(leaving.handle));
        convert<false>(live.input);
    }
    check(cudaEventRecord(last.handle));
    check(cudaEventSynchronize(last.handle));
    if constexpr (Short) require_clean();
    const double after = cadence::clock_ms();
    const float gpu = duration(first,last);
    require(after>before,"invalid host duration");
    std::printf("TIMED %d %d %c %d %d %.6f %.6f %.6f\n",round,phase,arm,counts[phase],
                trial->triples[phase],double(gpu),after-before,(before+after)/2);
    if constexpr (Short)
        std::printf("SCALE %d %d %.6f %.6f\n",round,phase,
                    double(duration(first,entered)),double(duration(leaving,last)));
    require(live.input==state.image && live.parity==(phase ? arms[1].next : state.bits) &&
            live.next==(phase ? state.bits : arms[1].next),"incorrect final parity owner");
    const double publish = elapsed([&] {
        if (phase) check(cudaMemcpy(state.bits,live.parity,length,cudaMemcpyDeviceToDevice));
        state.publish_checked();
    });
    const double restore_ms = elapsed([&] { state.restore_checked(); });
    trial->endpoints[round][phase][Short].save(state.image,state.bits);
    trial->cold[round][phase][Short].save(state.cold,state.coldBits);
    std::printf("BOUNDARY %d %d %c %.6f %.6f\n",round,phase,arm,publish,restore_ms);
    ++trial->measured;
}

void experiment() {
    std::printf("EVEN %d K 1 B 1 15\n",ref::multiplier);
    cadence::prepare();
    Challenger challenger;
    publication::GpuSensor sensor;
    auto& state = trial->state;
    for (int r=0; r<rounds; ++r) {
        for (int p=0; p<2; ++p) {
            cadence::begin(r,p);
            for (int slot=0; slot<2; ++slot) {
                sensor.sample(2*r+p,slot);
                if ((first_arm[r]=='B')^p^slot) {
                    folded_segment::Buffers live{state.image,work,challenger.bank,
                                                 state.draws,state.bits,arms[1].next};
                    measure<true>(r,p,live);
                } else {
                    Buffers live{state.image,work,roots,state.draws,state.bits,arms[1].next};
                    measure<false>(r,p,live);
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
        std::printf("CHECK WARM %d KB %d\n",i,length);
    }
    for (int r=0; r<rounds; ++r) {
        for (int p=0; p<2; ++p) {
            const auto& pair = trial->endpoints[r][p];
            const U* expected = trial->ordinary[p+1];
            const bool same = pair[0].identical(pair[1].image,pair[1].bits);
            std::printf("RAW %d %d %d %d %d\n",r,p,words,length,int(same));
            for (int i=0; i<2; ++i) {
                const auto& cold = trial->cold[r][p][i];
                ordinary_check::compare_image(pair[i].image,pair[i].bits,expected);
                ordinary_check::compare_image(cold.image,cold.bits,expected);
                std::printf("CHECK LIVE COLD %d %d %c %d\n",r,p,i ? 'B' : 'K',length);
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
        std::puts("PASS EVEN CARRY");
    } catch (const std::exception& e) {
        std::fprintf(stderr,"%s\n",e.what());
        return 1;
    }
}
