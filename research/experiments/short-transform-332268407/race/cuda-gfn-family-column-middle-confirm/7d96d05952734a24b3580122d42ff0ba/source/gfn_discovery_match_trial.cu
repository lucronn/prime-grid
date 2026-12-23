#include "gfn_family_column_lift.cuh"
// Matched one-call intervals at four consecutive offsets of the same power.
#include "gfn_discovery_skipped_common.cuh"
#include "gfn_skipped_segment.cuh"
#include "gfn_negate_segment.cuh"
#include "gfn_both_segment.cuh"

namespace {
constexpr int intervals = 4;
constexpr int groups = 2*intervals;
constexpr char order[groups][4] = {"NBK","KBN","BNK","KNB","KBN","NBK","NKB","BKN"};
constexpr int threes[intervals] = {800,812,801,800};
static_assert(sizeof(exponent_bits)==2+warm+intervals*mixed);
static_assert(mixed==1584 && mixed%2==0);

struct Reference {
    static constexpr int blocks = 2;
    static_assert(warm+blocks*mixed==3196);
    U* image[blocks+1] = {};

    Reference() {
        ordinary_ntt::init();
        auto* scratch = allocate<ordinary_carry::I>(ordinary_carry::stride*length);
        constexpr size_t size = 12*length*sizeof(U);
        int offset = 1;
        for (int i=0; i<=blocks; ++i) {
            image[i] = allocate<U>(12*length);
            if (i==0) {
                check(cudaMemset(image[i],0,size));
                const U three = 3;
                for (int j=0; j<12; ++j)
                    check(cudaMemcpy(image[i]+j*length,&three,sizeof(U),cudaMemcpyHostToDevice));
            } else {
                check(cudaMemcpy(image[i],image[i-1],size,cudaMemcpyDeviceToDevice));
            }
            const int count = i ? mixed : warm;
            const double ms = elapsed([&] {
                ordinary_check::advance(image[i],scratch,offset,count,true);
            });
            std::printf("REFERENCE %d %d %.6f\n",offset,offset+count-1,ms);
            offset += count;
        }
        check(cudaFree(scratch));
        ordinary_ntt::release();
    }

    ~Reference() {
        for (auto* data : image) cudaFree(data);
    }
};

template<class T, class Kernel>
T* initialize(char arm, void (*resources)(), std::vector<T> (*make)(),
              Kernel one, Kernel three, std::vector<folded_transform::Bank>& control) {
    static_assert(sizeof(T)==sizeof(Bank));
    T* device = nullptr;
    std::vector<T> host;
    const double setup = elapsed([&] {
        resources();
        device = allocate<T>(fields);
        host = make();
        require(host.size()==fields,"incomplete roots");
        publication::upload(device,host);
    });
    std::printf("SETUP %c %.6f\n",arm,setup);
    // K and the two signed variants use the same wrapping weights. The
    // original warm-up kernel uses a different encoding for its last layer.
    if (control.empty()) {
        control.resize(fields);
        check(cudaMemcpy(control.data(),device,fields*sizeof(T),cudaMemcpyDeviceToHost));
    }
    require(!std::memcmp(host.data(),control.data(),fields*sizeof(T)),"root bank mismatch");
    for (int factor : {1,3}) {
        auto kernel = factor==1 ? one : three;
        cudaFuncAttributes attr{};
        check(cudaFuncGetAttributes(&attr,kernel));
        int active = 0;
        check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&active,kernel,1024,65536));
        std::printf("KERNEL %c %d %d 65536 %d\n",arm,factor,attr.numRegs,active);
    }
    return device;
}

struct Comparison {
    publication::Trial state;
    Snapshot live[groups], cold[groups];
    U factors[mixed];

    // Restore all inputs before opening either clock. The one-call advance
    // uses the same addresses for arithmetic, draw table and both parity planes.
    template<class Engine>
    void run(int r, int slot, Engine engine) {
        const char arm = order[r][slot];
        check(cudaMemcpy(state.image,state.fresh,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(state.bits,state.freshBits,length,cudaMemcpyDeviceToDevice));
        check(cudaMemset(engine.next,255,length));
        publication::upload(state.draws,state.table);
        check(cudaDeviceSynchronize());
        float gpu = 0;
        const double begin = cadence::clock_ms();
        {
            parity_segment::Event first, last;
            check(cudaEventRecord(first.handle));
            advance(engine,factors,mixed,true);
            check(cudaEventRecord(last.handle));
            check(cudaEventSynchronize(last.handle));
            check(cudaEventElapsedTime(&gpu,first.handle,last.handle));
        }
        const double end = cadence::clock_ms();
        require(std::isfinite(gpu) && gpu>0 && end>begin,"invalid interval timing");
        require(engine.input==state.image && engine.parity==state.bits &&
                engine.next==arms[1].next,"invalid interval output owner");
        std::printf("TIMED %d %c %.6f %.6f %.6f\n",r,arm,double(gpu),end-begin,(end+begin)/2);
        const double publish = elapsed([&] { state.publish_checked(); });
        check(cudaMemset(state.cold,255,bytes));
        check(cudaMemset(state.coldBits,255,length));
        const double restore = elapsed([&] { state.restore_checked(); });
        std::printf("BOUNDARY %d %c %.6f %.6f\n",r,arm,publish,restore);
        if (slot==0) {
            live[r].save(state.image,state.bits);
            cold[r].save(state.cold,state.coldBits);
        } else {
            require(live[r].identical(state.image,state.bits),"signed live mismatch");
            require(cold[r].identical(state.cold,state.coldBits),"signed cold mismatch");
        }
    }

    void compare(const folded_transform::Bank* k) {
        publication::GpuSensor sensor;
        for (int r=0; r<groups; ++r) {
            const int block = r/2;
            const int offset = warm+1+block*mixed;
            int triples = 0;
            for (int i=0; i<mixed; ++i) {
                const char bit = exponent_bits[offset+i];
                require(bit=='0' || bit=='1',"invalid mixed bit");
                factors[i] = bit=='1' ? 3 : 1;
                triples += bit=='1';
            }
            require(triples==threes[block],"wrong exponent interval");
            // Both draws at this depth start from the same cold restart.
            const int prior = 2*block-1;
            const U* input = block ? cold[prior].image : start[0];
            const uint8_t* bits = block ? cold[prior].bits : start_bits[0];
            check(cudaMemcpy(state.image,input,bytes,cudaMemcpyDeviceToDevice));
            check(cudaMemcpy(state.bits,bits,length,cudaMemcpyDeviceToDevice));
            if (block && !(r%2)) std::printf("RESTART %d %d\n",prior,offset-1);
            const double gen = elapsed([&] { publication::generate(state.table); });
            const double refresh = elapsed([&] { state.refresh_checked(); });
            std::printf("BEGIN %d %d %d %d %.6f %.6f\n",r,offset,mixed,triples,gen,refresh);
            for (int slot=0; slot<3; ++slot) {
                sensor.sample(r,slot);
                switch (order[r][slot]) {
                case 'K':
                    run(r,slot,folded_segment::Buffers{state.image,work,k,state.draws,
                                                      state.bits,arms[1].next});
                    break;
                case 'N':
                    run(r,slot,negate_segment::Buffers{state.image,work,k,state.draws,
                                                      state.bits,arms[1].next});
                    break;
                case 'B':
                    run(r,slot,both_segment::Buffers{state.image,work,k,state.draws,
                                                      state.bits,arms[1].next});
                    break;
                default:
                    throw std::runtime_error("unknown transform");
                }
            }
            sensor.sample(r,3);
            std::printf("MATCH %d %d %d %d\n",r,offset+mixed-1,words,length);
        }
    }

    void verify(const Reference& reference) const {
        for (int i=0; i<2; ++i)
            ordinary_check::compare_image(start[i],start_bits[i],reference.image[0]);
        std::printf("VERIFIED WARM %d 2\n",warm);
        for (int r=0; r<groups; ++r) {
            const int step = 1+r/2;
            if (step<=Reference::blocks) {
                const U* expected = reference.image[step];
                ordinary_check::compare_image(live[r].image,live[r].bits,expected);
                ordinary_check::compare_image(cold[r].image,cold[r].bits,expected);
            }
            std::printf("%s %d %d LIVE+COLD %d %d\n",step<=Reference::blocks ? "VERIFIED" : "PAIRED",r,warm+step*mixed,words,length);
        }
    }
};

void experiment() {
    prepare_warm();
    check(cudaMemcpyToSymbol(publication::active,&boundary::plans[0],sizeof(boundary::plans[0])));
    std::vector<folded_transform::Bank> control;
    auto* k = initialize('K',folded_segment::resources,folded_transform::roots,
                         column_entry::s1(),column_entry::s3(),control);
    auto* m = initialize('N',negate_segment::resources,folded_transform::roots,
                         column_entry::s1(),column_entry::s3(),control);
    auto* e = initialize('B',both_segment::resources,folded_transform::roots,
                         column_entry::s1(),column_entry::s3(),control);
    // Setup for each arm was measured above. Use one root address in all runs.
    check(cudaFree(m));
    check(cudaFree(e));
    Comparison comparison;
    Reference reference;
    comparison.compare(k);
    comparison.verify(reference);
    for (int i=0; i<2; ++i)
        column_lift::record(warm,start[i],start_bits[i]);
    for (int i=0; i<groups; ++i) {
        const int step = warm+(1+i/2)*mixed;
        const auto& live = comparison.live[i];
        const auto& cold = comparison.cold[i];
        column_lift::record(step,live.image,live.bits);
        column_lift::record(step,cold.image,cold.bits);
    }
    check(cudaFree(k));
    free_buffers();
}
} // namespace

int main() {
    try {
        experiment();
        std::puts("PASS STAGED MIDDLE");
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
