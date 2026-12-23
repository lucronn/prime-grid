// Independent K and B trajectories at four offsets, with the same draw table per pair.
#include "gfn_discovery_skipped_common.cuh"
#include "gfn_skipped_segment.cuh"
#include "gfn_even_scale.cuh"

namespace {
constexpr int intervals = 4;
constexpr int threes[intervals] = {800,812,801,800};
constexpr char order[rounds][3] = {"KB","BK","KB","BK","BK","KB","KB","BK"};
static_assert(rounds==2*intervals && mixed==1584 && mixed%2==0);
static_assert(sizeof(exponent_bits)==2+warm+intervals*mixed);

// Reuse the pilot's warmups, scale conversions, timing and independent reference.
#include "gfn_even_connected_setup.cuh"

struct Comparison {
    publication::Trial state;
    Snapshot fresh[2];
    Snapshot live[rounds][2], cold[rounds][2];
    U factors[mixed];

    int schedule(int offset) {
        int triples = 0;
        for (int i=0; i<mixed; ++i) {
            const char bit = exponent_bits[offset+i];
            require(bit=='0' || bit=='1',"invalid exponent bit");
            factors[i] = bit=='1' ? 3 : 1;
            triples += bit=='1';
        }
        return triples;
    }

    void prepare(int r, const Challenger& challenger) {
        const int block = r/2;
        const int offset = 1+warm+block*mixed;
        const int triples = schedule(offset);
        require(triples==threes[block],"wrong connected exponent interval");
        if (r>=2) std::printf("RESTART %d %d\n",r-2,offset-1);
        const double generation = elapsed([&] { publication::generate(state.table); });
        double refresh[2];
        for (int slot=0; slot<2; ++slot) {
            const int arm = order[r][slot]=='B';
            // Each arm consumes its own restored image. The two representations
            // can differ even at equal residues, including in the parity plane.
            const U* source;
            const uint8_t* bits;
            if (r>=2) {
                source = cold[r-2][arm].image;
                bits = cold[r-2][arm].bits;
            } else if (arm) {
                source = challenger.starts[r].image;
                bits = challenger.starts[r].bits;
            } else {
                source = start[r];
                bits = start_bits[r];
            }
            check(cudaMemcpy(state.image,source,bytes,cudaMemcpyDeviceToDevice));
            check(cudaMemcpy(state.bits,bits,length,cudaMemcpyDeviceToDevice));
            refresh[arm] = elapsed([&] { state.refresh_checked(); });
            fresh[arm].save(state.fresh,state.freshBits);
        }
        std::printf("BEGIN %d %d %d %d %.6f %.6f %.6f\n",r,offset,mixed,triples,
                    generation,refresh[0],refresh[1]);
    }

    template<bool Short, class Engine>
    void measure(int r, Engine engine) {
        constexpr char arm = Short ? 'B' : 'K';
        check(cudaMemcpy(state.image,fresh[Short].image,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(state.bits,fresh[Short].bits,length,cudaMemcpyDeviceToDevice));
        check(cudaMemset(engine.next,255,length));
        publication::upload(state.draws,state.table);
        time_interval<Short>(r,engine,factors);
        require(engine.input==state.image && engine.parity==state.bits &&
                engine.next==arms[1].next,"incorrect final parity owner");
        const double publish = elapsed([&] { state.publish_checked(); });
        check(cudaMemset(state.cold,255,bytes));
        check(cudaMemset(state.coldBits,255,length));
        const double restore = elapsed([&] { state.restore_checked(); });
        live[r][Short].save(state.image,state.bits);
        cold[r][Short].save(state.cold,state.coldBits);
        std::printf("BOUNDARY %d %c %.6f %.6f\n",r,arm,publish,restore);
    }

    void run(const Challenger& challenger) {
        publication::GpuSensor sensor;
        for (int r=0; r<rounds; ++r) {
            prepare(r,challenger);
            for (int slot=0; slot<2; ++slot) {
                sensor.sample(r,slot);
                if (order[r][slot]=='K') {
                    measure<false>(r,Buffers{state.image,work,roots,state.draws,
                                             state.bits,arms[1].next});
                } else {
                    measure<true>(r,folded_segment::Buffers{state.image,work,challenger.bank,
                                                           state.draws,state.bits,arms[1].next});
                }
            }
            sensor.sample(r,2);
            std::printf("SAVED %d %d KB %d %d\n",r,warm+(1+r/2)*mixed,words,length);
        }
    }

    void verify(const Reference& reference, const Challenger& challenger) const {
        for (int i=0; i<2; ++i) {
            ordinary_check::compare_image(start[i],start_bits[i],reference.image[0]);
            const auto& other = challenger.starts[i];
            ordinary_check::compare_image(other.image,other.bits,reference.image[0]);
        }
        std::printf("VERIFIED WARM %d 4\n",warm);
        for (int r=0; r<rounds; ++r) {
            const int block = 1+r/2;
            const U* expected = reference.image[block];
            for (int arm=0; arm<2; ++arm) {
                ordinary_check::compare_image(live[r][arm].image,live[r][arm].bits,expected);
                ordinary_check::compare_image(cold[r][arm].image,cold[r][arm].bits,expected);
                std::printf("VERIFIED %d %d %c LIVE+COLD %d %d\n",r,warm+block*mixed,
                            arm ? 'B' : 'K',words,length);
            }
        }
    }
};

void experiment() {
    std::printf("EVEN %d K 1 B 1 15\n",ref::multiplier);
    prepare_warm();
    const auto& plan = boundary::plans[0];
    check(cudaMemcpyToSymbol(publication::active,&plan,sizeof(plan)));
    Challenger challenger;
    Comparison comparison;
    Reference reference;
    comparison.run(challenger);
    comparison.verify(reference,challenger);
    free_buffers();
}
} // namespace

int main() {
    try {
        experiment();
        std::puts("PASS EVEN CONNECTED");
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    }
}
