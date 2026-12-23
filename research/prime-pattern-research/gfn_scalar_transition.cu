#include "gfn_column_checkpoint.cuh"
#include "gfn_column_carry.cuh"
#include "gfn_shuffle_scalar.cuh"

namespace scalar_transition {
using namespace checkpoint;
using Paired = dither_trial::Engine<true>;
#include "gfn_scalar_common.cuh"

struct Scalar : Paired {
    using Paired::Paired;

    void step(U multiplier) {
        gfn_shuffle_scalar::square<true>(input,work,tables.roots);
        column_carry::launch<true>(work,parity,tables.draws,input,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};

struct Phase {
    Tables tables;
    State state{tables};
    Scalar branch{tables};

    void swap_image() {
        std::swap(state.paired.input,branch.input);
        std::swap(state.paired.parity,branch.parity);
    }

    void prepare(Boundary& boundary, int phase) {
        boundary.reference.read(state.six);
        const double draw = state.refresh();
        boundary.compare_input(state);
        branch.copy(state.paired);
        swap_image();
        boundary.compare_input(state);
        swap_image();
        std::printf("READY %d %.7f\n",phase,draw);
    }

    void measure(Boundary& boundary, int phase, int block) {
        const Block plan(phase,block);
        const bool scalar_first = (block==1 || block==2)^phase^DITHER_REVERSE;
        const double six = plan.measure(state.six);
        double original, scalar;
        if (scalar_first) {
            scalar = plan.measure(branch);
            original = plan.measure(state.paired);
        } else {
            original = plan.measure(state.paired);
            scalar = plan.measure(branch);
        }
        // Balance publication order too. Each branch performs both independent
        // comparisons with the six-field reference before its next block.
        if (scalar_first) swap_image();
        const double first = boundary.audit(state);
        swap_image();
        const double second = boundary.audit(state);
        if (!scalar_first) swap_image();
        std::printf("MATCH %d %d %d %d %d %.7f %.7f %.7f %.7f %.7f\n",
                    block,phase,int(scalar_first),plan.count,plan.triples,six,original,scalar,
                    scalar_first ? second : first,scalar_first ? first : second);
    }
};

void run() {
    namespace flat = gfn_shuffle_scalar;
    resource(0,flat::columns<true,false,false>,256);
    resource(1,flat::columns<false,false,false>,256);
    resource(2,flat::columns<true,true,false>,256);
    resource(3,flat::columns<false,true,true>,256);
    resource(4,column_carry::carry<true,1>,256);
    resource(5,column_carry::carry<true,3>,256);
    Phase mixed, plain;
    Boundary boundary;
    auto& start = mixed.state;
    const double seed = boundary.audit(start);
    const double refresh = start.refresh();
    boundary.compare_input(start);
    start.advance(prefix.first>>1,27);
    const double step27 = boundary.audit(start);
    const auto before = boundary.exported;
    start.advance(prefix.first,1);
    const double step28 = boundary.audit(start);
    require(verify_prefix(before.data(),boundary.exported.data()),"GMP prefix failed");
    boundary.controls(start);
    plain.state.copy(start);
    std::printf("START %08X GMP 0 27 28 DAMAGE 6 %zu %.7f %.7f %.7f %.7f\n",
                prefix.first,table_bytes,seed,step27,step28,refresh);
    mixed.prepare(boundary,0);
    plain.prepare(boundary,1);
    for (int block=0; block<4; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            (phase ? plain : mixed).measure(boundary,phase,block);
        }
    }
}
} // namespace scalar_transition

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W 3\n",device.name,device.major,device.minor,quartet_radix::D);
    scalar_transition::run();
    std::puts("PASS TRANSITION");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
