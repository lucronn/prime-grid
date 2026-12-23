#include "gfn_column_checkpoint.cuh"
#include "gfn_column_carry.cuh"
#include "gfn_dither_columns.cuh"
#include "gfn_dither_shuffle.cuh"

namespace column_trial {
using namespace checkpoint;
using Paired = dither_trial::Engine<true>;

template<class Kernel>
void resource(int id, Kernel kernel, int threads) {
    cudaFuncAttributes attr{};
    int blocks = 0;
    check(cudaFuncGetAttributes(&attr,kernel));
    check(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&blocks,kernel,threads,0));
    std::printf("KERNEL %d %d %zu %zu %d\n",id,attr.numRegs,attr.localSizeBytes,
                attr.sharedSizeBytes,blocks);
}

void resources() {
    namespace original = dither_transform::detail;
    resource(0,original::columns<true,false>,512);
    resource(1,original::columns<false,false>,512);
    resource(2,original::columns<true,true>,512);
    resource(3,original::columns<false,true>,512);
    resource(4,original::columns<false,true,true>,512);
    resource(5,dither_columns::columns<true,false,false>,256);
    resource(6,dither_columns::columns<false,false,false>,256);
    resource(7,dither_columns::columns<true,true,false>,256);
    resource(8,dither_columns::columns<false,true,true>,256);
    resource(9,dither_shuffle::columns<true,false,false>,256);
    resource(10,dither_shuffle::columns<false,false,false>,256);
    resource(11,dither_shuffle::columns<true,true,false>,256);
    resource(12,dither_shuffle::columns<false,true,true>,256);
    resource(13,dither_carry::carry<true,1>,256);
    resource(14,dither_carry::carry<true,3>,256);
    resource(15,column_carry::carry<true,1>,256);
    resource(16,column_carry::carry<true,3>,256);
}

// Only the three deferred paths must have identical redundant digits.
// The original paired engine may round differently at a near tie.
__global__ void compare(const U* x, const U* y, const uint8_t* a, const uint8_t* b, U* alarm) {
    const U i = blockIdx.x*blockDim.x+threadIdx.x;
    if (x[i]!=y[i] || (i<size && a[i]!=b[i])) atomicOr(alarm,1u);
}

bool identical(const Paired& x, const Paired& y, U* alarm) {
    static_assert(dither_transform::words%256==0);
    check(cudaMemset(alarm,0,sizeof(U)));
    compare<<<dither_transform::words/256,256>>>(x.input,y.input,x.parity,y.parity,alarm);
    check(cudaGetLastError());
    U result = 1;
    check(cudaMemcpy(&result,alarm,sizeof(U),cudaMemcpyDeviceToHost));
    return result==0;
}

template<int Layout>
struct Deferred : Paired {
    using Paired::Paired;

    void step(U multiplier) {
        if constexpr (Layout==1) dither_transform::square<true>(input,work,tables.roots);
        if constexpr (Layout==2) dither_columns::square<true>(input,work,tables.roots);
        if constexpr (Layout==3) dither_shuffle::square<true>(input,work,tables.roots);
        column_carry::launch<true>(work,parity,tables.draws,input,next,multiplier);
        std::swap(parity,next);
        check(cudaGetLastError());
    }
};

struct Block {
    int count;
    int triples = 0;
    U multiplier[396];

    Block(int phase, int index) : count(phase ? 384+(index==3) : 396) {
        for (int i=0; i<count; ++i) {
            const int bit = 396*index+i;
            const U triple = phase ? 0 : (mixed_words[bit/48]>>(47-bit%48))&1;
            multiplier[i] = triple ? 3 : 1;
            triples += triple;
        }
    }

    template<class EngineType>
    double measure(EngineType& engine) const {
        return elapsed([&] {
            for (int i=0; i<count; ++i) engine.step(multiplier[i]);
        },count);
    }
};

struct Phase {
    Tables tables;
    State state{tables};
    Deferred<1> lazy{tables};
    Deferred<2> columns{tables};
    Deferred<3> shuffle{tables};

    double prepare(Boundary& boundary) {
        boundary.reference.read(state.six);
        const double ms = state.refresh();
        boundary.compare_input(state);
        lazy.copy(state.paired);
        columns.copy(state.paired);
        shuffle.copy(state.paired);
        for (const Paired* engine : {static_cast<Paired*>(&lazy),static_cast<Paired*>(&columns),
                                    static_cast<Paired*>(&shuffle)})
            require(identical(state.paired,*engine,boundary.alarm),"fork mismatch");
        return ms;
    }

    void control(U* alarm) {
        U* ptr = columns.input+dither_transform::words-1;
        U original = 0;
        check(cudaMemcpy(&original,ptr,sizeof(U),cudaMemcpyDeviceToHost));
        const U changed = original^1u;
        check(cudaMemcpy(ptr,&changed,sizeof(U),cudaMemcpyHostToDevice));
        require(!identical(lazy,columns,alarm),"missed difference");
        check(cudaMemcpy(ptr,&original,sizeof(U),cudaMemcpyHostToDevice));
        require(identical(lazy,columns,alarm),"control restoration failed");
    }

    // Present a branch's output to the existing publication and audit path.
    double publish(Boundary& boundary, Paired& branch, bool host_audit) {
        std::swap(state.paired.input,branch.input);
        std::swap(state.paired.parity,branch.parity);
        const double ms = host_audit ? boundary.audit(state) : boundary.publish(state);
        std::swap(state.paired.input,branch.input);
        std::swap(state.paired.parity,branch.parity);
        return ms;
    }

    void run(Boundary& boundary, int index, int phase) {
        constexpr int order[4][4] = {{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
        const Block block(phase,index);
        const double six = block.measure(state.six);
        const bool reverse = phase^DITHER_REVERSE;
        int sequence = 0;
        double ms[4] = {};
        for (int k=0; k<4; ++k) {
            const int arm = order[index][reverse ? 3-k : k];
            sequence = sequence*10+arm;
            switch (arm) {
            case 0: ms[0] = block.measure(state.paired); break;
            case 1: ms[1] = block.measure(lazy); break;
            case 2: ms[2] = block.measure(columns); break;
            case 3: ms[3] = block.measure(shuffle); break;
            }
        }
        require(identical(lazy,columns,boundary.alarm),"32-word column mismatch");
        require(identical(lazy,shuffle,boundary.alarm),"shuffle mismatch");
        const double fees[4] = {boundary.audit(state),publish(boundary,lazy,true),
                                publish(boundary,columns,false),publish(boundary,shuffle,false)};
        std::printf("MATCH %d %d %04d %d %d %.7f",index,phase,sequence,
                    block.count,block.triples,six);
        for (double time : ms) std::printf(" %.7f",time);
        for (double fee : fees) std::printf(" %.7f",fee);
        std::puts("");
    }
};

void run() {
    resources();
    Phase mixed, plain;
    State& start = mixed.state;
    Boundary boundary;
    const double seed = boundary.audit(start);
    const double first = start.refresh();
    boundary.compare_input(start);
    start.advance(prefix.first>>1,27);
    const double step27 = boundary.audit(start);
    const auto before = boundary.exported;
    start.advance(prefix.first,1);
    const double step28 = boundary.audit(start);
    require(verify_prefix(before.data(),boundary.exported.data()),"GMP prefix failed");
    boundary.controls(start);
    plain.state.copy(start);
    const double mixed_draw = mixed.prepare(boundary);
    const double plain_draw = plain.prepare(boundary);
    mixed.control(boundary.alarm);
    std::printf("START %08X GMP 0 27 28 DAMAGE 6 EXACT 1 %zu %.7f %.7f %.7f %.7f\n",
                prefix.first,table_bytes,seed,step27,step28,first);
    std::printf("READY 0 %.7f\nREADY 1 %.7f\n",mixed_draw,plain_draw);
    for (int block=0; block<4; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            (phase ? plain : mixed).run(boundary,block,phase);
        }
    }
}
} // namespace column_trial

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W 3\n",device.name,device.major,device.minor,quartet_radix::D);
    column_trial::run();
    std::puts("PASS COLUMNS");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
