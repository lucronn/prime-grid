// Interleave the original and signed GFN engines at identical exponent steps.
#include "gfn_pair_checkpoint.cuh"
#include "gfn_pair_transform.cuh"
#include "gfn_pair_carry.cuh"
#include "gfn_pair_export.cuh"
#include <algorithm>

namespace pair_trial {
using namespace checkpoint;
#include "gfn_pair_common.cuh"
static_assert(pair_transform::words == dither_transform::words);
static_assert(pair_transform::size == size);

struct Signed {
    oriented::Root* roots;
    const uint16_t* draws;
    U* input = allocate<U>(pair_transform::words);
    U* work = allocate<U>(pair_transform::words);

    void seed() {
        check(cudaMemset(input,0,bytes));
        for (int j=0; j<pair_transform::fields; ++j) {
            const U q = oriented::primes[j];
            const W inv = transform::power((W(1)<<32)%q,q-2,q);
            const U initial = U((3*inv%q)*inv%q);
            check(cudaMemcpy(input+j*size,&initial,sizeof(U),cudaMemcpyHostToDevice));
        }
    }

    void step(U multiplier) {
        pair_transform::square(input,work,roots);
        pair_carry::launch<true>(work,nullptr,draws,input,nullptr,multiplier);
        check(cudaGetLastError());
    }

    bool validate(Boundary& b) const {
        check(cudaMemset(b.alarm,0,sizeof(U)));
        pair_export::validate<<<size/pair_export::threads,pair_export::threads>>>(
            input,nullptr,b.wide,b.witness,b.alarm);
        check(cudaGetLastError());
        U status = 1;
        check(cudaMemcpy(&status,b.alarm,sizeof(U),cudaMemcpyDeviceToHost));
        return status==0;
    }

    // First validate the signed image against the staged wide output.
    // Outside the timer compare that output with the separate six-field engine.
    double audit(Boundary& b) const {
        namespace ex = pair_export;
        const double ms = wall_ms([&] {
            ex::convert<<<(size+ex::stride-1)/ex::stride,ex::threads>>>(input,b.wide,b.witness);
            check(cudaGetLastError());
            require(validate(b),"signed export failed");
        });
        check(cudaMemcpy(b.exported.data(),b.wide,wide_bytes,cudaMemcpyDeviceToHost));
        require(verify_equivalent(b.exported.data(),b.reference.residues.data(),
                                  b.reference.parity.data()),"signed and six-field results differ");
        return ms;
    }

    void controls(Boundary& b) {
        const auto damage = [&](void* p) {
            uint8_t saved;
            check(cudaMemcpy(&saved,p,1,cudaMemcpyDeviceToHost));
            const uint8_t altered = saved^1;
            check(cudaMemcpy(p,&altered,1,cudaMemcpyHostToDevice));
            require(!validate(b),"missed signed checkpoint damage");
            check(cudaMemcpy(p,&saved,1,cudaMemcpyHostToDevice));
            require(validate(b),"failed signed restoration");
        };
        damage(input+2*size+247);
        damage(input+pair_transform::words-1);
        damage(b.wide);
        damage(b.wide+transform::words-1);
        damage(b.witness+size-1);
    }
};

struct Phase {
    Tables tables;
    State state{tables};
    Signed branch;

    explicit Phase(oriented::Root* roots) : branch{roots,tables.draws} {}

    double audit_both(Boundary& b) {
        const double old_ms = b.audit(state);
        return old_ms+branch.audit(b);
    }

    double prepare(Boundary& b, int phase) {
        // Both inputs were checked before the fresh common table was drawn.
        const double draw = draw_table(tables);
        const double old_ms = wall_ms([&] {
            auto& paired = state.paired;
            dither_refresh::launch(paired.input,paired.parity,tables.draws,paired.work,paired.next);
            check(cudaGetLastError());
        });
        std::swap(state.paired.input,state.paired.work);
        std::swap(state.paired.parity,state.paired.next);
        const double signed_ms = wall_ms([&] {
            pair_refresh::launch(branch.input,nullptr,tables.draws,branch.work,nullptr);
            check(cudaGetLastError());
        });
        std::swap(branch.input,branch.work);
        audit_both(b);
        if (phase>=0) {
            std::printf("READY %d %.7f %.7f %.7f\n",phase,draw,old_ms,signed_ms);
        }
        return draw+std::max(old_ms,signed_ms);
    }

    void advance(W bits, int count) {
        state.advance(bits,count);
        tail_trial::advance(branch,bits,count);
    }

    void measure(Boundary& b, int phase, int block) {
        const Block plan(phase,block);
        const bool signed_first = (block==1 || block==2)^phase^DITHER_REVERSE;
        const double six = plan.measure(state.six);
        double original, revised, left, right;
        if (signed_first) {
            revised = plan.measure(branch);
            original = plan.measure(state.paired);
            b.reference.read(state.six);
            right = branch.audit(b);
            left = b.audit(state);
        } else {
            original = plan.measure(state.paired);
            revised = plan.measure(branch);
            left = b.audit(state);
            right = branch.audit(b);
        }
        std::printf("MATCH %d %d %d %d %d %.7f %.7f %.7f %.7f %.7f\n",
                    block,phase,int(signed_first),plan.count,plan.triples,six,original,revised,left,right);
    }
};

void run() {
    namespace kernels = pair_transform::detail;
    resource(0,kernels::columns<false>,512);
    resource(1,kernels::columns<true>,512);
    resource(2,kernels::middle,256);
    resource(3,pair_carry::carry<true,1>,256);
    resource(4,pair_carry::carry<true,3>,256);
    auto* roots = allocate<oriented::Root>(pair_transform::pitch*pair_transform::fields);
    {
        const auto host = pair_transform::roots();
        check(cudaMemcpy(roots,host.data(),host.size()*sizeof(oriented::Root),cudaMemcpyHostToDevice));
    }
    Phase mixed(roots), plain(roots);
    Boundary b;
    mixed.branch.seed();
    const double seed = mixed.audit_both(b);
    const double refresh = mixed.prepare(b,-1);
    mixed.advance(prefix.first>>1,27);
    const double step27 = mixed.audit_both(b);
    const auto before = b.exported;
    mixed.advance(prefix.first,1);
    const double step28 = mixed.audit_both(b);
    require(verify_prefix(before.data(),b.exported.data()),"GMP prefix failed");
    mixed.branch.controls(b);
    b.audit(mixed.state);
    b.controls(mixed.state);
    plain.state.copy(mixed.state);
    check(cudaMemcpy(plain.branch.input,mixed.branch.input,bytes,cudaMemcpyDeviceToDevice));
    plain.audit_both(b);
    std::printf("START %08X GMP 0 27 28 DAMAGE 11 %zu %.7f %.7f %.7f %.7f\n",
                prefix.first,table_bytes,seed,step27,step28,refresh);
    mixed.prepare(b,0);
    plain.prepare(b,1);
    for (int block=0; block<4; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            (phase ? plain : mixed).measure(b,phase,block);
        }
    }
    check(cudaFree(roots));
}
} // namespace pair_trial

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W 3\n",device.name,device.major,device.minor,quartet_radix::D);
    pair_trial::run();
    std::puts("PASS TRANSITION");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
