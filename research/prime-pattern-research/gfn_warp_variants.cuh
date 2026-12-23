// Included in pair_trial after Signed. All arms keep the same signed image ABI.
struct Dense : Signed {
    void step(U multiplier) {
        pair_transform::square(input,work,roots);
        dense_carry::launch<false>(work,nullptr,draws,input,nullptr,multiplier);
        check(cudaGetLastError());
    }
};

struct Quartet : Signed {
    void step(U multiplier) {
        namespace kernels = pair_transform::warp_detail;
        const dim3 grid(256,pair_transform::fields);
        kernels::columns<false><<<grid,512>>>(work,input,roots);
        kernels::middle<<<dim3(512,pair_transform::fields),256>>>(work,roots);
        kernels::columns<true><<<grid,512>>>(work,work,roots);
        quad_carry::launch<true>(work,nullptr,draws,input,nullptr,multiplier);
        check(cudaGetLastError());
    }
};

struct Phase {
    Tables tables;
    tail_trial::Variant<2> six;
    Dense dense;
    Signed paired;
    Quartet quartet;

    Phase(pair_transform::Bank* roots, pair_transform::Bank* quad_roots) :
        dense{{roots,tables.draws}}, paired{roots,tables.draws}, quartet{{quad_roots,tables.draws}} {}

    void audit(Boundary& b, int interval, int block) {
        b.reference.read(six);
        const double first = dense.audit(b);
        const double control = paired.audit(b);
        const double third = quartet.audit(b);
        std::printf("EXPORT %d %d %.7f %.7f %.7f\n",interval,block,first,control,third);
    }

    void prepare(Boundary& b, int interval) {
        const double draw = draw_table(tables);
        const auto refresh = [&](Signed& branch) {
            const double time = wall_ms([&] {
                pair_refresh::launch(branch.input,nullptr,tables.draws,branch.work,nullptr);
                check(cudaGetLastError());
            });
            std::swap(branch.input,branch.work);
            return time;
        };
        const double first = refresh(dense);
        const double control = refresh(paired);
        const double third = refresh(quartet);
        std::printf("DRAW %d %.7f %.7f %.7f %.7f\n",interval,draw,first,control,third);
        audit(b,interval,-1);
    }

    void advance(W bits, int count) {
        tail_trial::advance(six,bits,count);
        tail_trial::advance(dense,bits,count);
        tail_trial::advance(paired,bits,count);
        tail_trial::advance(quartet,bits,count);
    }

    // Reuse the precise timer and rotated orders of the sustained trial.
    #include "gfn_warp_trial.cuh"
};

#include "gfn_warp_soak.cuh"

// Both images are independently checked forks of the same step-28 inputs.
// Test the three mismatch bits individually and restore each altered word.
void image_controls(SoakImage actual, SoakImage expected, U* alarm) {
    check_image(actual,expected,alarm,"unequal step-28 copies");
    const auto damage = [&](U* pointer, U bit) {
        U saved;
        check(cudaMemcpy(&saved,pointer,sizeof(U),cudaMemcpyDeviceToHost));
        const U changed = saved^1u;
        check(cudaMemcpy(pointer,&changed,sizeof(U),cudaMemcpyHostToDevice));
        check_image(actual,expected,alarm,"wrong image mismatch alarm",bit);
        check(cudaMemcpy(pointer,&saved,sizeof(U),cudaMemcpyHostToDevice));
        check_image(actual,expected,alarm,"failed image restoration");
    };
    damage(actual.dense,1u);
    damage(actual.paired+5*size+247,2u);
    damage(actual.quartet+pair_transform::words-1,4u);
}

void run() {
    namespace kernels = pair_transform::detail;
    namespace revised = pair_transform::warp_detail;
    resource(0,kernels::columns<false>,512);
    resource(1,kernels::columns<true>,512);
    resource(2,kernels::middle,256);
    resource(3,pair_carry::carry<true,1>,256);
    resource(4,pair_carry::carry<true,3>,256);
    resource(5,revised::columns<false>,512);
    resource(6,revised::columns<true>,512);
    resource(7,revised::middle,256);
    resource(8,dense_carry::carry<false,1>,256);
    resource(9,dense_carry::carry<false,3>,256);
    resource(10,quad_carry::carry<true,1>,256);
    resource(11,quad_carry::carry<true,3>,256);

    using Bank = pair_transform::Bank;
    constexpr int fields = pair_transform::fields;
    auto* roots = allocate<Bank>(fields);
    auto* quad_roots = allocate<Bank>(fields);
    {
        std::vector<Bank> host(fields);
        for (int j=0; j<fields; ++j) kernels::make_roots(&host[j],oriented::primes[j]);
        check(cudaMemcpy(roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
        for (int j=0; j<fields; ++j) revised::make_roots(&host[j],oriented::primes[j]);
        check(cudaMemcpy(quad_roots,host.data(),fields*sizeof(Bank),cudaMemcpyHostToDevice));
    }
    Phase mixed(roots,quad_roots), plain(roots,quad_roots);
    Boundary b;
    mixed.dense.seed();
    mixed.paired.seed();
    mixed.quartet.seed();
    mixed.audit(b,-1,0);
    mixed.prepare(b,-1);
    mixed.advance(prefix.first>>1,27);
    mixed.audit(b,-1,27);
    const auto before = b.exported;
    mixed.advance(prefix.first,1);
    mixed.audit(b,-1,28);
    require(verify_prefix(before.data(),b.exported.data()),"GMP prefix failed");

    // Every corruption test uses that arm's own validated export and witness.
    mixed.quartet.controls(b);
    mixed.paired.audit(b);
    mixed.paired.controls(b);
    mixed.dense.audit(b);
    mixed.dense.controls(b);
    check(cudaMemcpy(plain.six.input,mixed.six.input,wide_bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(plain.six.parity,mixed.six.parity,transform::size,cudaMemcpyDeviceToDevice));
    copy_image(live_image(plain),live_image(mixed));
    plain.audit(b,-1,29);
    image_controls(live_image(plain),live_image(mixed),b.alarm);
    std::printf("START %08X GMP 0 27 28 DAMAGE 18 %zu\n",prefix.first,table_bytes);
    mixed.prepare(b,0);
    plain.prepare(b,1);
    soak(mixed,plain,b);
    check(cudaFree(quad_roots));
    check(cudaFree(roots));
}
