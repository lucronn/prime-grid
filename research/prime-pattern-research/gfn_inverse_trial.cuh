// Included inside pair_trial after the existing signed engine declaration.
struct Scaled : Signed {
    void step(U multiplier) {
        namespace kernels = pair_transform::detail;
        const dim3 grid(256,pair_transform::fields);
        kernels::columns<false><<<grid,512>>>(work,input,roots);
        kernels::middle<<<dim3(512,pair_transform::fields),256>>>(work,roots);
        kernels::columns<true,true><<<grid,512>>>(work,work,roots);
        scale_carry::launch<true>(work,nullptr,draws,input,nullptr,multiplier);
        check(cudaGetLastError());
    }
};

struct Phase {
    Tables tables;
    State state{tables};
    Signed rounded;
    Scaled scaled;

    explicit Phase(pair_transform::Bank* roots) :
        rounded{roots,tables.draws}, scaled{{roots,tables.draws}} {}

    void audit(Boundary& b, int interval, int block) {
        // Read the independent reference first, then validate each signed image.
        const double original = b.audit(state);
        const double prior = rounded.audit(b);
        const double current = scaled.audit(b);
        std::printf("EXPORT %d %d %.7f %.7f %.7f\n",interval,block,original,prior,current);
    }

    void prepare(Boundary& b, int interval) {
        const double draw = draw_table(tables);
        auto& engine = state.paired;
        const double original = wall_ms([&] {
            dither_refresh::launch(engine.input,engine.parity,tables.draws,engine.work,engine.next);
            check(cudaGetLastError());
        });
        std::swap(engine.input,engine.work);
        std::swap(engine.parity,engine.next);
        const auto refresh = [&](Signed& branch) {
            const double time = wall_ms([&] {
                pair_refresh::launch(branch.input,nullptr,tables.draws,branch.work,nullptr);
                check(cudaGetLastError());
            });
            std::swap(branch.input,branch.work);
            return time;
        };
        const double prior = refresh(rounded);
        const double current = refresh(scaled);
        std::printf("DRAW %d %.7f %.7f %.7f %.7f\n",interval,draw,original,prior,current);
        audit(b,interval,-1);
    }

    void advance(W bits, int count) {
        state.advance(bits,count);
        tail_trial::advance(rounded,bits,count);
        tail_trial::advance(scaled,bits,count);
    }

    void measure(Boundary& b, int interval, int block) {
        const int phase = interval==1;
        const Block plan(phase,block);
        const double six = plan.measure(state.six);
        std::printf("BLOCK %d %d %d %d %.7f\n",interval,block,plan.count,plan.triples,six);
        // Each arm visits each slot twice. Reverse the order of slices
        // in alternating blocks, in the continuation, and on the other base.
        constexpr int orders[6][3] = {{0,1,2},{2,1,0},{1,2,0},{0,2,1},{2,0,1},{1,0,2}};
        const bool reverse = (block&1)^phase^(interval==2)^DITHER_REVERSE;
        int start = 0;
        for (int slice=0; slice<6; ++slice) {
            const int count = slice==5 ? plan.count-start : plan.count/6;
            const int row = reverse ? 5-slice : slice;
            const auto measure_slice = [&](auto& engine) {
                return elapsed([&] {
                    for (int i=start; i<start+count; ++i) engine.step(plan.multiplier[i]);
                },count);
            };
            double times[3] = {};
            for (int arm : orders[row]) {
                if (arm==0) times[arm] = measure_slice(state.paired);
                if (arm==1) times[arm] = measure_slice(rounded);
                if (arm==2) times[arm] = measure_slice(scaled);
            }
            std::printf("SLICE %d %d %d %.7f %.7f %.7f\n",slice,row,count,
                        times[0],times[1],times[2]);
            start += count;
        }
        require(start==plan.count,"incomplete slice schedule");
        audit(b,interval,block);
    }
};

void run() {
    namespace kernels = pair_transform::detail;
    resource(0,kernels::columns<false>,512);
    resource(1,kernels::columns<true>,512);
    resource(2,kernels::middle,256);
    resource(3,pair_carry::carry<true,1>,256);
    resource(4,pair_carry::carry<true,3>,256);
    resource(5,kernels::columns<true,true>,512);
    resource(6,scale_carry::carry<true,1>,256);
    resource(7,scale_carry::carry<true,3>,256);
    auto* roots = allocate<pair_transform::Bank>(pair_transform::fields);
    {
        const auto host = pair_transform::roots();
        check(cudaMemcpy(roots,host.data(),host.size()*sizeof(pair_transform::Bank),cudaMemcpyHostToDevice));
    }
    Phase mixed(roots), plain(roots);
    Boundary b;
    mixed.rounded.seed();
    mixed.scaled.seed();
    mixed.audit(b,-1,0);
    mixed.prepare(b,-1);
    mixed.advance(prefix.first>>1,27);
    mixed.audit(b,-1,27);
    const auto before = b.exported;
    mixed.advance(prefix.first,1);
    mixed.audit(b,-1,28);
    require(verify_prefix(before.data(),b.exported.data()),"GMP prefix failed");
    mixed.scaled.controls(b);
    mixed.rounded.audit(b);
    mixed.rounded.controls(b);
    b.audit(mixed.state);
    b.controls(mixed.state);
    plain.state.copy(mixed.state);
    check(cudaMemcpy(plain.rounded.input,mixed.rounded.input,bytes,cudaMemcpyDeviceToDevice));
    check(cudaMemcpy(plain.scaled.input,mixed.scaled.input,bytes,cudaMemcpyDeviceToDevice));
    plain.audit(b,-1,29);
    std::printf("START %08X GMP 0 27 28 DAMAGE 16 %zu\n",prefix.first,table_bytes);
    mixed.prepare(b,0);
    plain.prepare(b,1);
    for (int block=0; block<4; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            (phase ? plain : mixed).measure(b,phase,block);
        }
    }
    mixed.prepare(b,2);
    for (int block=4; block<8; ++block) mixed.measure(b,2,block);
    check(cudaFree(roots));
}
