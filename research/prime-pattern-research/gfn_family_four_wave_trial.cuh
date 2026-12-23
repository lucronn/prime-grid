// Included beside Screen in the archived fingerprint trial's anonymous namespace.
struct Wave {
    static_assert(width == four_gate::width && threads == 320 && side == four_wave::side);
    four_wave::Plan plan;
    four_wave::Plan* data = allocate<four_wave::Plan>(1);
    uint4* rows = allocate<uint4>(2696);
    U* counts = allocate<U>(large/width);
    U* used = allocate<U>(1);
    W* positions = allocate<W>(large);
    four_wave::Output* out = allocate<four_wave::Output>(1);
    four_wave::Hit* records = allocate<four_wave::Hit>(capacity);
    Digits* audit = allocate<Digits>(2*side);

    Wave() {
        load_wave(plan);
        const auto strikes = four_gate::mask_rows();
        require(strikes.size()==2696,"unexpected fourth-power sieve size");
        check(cudaMemcpy(rows,strikes.data(),2696*sizeof(uint4),cudaMemcpyHostToDevice));
        check(cudaMemcpy(data,&plan,sizeof(plan),cudaMemcpyHostToDevice));
    }

    // Independent host arithmetic forms 20*(xy)^4 before the final 21 squares.
    void verify_hit(const four_wave::Hit& hit, W start, U length) const {
        require(hit.t>=start && hit.t<start+length && hit.row<side && hit.column<side,
                "fourth-power hit range");
        const Big q = (Big(hit.t)<<24)+1;
        Big v = multiply(plan.x[hit.row],plan.y[hit.column],q);
        v = multiply(v,v,q);
        v = multiply(v,v,q);
        v = multiply(v,20,q);
        for (U s=0; s<21; ++s) v = multiply(v,v,q);
        require(v==q-1,"unverified fourth-power result");
    }

    Result run(U bits, W start, U length, W sample=0) {
        require(length<=large && length%width==0,"invalid fourth-power length");
        const U blocks = length/width;
        four_gate::require_range(start,blocks);
        require((bits==45 && start==(W(1)<<20) && length==width && sample) ||
                (bits>=73 && bits<=85),"unsupported fourth-power band");
        const W low = W(1)<<(bits-25);
        require(start>=low && start+length<=2*low,"invalid fourth-power interval");
        require(!sample || (sample>=start && sample<start+length),"sample outside window");

        const auto begin = Clock::now();
        check(cudaMemset(used,0,sizeof(U)));
        check(cudaMemset(out,0,sizeof(four_wave::Output)));
        if (sample) check(cudaMemset(audit,255,2*side*sizeof(Digits)));
        four_gate::gate<<<blocks,256>>>(rows,2696,start,counts,used,positions,length);
        check(cudaGetLastError());
        U n;
        check(cudaMemcpy(&n,used,sizeof(U),cudaMemcpyDeviceToHost));
        require(n<=length,"fourth-power position overflow");
        if (n) {
            four_wave::screen<320><<<n,threads>>>(positions,data,20,out,records,capacity,sample,audit);
            check(cudaGetLastError());
        }
        four_wave::Output result;
        check(cudaMemcpy(&result,out,sizeof(result),cudaMemcpyDeviceToHost));
        std::vector<U> kept(blocks);
        check(cudaMemcpy(kept.data(),counts,blocks*sizeof(U),cudaMemcpyDeviceToHost));
        require(!result.errors && result.hits<=capacity,"fourth-power chain or hit overflow");
        Result r;
        for (U count : kept) {
            require(count<=width,"invalid fourth-power survivor count");
            r.masked += count;
        }
        r.checks = result.checks;
        require(n<=r.masked && result.hits<=result.checks && result.checks<=W(n)*side*side,
                "invalid fourth-power totals");
        std::vector<four_wave::Hit> triples(result.hits);
        if (result.hits)
            check(cudaMemcpy(triples.data(),records,result.hits*sizeof(four_wave::Hit),
                             cudaMemcpyDeviceToHost));
        for (const auto& hit : triples) {
            verify_hit(hit,start,length);
            r.hits.emplace_back(hit.t,hit.row,hit.column);
        }
        std::sort(r.hits.begin(),r.hits.end());
        require(std::adjacent_find(r.hits.begin(),r.hits.end())==r.hits.end(),
                "duplicate fourth-power hit");
        const double seconds = std::chrono::duration<double>(Clock::now()-begin).count();

        // As for Screen, full pass copies and sample fingerprints are outside the timer.
        r.passes.resize(n);
        if (n) check(cudaMemcpy(r.passes.data(),positions,n*sizeof(W),cudaMemcpyDeviceToHost));
        std::sort(r.passes.begin(),r.passes.end());
        W pass_hash = 0, hit_hash = 0, previous = start-1;
        for (W t : r.passes) {
            require(previous<t && t<start+length,"duplicate or invalid fourth-power pass");
            pass_hash = fold(pass_hash,t);
            previous = t;
        }
        for (auto [t,i,j] : r.hits) {
            require(std::binary_search(r.passes.begin(),r.passes.end(),t),"hit without gate pass");
            hit_hash = fold(fold(fold(hit_hash,t),i),j);
        }
        if (sample) {
            require(n && r.passes.front()==sample,"wrong first fourth-power sample");
            if (bits==45) require(result.hits==461,"shallow fourth-power hit count");
            std::vector<Digits> keys(2*side);
            check(cudaMemcpy(keys.data(),audit,2*side*sizeof(Digits),cudaMemcpyDeviceToHost));
            const Big q = (Big(sample)<<24)+1;
            for (auto key : keys) {
                require((key.a|key.b|key.c)<=progression::mask && key.value()<q,
                        "invalid fourth-power key");
                r.keys = fold(fold(fold(r.keys,key.a),key.b),key.c);
            }
        }
        std::printf("TRIAL %u %llu %u %u %u %u %llu %llu %016llx %016llx %016llx %.9f\n",
                    bits,Print(start),length,1u,r.masked,n,result.checks,result.hits,
                    Print(pass_hash),Print(hit_hash),Print(r.keys),seconds);
        return r;
    }
};

void trial() {
    const auto begin = Clock::now();
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    resources("gate",gate,256);
    resources("fingerprint",fingerprint::screen,threads);
    resources("four_gate",four_gate::gate,256);
    resources("four_wave",four_wave::screen<320>,threads);
    Screen screen;
    Wave wave;
    std::printf("SETUP %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());

    static_assert(sizeof(controls)/sizeof(Control)==14 && sizeof(samples)/sizeof(W)==14);
    U index = 0;
    for (const Control& control : controls) {
        const W start = W(1)<<(control.bits-23);
        screen.run(control.bits,start,width,1,control);
        const bool shallow = control.bits==41;
        wave.run(shallow ? 45 : control.bits+2,shallow ? W(1)<<20 : start,width,samples[index]);
        ++index;
    }
    screen.run(81,W(3)<<57,large,1);
    wave.run(83,W(3)<<57,large);

    // Different moduli yield different pass sets. Check both visits to each arm.
    for (const Window& window : windows) {
        require(window.first<=1,"invalid first arm");
        Result previous[2];
        for (U slot=0; slot<4; ++slot) {
            const U arm = (slot==0 || slot==3) ? window.first : 1-window.first;
            Result result = arm ? wave.run(window.bits+2,window.start,large)
                                : screen.run(window.bits,window.start,large,1);
            if (slot<2) previous[arm] = std::move(result);
            else require(result==previous[arm] && result.checks==previous[arm].checks,
                         "fourth-power comparison repeat mismatch");
        }
    }
    std::printf("WALL %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
}
