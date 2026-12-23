// Keep the two column kernels fixed and vary the center calculation.
template<class Middle, int Occupancy>
double measure(Engine<Compressed>& engine, const typename Middle::Root* roots, W bits) {
    engine.events.mark(0);
    for (int i=63; i>=0; --i) {
        columns<Compressed,false><<<dim3(512,fields),512>>>(engine.work,engine.input,engine.table);
        middle<Middle,Occupancy><<<dim3(1024,fields),256>>>(engine.work,roots);
        columns<Compressed,true><<<dim3(512,fields),512>>>(engine.work,engine.work,engine.table);
        packed_carry(engine.work,engine.input,((bits>>i)&1) ? 11 : 1);
        check(cudaGetLastError());
    }
    engine.events.mark(4);
    engine.events.sync(4);
    return engine.events.ms(0,4)/64;
}

double time_mode(int mode, Engine<Compressed>& engine, const Engine<Shoup>& full, W bits) {
    switch (mode) {
        case 0: return measure<Compressed,2>(engine,engine.table,bits);
        case 1: return measure<Shoup,2>(engine,full.table,bits);
        case 2: return measure<Compressed,3>(engine,engine.table,bits);
        case 3: return measure<Shoup,3>(engine,full.table,bits);
        case 4: return measure<Compressed,4>(engine,engine.table,bits);
        case 5: return measure<Shoup,4>(engine,full.table,bits);
        default: throw std::runtime_error("bad timing mode");
    }
}

void benchmark() {
    Coefficients weights[fields];
    for (int i=0;i<fields;++i) weights[i]=constants(primes[i],fifths[i]);
    check(cudaMemcpyToSymbol(moduli,primes,sizeof(primes)));
    check(cudaMemcpyToSymbol(fifth_weights,weights,sizeof(weights)));
    Engine<Shoup> full;
    Engine<Compressed> small;
    std::vector<U> x(words),y(words),previous(words);
    const size_t bytes=words*sizeof(U);
    auto state=[&](int index) {
        std::printf("agree %d %u %u %u\n",index,x[0],x[size/2],x[words-1]);
    };
    auto compare=[&](int index) {
        check(cudaMemcpy(x.data(),full.input,bytes,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(y.data(),small.input,bytes,cudaMemcpyDeviceToHost));
        if (x!=y) throw std::runtime_error("prefix comparison failed");
        state(index);
    };
    auto next=[&](bool bit) { full.step(bit); small.step(bit); };
    for (int i=27;i>=2;--i) next((head>>i)&1);
    compare(26);
    previous=x;
    next((head>>1)&1);
    compare(27);
    verify_prefix(previous.data(),x.data());
    next(head&1);
    compare(28);
    std::puts("done prefix");

    auto block=[&](int round, W bits, int start) {
        // Every mode runs once in each position. The six cyclic relabelings
        // also place every ordered pair of distinct modes next to each other.
        constexpr int order[6]={0,1,5,2,4,3};
        for (int j=0; j<6; ++j) {
            const int mode=(order[j]+round)%6;
            check(cudaMemcpy(small.input,full.input,bytes,cudaMemcpyDeviceToDevice));
            const double ms=time_mode(mode,small,full,bits);
            std::printf("time %d %d %.6f\n",start,mode,ms);
            check(cudaMemcpy(y.data(),small.input,bytes,cudaMemcpyDeviceToHost));
            if (j==0) x=y;
            else if (x!=y) throw std::runtime_error("tuned output mismatch");
        }
        check(cudaMemcpy(full.input,small.input,bytes,cudaMemcpyDeviceToDevice));
        state(start+64);
    };
    for (int i=0; i<6; ++i) block(i,blocks[i],28+64*i);
    previous=x;
    next(true);
    compare(413);
    verify_square(previous.data(),x.data(),11);
    std::puts("done dense");
    // Synthetic suffix samples. The exponent prefix ends at step 413.
    for (int i=0; i<6; ++i) block(i,0,413+64*i);
    std::puts("done suffix");
}
}
