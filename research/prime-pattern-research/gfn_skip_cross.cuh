// Both arms reuse the same input, work, scratch and draw addresses.
// Their saved images are distinct encodings of the same mathematical value.
#include "gfn_warp_sensor.cuh"

void check_arm(U* current, U* saved, U* alarm, const char* message,
               uint8_t* parity = nullptr, uint8_t* expected = nullptr) {
    require(bool(parity)==bool(expected),"missing parity image");
    check_image({current,current,current,parity},{saved,saved,saved,expected},alarm,message);
}

void interval_pair(Phase& current, Boundary& boundary, SoakImage start,
                   SoakImage finish, int round, int phase) {
    std::vector<U> multipliers;
    int triples = 0;
    for (int block=0; block<4; ++block) {
        const Block plan(phase,block);
        multipliers.insert(multipliers.end(),plan.multiplier,plan.multiplier+plan.count);
        triples += plan.triples;
    }
    const int count = phase ? 1537 : 1584;
    require(multipliers.size()==std::size_t(count),"incomplete interval");
    constexpr int order[] = {0,1,1,0, 0,1,1,0,1,0,0,1};
    const int first = order[round]^phase^(1-DITHER_REVERSE);
    std::printf("REPLAY %d %d %d %d\n",round,phase,count,triples);
    if (round==0) boundary.reference.read(current.six);

    double rates[2] = {};
    for (int slot=0; slot<2; ++slot) {
        const int arm = first^slot;
        U* initial = arm ? start.vector : start.octet;
        U* expected = arm ? finish.vector : finish.octet;
        U* input = current.octet.input;
        check(cudaMemcpy(input,initial,bytes,cudaMemcpyDeviceToDevice));
        if (arm) {
            // Swaps stay local to this run, including the odd-length plain interval.
            Vector engine = current.vector;
            engine.input = input;
            engine.work = current.octet.work;
            check(cudaMemcpy(engine.parity,start.parity,size,cudaMemcpyDeviceToDevice));
            if (round==0) check(cudaMemset(engine.next,0xff,size));
            check_arm(input,initial,boundary.alarm,"restore failed",engine.parity,start.parity);
            rates[1] = skip_slice(engine,current.scratch,multipliers.data(),count);
            if (round==0) engine.audit(boundary);
            check_arm(input,expected,boundary.alarm,"revised exit mismatch",engine.parity,finish.parity);
        } else {
            check_arm(input,initial,boundary.alarm,"restore failed");
            rates[0] = ring_slice(current.octet,current.scratch,multipliers.data(),count);
            if (round==0) current.octet.audit(boundary);
            check_arm(input,expected,boundary.alarm,"original exit mismatch");
        }
    }
    std::printf("INTERVAL %d %d %.7f %.7f\n",first,count,rates[0],rates[1]);
    std::printf("MATCH %d %d\n",round,phase);
}
