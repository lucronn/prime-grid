// Included inside pair_trial after the three-arm setup and image checks.
#include "gfn_warp_sensor.cuh"

void check_arm(U* current, U* saved, U* alarm, const char* message) {
    check_image({current,current,current},{saved,saved,saved},alarm,message);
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
    if (round==0) {
        check_arm(start.vector,start.octet,boundary.alarm,"unmatched starting images");
        boundary.reference.read(current.six);
    }
    double rates[2] = {};
    for (int slot=0; slot<2; ++slot) {
        const int arm = first^slot;
        // Shallow copy the four pointers so both arms use the same buffers.
        Signed engine = current.octet;
        if (arm) engine.roots = current.vector.roots;
        U* initial = arm ? start.vector : start.octet;
        U* expected = arm ? finish.vector : finish.octet;
        auto* measure = arm ? floor_slice : ring_slice;
        check(cudaMemcpy(engine.input,initial,bytes,cudaMemcpyDeviceToDevice));
        check_arm(engine.input,initial,boundary.alarm,"interval restore failed");
        rates[arm] = measure(engine,current.scratch,multipliers.data(),count);
        if (round==0) {
            // A single strict exit can differ from the 24 strict exits in
            // setup. Establish its exact bytes only after a value check.
            engine.audit(boundary);
            if (arm) check(cudaMemcpy(expected,engine.input,bytes,cudaMemcpyDeviceToDevice));
        }
        check_arm(engine.input,expected,boundary.alarm,"continuous interval mismatch");
    }
    std::printf("INTERVAL %d %d %.7f %.7f\n",first,count,rates[0],rates[1]);
    std::printf("MATCH %d %d\n",round,phase);
}
