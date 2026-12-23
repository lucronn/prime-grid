// Included after the reference phase and its bitwise image checks.
void four_way(Phase& current, const Block& plan, Boundary& boundary,
              SoakImage start, SoakImage finish, int round, int phase) {
    const auto check_all = [&](SoakImage expected) {
        check_image(live_image(current),expected,boundary.alarm,"octet replay mismatch");
        SoakImage reversed{current.vector.input,current.duplicate.input,current.octet.input};
        check_image(reversed,expected,boundary.alarm,"cross-engine mismatch");
    };
    copy_image(live_image(current),start);
    check(cudaMemcpy(current.duplicate.input,start.paired,bytes,cudaMemcpyDeviceToDevice));
    check_all(start);

    constexpr int orders[4][4] = {{0,1,3,2},{1,2,0,3},{2,3,1,0},{3,0,2,1}};
    const int offset = round/2+2*(round%2)+phase+DITHER_REVERSE;
    const int direction = (phase^DITHER_REVERSE) ? 3 : 1;
    const int count = plan.count/12;
    require(count*12==plan.count,"unequal timing slices");
    std::printf("REPLAY %d %d %d %d\n",round,phase,plan.count,plan.triples);
    for (int part=0; part<12; ++part) {
        const int row = (offset+direction*part)%4;
        const auto measure = [&](auto& engine) {
            return elapsed([&] {
                for (int i=part*count; i<(part+1)*count; ++i) engine.step(plan.multiplier[i]);
            },count);
        };
        double rates[4] = {};
        for (int arm : orders[row]) {
            switch (arm) {
                case 0: rates[arm] = measure(current.octet); break;
                case 1: rates[arm] = measure(current.paired); break;
                case 2: rates[arm] = measure(current.vector); break;
                case 3: rates[arm] = measure(current.duplicate); break;
            }
        }
        std::printf("CROSS %d %d %d %.7f %.7f %.7f %.7f\n",part,row,count,
                    rates[0],rates[1],rates[2],rates[3]);
    }
    check_all(finish);
    std::printf("MATCH %d %d\n",round,phase);
}
