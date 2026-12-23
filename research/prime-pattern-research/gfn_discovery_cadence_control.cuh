#include "gfn_warp_sensor.cuh"

// Included inside pair_trial after the reference images and their checks.
void cadence_group(Phase& current, Boundary& boundary, SoakImage start,
                   SoakImage finish, int round, int phase, GpuSensor& sensor) {
    constexpr char orders[2][6][4] = {
        {"FSV", "SVF", "VFS", "VSF", "FVS", "SFV"},
        {"SFV", "FVS", "VSF", "VFS", "SVF", "FSV"}
    };
    require(round>=0 && round<6 && (phase==0 || phase==1),"invalid cadence group");
    U multipliers[1584];
    int count = 0;
    int triples = 0;
    for (int block=0; block<4; ++block) {
        const Block plan(phase,block);
        require(count+plan.count<=1584,"V interval overflow");
        std::copy_n(plan.multiplier,plan.count,multipliers+count);
        count += plan.count;
        triples += plan.triples;
    }
    require(count==(phase ? 1537 : 1584),"incomplete V reference");

    // V shares its signed image layout with the octet. Check both saved
    // references and keep the restored paired image as a corruption control.
    const auto verify = [&](SoakImage expected, const char* message) {
        SoakImage actual{current.vector.input,current.paired.input,current.vector.input};
        SoakImage reference{expected.octet,start.paired,expected.vector};
        check_image(actual,reference,boundary.alarm,message);
    };
    cadence::begin(round,phase);
    const int group = 2*round+phase;
    for (int slot=0; slot<3; ++slot) {
        const char arm = orders[phase][round][slot];
        sensor.sample(group,slot);
        if (arm!='V') {
            cadence::measure(round,phase,arm);
            continue;
        }
        check(cudaMemcpy(current.vector.input,start.vector,bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(current.paired.input,start.paired,bytes,cudaMemcpyDeviceToDevice));
        verify(start,"V restore mismatch");
        const double before = cadence::clock_ms();
        const double per_step = ring_slice(current.vector,current.scratch,multipliers,count);
        const double after = cadence::clock_ms();
        verify(finish,"V endpoint mismatch");
        std::printf("TIMED %d %d V %d %d %.6f %.6f %.6f\n",round,phase,count,triples,
                    count*per_step,after-before,(before+after)/2);
    }
    sensor.sample(group,3);
}
