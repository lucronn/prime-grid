// Include after the original Wave wrapper and its grouped specialization.
#include "gfn_warp_sensor.cuh"

void same_fourth(const Result& original, const Result& grouped) {
    require(original==grouped && original.checks==grouped.checks,
            "different fourth-power results");
}

void controls_trio(Screen& screen, Wave& wave, Grouped& grouped) {
    static_assert(sizeof(controls)/sizeof(Control)==14 && sizeof(samples)/sizeof(W)==14);
    U index = 0;
    for (const Control& control : controls) {
        const W start = W(1)<<(control.bits-23);
        screen.run(control.bits,start,width,1,control);
        const U b = control.bits==41 ? 45 : control.bits+2;
        const W t = control.bits==41 ? W(1)<<20 : start;
        const Result old = wave.run(b,t,width,samples[index]);
        const Result current = grouped.run(b,t,width,samples[index]);
        same_fourth(old,current);
        ++index;
    }
}

void trial() {
    const auto begin = Clock::now();
    cudaDeviceProp device{};
    check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d\n",device.name,device.major,device.minor);
    resources("gate",gate,256);
    resources("fingerprint",fingerprint::screen,threads);
    resources("four_gate",four_gate::gate,256);
    resources("four_wave",four_wave::screen<320>,threads);
    resources("grouped",grouped_wave::screen<320>,threads);
    Screen screen;
    Wave wave;
    Grouped grouped;
    GpuSensor sensor;
    std::printf("SETUP %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());

    controls_trio(screen,wave,grouped);
    constexpr W warm = W(3)<<57;
    screen.run(81,warm,large,1);
    const Result old = wave.run(83,warm,large);
    const Result current = grouped.run(83,warm,large);
    same_fourth(old,current);

    U index = 0;
    for (const Window& window : windows) {
        require(window.first<=1,"invalid order bit");
        const U u = index%4<2 ? 1 : 2;
        const U order[] = {0,u,3-u,0};
        Result first[3];
        sensor.sample(index,0);
        for (U j=0; j<6; ++j) {
            const U arm = order[window.first+(j<3 ? j : 5-j)];
            Result result;
            if (arm==0) result = screen.run(window.bits,window.start,large,1);
            if (arm==1) result = wave.run(window.bits+2,window.start,large);
            if (arm==2) result = grouped.run(window.bits+2,window.start,large);
            if (j<3) first[arm] = std::move(result);
            else require(result==first[arm] && result.checks==first[arm].checks,
                         "screen repeat mismatch");
        }
        sensor.sample(index,1);
        same_fourth(first[1],first[2]);
        ++index;
    }
    require(index==16,"missing windows");
    std::printf("WALL %.9f\n",std::chrono::duration<double>(Clock::now()-begin).count());
}
