#define main single_square_and_controls
#ifdef BLOCKED
#include "blocked/measure.mm"
#else
#include "measure.mm"
#endif
#undef main

int main(int argc, char** argv) {
    @autoreleasepool {
        try {
            check(argc==3,"expected two GMP inputs");
            Host host;
            Square test(host);
            auto input = values::load(argv[1]);
            const auto expected = importCheckpoint(argv[2]);
            check(values::asNumber(input)==importCheckpoint(argv[1]),"bad input decoding");
            test.reset(input);
            // The last two stages are always the CRT and final carry.
            constexpr size_t stages = std::size(test.transforms)*std::size(test.transforms[0])+2;
            auto group = [&]{
                test.host.run([&](Encoder encoder){
                    for (int j=0;j<8;++j)
                        for (unsigned i=0;i<stages;++i) test.stage(encoder,i);
                });
            };
            group();
            test.guard();
            test.reset(input);
            std::puts("PASS warmup");
            const auto start = Clock::now();
            for (int repeat=0;repeat<8;++repeat) group();
            const auto wall = std::chrono::duration<double,std::milli>(Clock::now()-start);
            test.guard();
            check(test.result()==expected,"GMP mismatch");
            std::printf("PASS 64 GMP %.8f\n",wall.count()/64);
            return 0;
        } catch (const std::exception& error) {
            std::fprintf(stderr,"%s\n",error.what());
            return 1;
        }
    }
}
