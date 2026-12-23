#define main parity_worker_main
#include "equal_worker.h"
#undef main

int main(int argc, char** argv) {
    try {
        if (argc!=3) throw std::invalid_argument("expected two GMP inputs");
        Args args;
        args.proofResultDir = args.proofToVerifyDir = args.cacheDir = ".";
        args.setDefaults();
        Context context(getDevice(args.device));
        Background background;
        TrigBufCache cache(&context);
        GpuCommon shared{&context,&args,&cache,&background};
        const FFTConfig plan{"1:512:8:1K:101"};
        auto gpu = Gpu::make(exponent,shared,plan);
        CheckedBlock worker{*gpu,".",false};
        const auto input = loadValue(argv[1]);
        const auto expected = loadValue(argv[2]);
        worker.prepareReplay();
        auto reset = [&]{
            worker.stats.zero();
            worker.loadReplay(input);
            expect(gpu->readData(),input,"input");
        };
        auto guard = [&]{
            auto counts = worker.stats.read();
            std::printf("PARITY %u %u\n",counts[0],counts[1]);
            if (counts[1]) throw std::runtime_error("coefficient near limit");
        };
        reset();
        worker.replay(8);
        guard();
        reset();
        std::puts("PASS warmup");
        const auto start = Clock::now();
        worker.replay(64);
        const auto wall = std::chrono::duration<double,std::milli>(Clock::now()-start);
        guard();
        expect(gpu->readData(),expected,"residue");
        std::printf("PASS 64 GMP %.8f\n",wall.count()/64);
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr,"%s\n",error.what());
        return 1;
    } catch (const std::string& error) {
        std::fprintf(stderr,"%s\n",error.c_str());
        return 1;
    }
}
