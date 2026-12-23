#include "inputs.h"

// This replay is a control, separate from the checkpoint writer.
struct CheckedBlock {
    static constexpr unsigned lanes = (1u << 23) / 16;
    Gpu& gpu;
    Buffer<u32> a{nullptr,&gpu.queue,lanes};
    Buffer<u32> b{nullptr,&gpu.queue,lanes};
    Buffer<u32> off{nullptr,&gpu.queue,lanes};
    Buffer<u32> stats{nullptr,&gpu.queue,2};

    void run(bool correct) {
        if (gpu.useLongCarry || gpu.wantROE) throw std::runtime_error("unexpected carry path");
        auto& x = gpu.bufData;
        auto& d = gpu.bufCheck;
        fs::path origin = "../../idle-stream";
        fs::path cpu = "../../cpu-dwt/checked-15607";
        gpu.writeIn(x,loadValue(origin/"gmp-15543.bin"));
        gpu.writeIn(d,loadValue(origin/"gmp-product-15543.bin"));
        off.write(std::vector<u32>(lanes,1u<<16));
        stats.zero();
        gpu.kfftP.setFixedArgs(3,a);
        gpu.queue.finish();
        auto lead = Gpu::LEAD_NONE;
        auto begin = Clock::now();
        for (unsigned i=0; i<64; ++i) {
            bool last = i==63;
            auto& prior = !correct ? off : (i%2 ? b : a);
            auto& next = i%2 ? a : b;
            if (last) gpu.kCarryA.setFixedArgs(5,prior,stats);
            else gpu.kCarryFused.setFixedArgs(8,prior,next,stats);
            auto out = last ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(x,x,lead,out);
            lead = out;
            if (i%8==7) {
                gpu.queue.finish();
                auto elapsed=std::chrono::duration<double,std::milli>(Clock::now()-begin);
                std::printf("SAMPLE %u %.5f corrections=%u\n",i/8,elapsed.count()/8,stats.read(1)[0]);
                begin=Clock::now();
            }
        }
        auto actual = gpu.readData();
        auto reference = loadValue(cpu/"end-x.bin");
        if (!correct) {
            std::printf("UNCORRECTED MATCH %d\n",int(actual==reference));
            return;
        }
        expect(actual,reference,"64 squares vs CPU");
        gpu.kCarryA.setFixedArgs(5,off,stats);
        gpu.modMul(d,x);
        expect(gpu.readCheck(),loadValue(cpu/"end-d.bin"),"product vs CPU");
    }
};

int main(int argc, char** argv) try {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    if (argc!=3) throw std::invalid_argument("expected shape and parity or off");
    std::string mode=argv[2];
    if (mode!="parity" && mode!="off") throw std::invalid_argument("invalid mode");
    Args args;
    args.proofResultDir=args.proofToVerifyDir=args.cacheDir=".";
    args.setDefaults();
    Context context(getDevice(args.device));
    Background background;
    TrigBufCache cache(&context);
    GpuCommon shared{&context,&args,&cache,&background};
    const FFTConfig plan{argv[1]};
    if (plan.shape.size()!=(1u<<23) || plan.shape.fft_type!=FFT3161)
        throw std::invalid_argument("expected 8M M31/M61");
    auto gpu=Gpu::make(exponent,shared,plan);
    CheckedBlock trial{*gpu};
    trial.run(mode=="parity");
    return 0;
} catch (const std::exception &err) {
    std::fprintf(stderr,"%s\n",err.what());
    return 1;
} catch (const std::string &err) {
    std::fprintf(stderr,"%s\n",err.c_str());
    return 1;
} catch (const char *err) {
    std::fprintf(stderr,"%s\n",err);
    return 1;
}
