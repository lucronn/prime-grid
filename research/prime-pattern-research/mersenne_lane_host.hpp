#pragma once

#include "cuda/cudawrap.h"

// Owned by the 10M Gpu, constructed before graph capture. All module handles,
// arguments and the nonblocking PRPLL stream stay stable across graph replays.
class M19Resident {
    static constexpr unsigned length = 1u << 17;
    static constexpr unsigned pairs = 5 * length;
    static constexpr unsigned planeStride = 5u << 20;
    static_assert(5*pairs <= planeStride);

    static CudaModule compile() {
        const auto images = NvrtcProgram::compileImages(R"m19cuda(
@DEVICE@
)m19cuda", "lane.cu", {"--std=c++17", "--gpu-architecture=sm_75", "-default-device"});
        return CudaModule(images.cubin.empty() ? images.ptx : images.cubin, "lane.cu");
    }

    // The lower 20 MiB of bufCarry is the live WMUL=2 carry shuttle.
    // Each upper plane contains M low limbs immediately followed by M bytes.
    struct PlaneArgs {
        CUdeviceptr low, high;
        explicit PlaneArgs(CUdeviceptr p) : low(p), high(p + 4*pairs) {}
    };
    static_assert(sizeof(PlaneArgs) == 16);
    CUstream stream;
    PlaneArgs x, inverse, scratch, y;
    CudaModule module = compile();
    CudaBuffer powers{length*sizeof(u64)};
    CudaKernelLauncher packWords{module.getFunction("m19Pack"), "m19Pack", 128};
    CudaKernelLauncher forward1{module.getFunction("m19Forward1"), "m19Forward1", 512};
    CudaKernelLauncher forward2{module.getFunction("m19Forward2"), "m19Forward2", 512};
    CudaKernelLauncher square{module.getFunction("m19Square"), "m19Square", 128};
    CudaKernelLauncher product{module.getFunction("m19Product"), "m19Product", 128};
    CudaKernelLauncher inverse1{module.getFunction("m19Inverse1"), "m19Inverse1", 512};
    CudaKernelLauncher inverse2{module.getFunction("m19Inverse2"), "m19Inverse2", 512};

    void launch(CudaKernelLauncher& kernel, PlaneArgs input, PlaneArgs output, unsigned blocks) {
        CUdeviceptr table = powers.get();
        void* params[] = {&input, &output, &table};
        kernel.launch(stream, blocks, params);
    }

public:
    M19Resident(CUstream stream, CUdeviceptr carry)
        : stream(stream), x(carry + 4*planeStride), inverse(carry + 5*planeStride),
          scratch(carry + 6*planeStride), y(carry + 7*planeStride) {
        constexpr u64 p = 524287;
        std::vector<u32> table(2*length);
        u64 a = 1, b = 0;
        for (unsigned k = 0; k < length; ++k) {
            table[2*k] = u32(a);
            table[2*k+1] = u32(b);
            const u64 next = (a*227330 + p*p - b*479828) % p;
            b = (a*479828 + b*227330) % p;
            a = next;
        }
        if (a != 1 || b != 0 || table[length/4] != p-512 || table[length/4+1] != p-512)
            throw std::runtime_error("incorrect M19 eighth root");
        powers.writeSync(table.data(), powers.size());
    }

    void pack(CUdeviceptr words, bool second) {
        PlaneArgs dest = second ? y : x;
        void* params[] = {&words, &dest};
        packWords.launch(stream, pairs/128, params);
    }

    void transform(bool unequal) {
        constexpr unsigned blocks = pairs/(512*8);
        launch(forward1, x, scratch, blocks);
        launch(forward2, scratch, inverse, blocks);
        if (unequal) {
            launch(forward1, y, scratch, blocks);
            launch(forward2, scratch, y, blocks);
        }
        launch(unequal ? product : square, inverse, y, length/(2*128)+1);
        launch(inverse1, inverse, scratch, blocks);
        launch(inverse2, scratch, inverse, blocks);
    }
};
