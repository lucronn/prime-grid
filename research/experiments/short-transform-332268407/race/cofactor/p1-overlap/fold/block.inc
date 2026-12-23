#include "Fold.h"

// Single non-resumable block for the short B1=10000 search. Any failed
// check throws before a stage-two input is supplied.
struct CheckedBlock {
    Gpu& gpu;

    PM1Result run(const Words& power) {
        const Fold plan(power);
        gpu.writeIn(gpu.bufData, Fold::seed(plan.head,wordCount));
        gpu.writeIn(gpu.bufCheck, Fold::seed(plan.head+plan.h,wordCount));
        auto lead = Gpu::LEAD_NONE;
        gpu.wantROE = 0;
        for (u32 k = Fold::prefix+1; k <= Fold::bits; ++k) {
            if (k == 40) gpu.wantROE = 2000;
            const bool snapshotDue = k >= 27 && k <= 30;
            const bool boundary = (k-Fold::prefix)%Fold::length == 0;
            auto out = gpu.useLongCarry || snapshotDue || k==Fold::bits
                       ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufData,gpu.bufData,lead,out,pm1::testBit(power,Fold::bits-k));
            lead = out;
            if (snapshotDue) snapshot(k,gpu.readData());
            if (boundary && k != Fold::bits) {
                gpu.modMul(gpu.bufCheck,gpu.bufData,lead);
                lead = Gpu::LEAD_MIDDLE;
                gpu.queue.finish();
            }
        }
        // D*x_final must equal D^(2^128) * 3^r. The remainder fits entirely
        // into the multiply-by-three flags of the check's 128 squarings.
        gpu.bufStage << gpu.bufCheck;
        gpu.modMul(gpu.bufStage,gpu.bufData);
        lead = Gpu::LEAD_NONE;
        for (u32 i = Fold::length; i-- > 0;) {
            auto out = gpu.useLongCarry || i==0 ? Gpu::LEAD_NONE : Gpu::LEAD_WIDTH;
            gpu.square(gpu.bufCheck,gpu.bufCheck,lead,out,pm1::testBit(plan.remainder,i));
            lead = out;
        }
        auto left = gpu.readAndCompress(gpu.bufStage);
        auto right = gpu.readCheck();
        validate(left);
        if (left != right) throw std::runtime_error("folded product check failed");
        auto final = gpu.readData();
        validate(final);
        std::printf("FOLD OK %u %u %u %u %016llx\n",Fold::bits,Fold::length,Fold::chunks,plan.h,
                    static_cast<unsigned long long>(res64(final)));
        return {std::move(final),0,0};
    }
};
