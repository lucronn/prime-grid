// Included after Arm in each namespace of the paired worker.
constexpr int intervals = pairs/2;
static_assert(pairs==8 && warm+intervals*mixed==6364);
static_assert(sizeof(exponent_bits)==6366);

void record(const Arm& arm) {
    for (int i=0; i<=pairs; ++i) {
        const State& cold = arm.saved[i];
        const int step = warm+((i+1)/2)*mixed;
        column_lift::record(step,cold.image.ptr,cold.bits.ptr);
    }
}

#ifdef WARM_PROPOSAL
// Advance unscaled twelve-field arithmetic from literal 3. Each span
// ends at a checkpoint needed for both independently randomized visits.
struct Reference {
    std::vector<U> image[intervals+1];

    void prepare() {
        ordinary_ntt::init();
        Buffer<U> data(12*n);
        Buffer<ordinary_carry::I> work(ordinary_carry::stride*n);
        check(cudaMemset(data.ptr,0,12*n*sizeof(U)));
        const U three = 3;
        for (int j=0; j<12; ++j)
            check(cudaMemcpy(data.ptr+j*n,&three,sizeof(U),cudaMemcpyHostToDevice));

        int step = 0;
        for (int span=0; span<=intervals; ++span) {
            const int end = warm+span*mixed;
            while (step<end) {
                const U multiplier = exponent_bits[++step]=='1' ? 3 : 1;
                ordinary_ntt::square(data.ptr);
                ordinary_carry::decompose<<<n/256,256>>>(data.ptr,work.ptr,multiplier);
                check(cudaGetLastError());
                ordinary_carry::assemble<<<n/256,256>>>(work.ptr,data.ptr);
                check(cudaGetLastError());
            }
            auto& saved = image[span];
            saved.resize(12*n);
            check(cudaMemcpy(saved.data(),data.ptr,saved.size()*sizeof(U),cudaMemcpyDeviceToHost));
        }
        ordinary_ntt::release();
    }

    void verify(const Arm& arm) const {
        std::vector<U> compact(words);
        std::vector<uint8_t> bits(n);
        for (int r=-1; r<pairs; ++r) {
            const int span = r<0 ? 0 : r/2+1;
            const auto& state = arm.saved[r+1];
            const auto& ordinary = image[span];
            require(ordinary.size()==12*n,"missing ordinary image");
            check(cudaMemcpy(compact.data(),state.image.ptr,bytes,cudaMemcpyDeviceToHost));
            check(cudaMemcpy(bits.data(),state.bits.ptr,n,cudaMemcpyDeviceToHost));
            rotated_compare::check(compact.data(),bits.data(),ordinary.data());
            std::printf("VERIFIED %c %d %d %d\n",arm.label,r,warm+span*mixed,n);
        }
    }
};
#endif
