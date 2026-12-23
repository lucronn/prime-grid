// Included once per arm, in separate namespaces with their generated plans.
using namespace timing;
namespace cp = rotated_checkpoint;
namespace segment = parity_segment;
static_assert(pair_transform::size==n && ordinary_constants::length==n);
static_assert(sizeof(exponent_bits)>warm+2*mixed+1 && witness_parity==1);

// Compare against the frozen live source as well as the wide representation.
// Different signed words are equivalent precisely if they differ by a modulus.
__global__ void equivalent(const U* live, const uint8_t* bits,
                           const U* cold, const uint8_t* restored, U* alarm) {
    const int i = blockIdx.x*blockDim.x+threadIdx.x;
    bool ok = bits[i]==restored[i];
    #pragma unroll
    for (int j=0; j<11; ++j) {
        const auto delta = cp::word(live[j*n+i])-cp::word(cold[j*n+i]);
        const int q = cp::active.fields[j];
        ok &= delta==0 || delta==q || delta==-q;
    }
    if (!ok) atomicOr(alarm,1u);
}

struct Arm {
    char label;
    Scratch& s;
    State saved[pairs+1];
    using Bank = pair_transform::Bank;
    Buffer<Bank> banks{11};

    Arm(char name, Scratch& shared) : label(name), s(shared) {
        const double setup = elapsed([&] {
            segment::resources();
            const auto table = pair_transform::roots();
            require(table.size()==11,"incomplete roots");
            check(cudaMemcpy(banks.ptr,table.data(),table.size()*sizeof(Bank),cudaMemcpyHostToDevice));
        });
        std::printf("SETUP %c %.6f\n",label,setup);
    }

    void clear() const {
        check(cudaMemset(s.alarm.ptr,0,sizeof(U)));
    }

    bool clean() const {
        check(cudaGetLastError());
        U status = 1;
        check(cudaMemcpy(&status,s.alarm.ptr,sizeof(U),cudaMemcpyDeviceToHost));
        return status==0;
    }

    bool accepted(const U* image, const uint8_t* parity) const {
        clear();
        cp::verify<<<cp::blocks,cp::threads>>>(image,parity,s.wide.ptr,s.alarm.ptr);
        return clean();
    }

    void publish(const U* image, const uint8_t* parity) const {
        cp::stage<<<cp::blocks,cp::threads>>>(image,s.wide.ptr);
        check(cudaGetLastError());
        require(accepted(image,parity),"rejected publication");
    }

    void restore(State& target, const uint8_t* parity) const {
        cp::recover<<<cp::blocks,cp::threads>>>(s.wide.ptr,target.image.ptr,target.bits.ptr);
        check(cudaGetLastError());
        require(accepted(target.image.ptr,target.bits.ptr),"rejected cold restart");
        equivalent<<<cp::blocks,cp::threads>>>(s.live.image.ptr,parity,target.image.ptr,
                                               target.bits.ptr,s.alarm.ptr);
        require(clean(),"changed checkpoint");
    }

    void upload(const Draws& table) const {
        check(cudaMemcpy(s.draws.ptr,table.data(),n*sizeof(uint16_t),cudaMemcpyHostToDevice));
    }

    segment::Buffers engine() const {
        return {s.live.image.ptr,s.work.ptr,banks.ptr,s.draws.ptr,s.live.bits.ptr,s.other.ptr};
    }

    void start(const Draws& table) {
        upload(table);
        check(cudaMemset(s.live.image.ptr,0,bytes));
        check(cudaMemset(s.live.bits.ptr,0,n));
        for (int j=0; j<11; ++j)
            check(cudaMemcpy(s.live.image.ptr+(j+1)*n-1,&witness[j],sizeof(U),cudaMemcpyHostToDevice));
        check(cudaMemcpy(s.live.bits.ptr+n-1,&witness_parity,1,cudaMemcpyHostToDevice));
        U factors[warm];
        for (int i=0; i<warm; ++i) factors[i] = exponent_bits[i+1]=='1' ? 3 : 1;
        auto live = engine();
        segment::advance(live,factors,warm,true);
        publish(live.input,live.parity);
        restore(saved[0],live.parity);
        std::printf("WARM %c %d\n",label,warm);
    }

    void faults() {
        const auto& source = saved[0];
        publish(source.image.ptr,source.bits.ptr);
        int count = 0;
        const auto damage = [&](auto* item) {
            uint8_t initial;
            check(cudaMemcpy(&initial,item,1,cudaMemcpyDeviceToHost));
            const uint8_t changed = initial^1;
            check(cudaMemcpy(item,&changed,1,cudaMemcpyHostToDevice));
            require(!accepted(source.image.ptr,source.bits.ptr),"missed damage");
            check(cudaMemcpy(item,&initial,1,cudaMemcpyHostToDevice));
            ++count;
        };
        for (int j=0; j<11; ++j) damage(source.image.ptr+j*n+j);
        for (int j=0; j<12; ++j) damage(s.wide.ptr+(j+1)*n-1);
        damage(source.bits.ptr);
        require(accepted(source.image.ptr,source.bits.ptr),"repair failed");
        std::printf("FAULTS %c %d\n",label,count);
    }

    void run(int r, const Draws& table) {
        const int offset = warm+1+(r/2)*mixed;
        const int count = r<4 ? mixed : plain;
        // Both draws start from one verified cold state. The final pair
        // forks into pure squaring after the second mixed interval.
        const State& source = saved[2*(r/2)];
        U factors[mixed];
        int threes = 0;
        for (int i=0; i<count; ++i) {
            const bool triple = r<4 && exponent_bits[offset+i]=='1';
            factors[i] = triple ? 3 : 1;
            threes += triple;
        }
        check(cudaMemset(s.other.ptr,255,n));
        const double refresh = elapsed([&] {
            upload(table);
            clear();
            cp::refresh<<<cp::blocks,cp::threads>>>(source.image.ptr,source.bits.ptr,s.draws.ptr,
                                                    s.live.image.ptr,s.live.bits.ptr,s.alarm.ptr);
            require(clean(),"invalid redraw");
        });
        auto live = engine();
        segment::Event first, last;
        const double begin = clock_ms();
        check(cudaEventRecord(first.handle));
        segment::advance(live,factors,count,true);
        check(cudaEventRecord(last.handle));
        check(cudaEventSynchronize(last.handle));
        const double end = clock_ms();
        float gpu = 0;
        check(cudaEventElapsedTime(&gpu,first.handle,last.handle));
        require(live.input==s.live.image.ptr &&
                live.parity==(count%2 ? s.other.ptr : s.live.bits.ptr),"wrong output owner");
        const double out = elapsed([&] { publish(live.input,live.parity); });
        auto& cold = saved[r+1];
        check(cudaMemset(cold.image.ptr,255,bytes));
        check(cudaMemset(cold.bits.ptr,255,n));
        const double in = elapsed([&] { restore(cold,live.parity); });
        std::printf("TIMED %d %c %d %d %d %.6f %.6f %.6f %.6f %.6f %.6f\n",
                    r,label,offset,count,threes,double(gpu),end-begin,(begin+end)/2,refresh,out,in);
    }

    void verify() const {
        // Run the twelve-field ordinary chain independently from literal 3.
        ordinary_ntt::init();
        Buffer<U> data(12*n);
        Buffer<ordinary_carry::I> work(ordinary_carry::stride*n);
        check(cudaMemset(data.ptr,0,12*n*sizeof(U)));
        const U three = 3;
        for (int j=0; j<12; ++j)
            check(cudaMemcpy(data.ptr+j*n,&three,sizeof(U),cudaMemcpyHostToDevice));
        std::vector<U> ordinary(12*n), compact(words);
        std::vector<uint8_t> bits(n);
        int step = 0;
        for (int r=-1; r<pairs; ++r) {
            const int end = r<0 ? warm : warm+(r/2)*mixed+(r<4 ? mixed : plain);
            while (step<end) {
                ++step;
                const U multiplier = step<=warm+2*mixed && exponent_bits[step]=='1' ? 3 : 1;
                ordinary_ntt::square(data.ptr);
                ordinary_carry::decompose<<<n/256,256>>>(data.ptr,work.ptr,multiplier);
                check(cudaGetLastError());
                ordinary_carry::assemble<<<n/256,256>>>(work.ptr,data.ptr);
                check(cudaGetLastError());
            }
            const auto& state = saved[r+1];
            check(cudaMemcpy(ordinary.data(),data.ptr,ordinary.size()*sizeof(U),cudaMemcpyDeviceToHost));
            check(cudaMemcpy(compact.data(),state.image.ptr,bytes,cudaMemcpyDeviceToHost));
            check(cudaMemcpy(bits.data(),state.bits.ptr,n,cudaMemcpyDeviceToHost));
            rotated_compare::check(compact.data(),bits.data(),ordinary.data());
            std::printf("VERIFIED %c %d %d %d\n",label,r,step,n);
        }
        ordinary_ntt::release();
    }
};
