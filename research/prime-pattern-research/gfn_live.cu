// A bounded prefix of the base-three generalized Fermat proof.
#define GFN_EMBED_ENGINES
#include "gfn_product.cu"
#include "gfn_tail.cu"
#include "gfn_live_io.h"
#include <algorithm>

namespace live {
using namespace gfn;
using live_io::Snapshot;
using Clock = std::chrono::steady_clock;
constexpr int intervals = 4;
constexpr int direct = 5;
constexpr int rows = 2*direct-1;
constexpr int geometric = 6;
constexpr int fresh = 5;
#ifdef GFN_DISCOVERY_TRIAL
constexpr bool discovery = true;
constexpr int ordinary_rows = 2;
#else
constexpr bool discovery = false;
constexpr int ordinary_rows = rows;
#endif
#ifndef GFN_CODED_TRIAL
constexpr bool coded_trial = false;
using Reference = tail_trial::Reference;
constexpr int width = gfn::width;
constexpr U instruction(int i) { return chunk(i); }
constexpr int cached_width[direct] = {4,3,2,4,4};

// Independent MSB-first readings from the GMP and FLINT cross-check.
constexpr U expected[] = {
    48158,12471,21516,58342,14385, 42392,31201,9696,56888,27843,
    33427,23386,60349,56348,7517, 38201,13071,23626,57643,11810
};
#else
constexpr bool coded_trial = true;
using Reference = tail_trial::Variant<2>;
constexpr int width = 20;
constexpr U instruction(int i) { return quartet_schedule::coded_words[i]; }
constexpr int cached_width[direct] = {4,3,3,4,4};
constexpr U expected[] = {
    770531,46932,52798,407601,678279, 647461,921059,552131,534837,744171,
    777665,793949,611219,200540,306706, 732706,747634,965961,381606,817723
};
static_assert(width%12 == 8 && width%5 != 4 && width >= rows);
#endif
constexpr int span = width*transitions;
constexpr int accumulator_count = coded_trial ? geometric+fresh : rows;
static_assert(transitions == 5 && width+(rows-1)*(transitions-1)+3 < 64);
static_assert(sizeof(expected)/sizeof(U) == intervals*transitions);

double elapsed(Clock::time_point begin) {
    check(cudaDeviceSynchronize());
    return std::chrono::duration<double>(Clock::now()-begin).count();
}

struct Instructions {
    U* words_on_device = allocate(intervals*transitions);

    U get(int i) const {
        require(i >= 0 && i < intervals*transitions,"bad instruction offset");
        U word;
        check(cudaMemcpy(&word,words_on_device+i,sizeof(U),cudaMemcpyDeviceToHost));
        return word;
    }

    bool matches() const {
        for (int i=0; i<intervals*transitions; ++i)
            if (get(i) != expected[i]) return false;
        return true;
    }

    void prepare() {
        U values[intervals*transitions];
        for (int i=0; i<intervals*transitions; ++i) values[i] = instruction(i);
        auto upload = [&] {
            check(cudaMemcpy(words_on_device,values,sizeof(values),cudaMemcpyHostToDevice));
        };
        values[3] ^= 1;
        upload();
        require(!matches(),"changed instruction escaped");
        values[3] ^= 1;
        std::swap(values[2],values[3]);
        upload();
        require(!matches(),"swapped instructions escaped");
        std::swap(values[2],values[3]);
        upload();
        require(matches(),"instruction transfer failed");
        std::puts("PASS transfer bit order");
    }
};

struct Times {
    double primary = 0, accumulation = 0, finish = 0, disk = 0, total = 0;
    U mask = 0;
};

struct Run {
    Reference reference;
    tail_trial::Variant<2> selected;
    Wide wide;
    Instructions instructions;
    U* error = allocate(1);
    U* start = allocate(words);
    U* current = allocate(words);
    U* left = allocate(words);
    U* right = allocate(words);
    U* cached = allocate(words);
    U* factor = allocate(words);
    U* acc[accumulator_count];
    W corrections[accumulator_count];
    Snapshot seed{words,length}, endpoint{words,length}, restored{words,length};

    Run() {
        check(cudaMemset(error,0,sizeof(U)));
        for (auto& a : acc) a = allocate(words);
    }

    U flags() {
        U result;
        check(cudaMemcpy(&result,error,sizeof(result),cudaMemcpyDeviceToHost));
        check(cudaMemset(error,0,sizeof(U)));
        return result;
    }

    bool same(const U* x, const U* y) {
        compare(x,y,error);
        const U status = flags();
        require(!(status & ~4u),"bad wide field");
        return status == 0;
    }

    void capture(U* dst, const tail_trial::Reference& engine) {
        widen(dst,engine.input,engine.parity,error);
        require(flags() == 0,"bad sample or parity");
    }

    void save(const char* path, int step, const tail_trial::Reference& engine, Snapshot& image) {
        check(cudaMemcpy(image.residues.data(),engine.input,bytes,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(image.parity.data(),engine.parity,length,cudaMemcpyDeviceToHost));
        live_io::save(path,step,image);
        require(live_io::load(path,step,image,restored),"bad checkpoint readback");
    }

    void restore_seed() {
        require(live_io::load("seed.bin",28,seed,restored),"damaged seed");
        check(cudaMemcpy(selected.input,restored.residues.data(),bytes,cudaMemcpyHostToDevice));
        check(cudaMemcpy(selected.parity,restored.parity.data(),length,cudaMemcpyHostToDevice));
        capture(current,selected);
        require(same(current,start),"restored seed changed");
    }

    void accept_sample(int index, U chunk_value, bool coded) {
        // Each K and its correction have their own storage and update chain.
        // Only the input word and the widened sample are shared with J.
        const int count = coded ? geometric+fresh : ordinary_rows;
        for (int j=0; j<count; ++j) {
            const int k = coded && j >= geometric ? j-geometric : j;
            corrections[j] = (corrections[j] << k)+chunk_value;
            if (index == transitions-1) continue;
            if (index == 0) {
                copy(acc[j],current);
            } else {
                wide.squares(acc[j],k);
                wide.multiply(acc[j],acc[j],current);
            }
        }
    }

    void square_bit(U* value, bool triple) {
        U* saved = wide.input;
        wide.input = value;
        wide.step(triple ? 3 : 1);
        wide.input = saved;
    }

    // Build J^(2^m-1) by doubling a run of ones and appending a bit
    // when needed. No exponent correction enters this reusable value.
    void cache_run(const U* j, int m) {
        copy(cached,j);
        int size = 1;
        for (int bit=30-__builtin_clz(unsigned(m)); bit>=0; --bit) {
            copy(factor,cached);
            wide.squares(cached,size);
            wide.multiply(cached,cached,factor);
            size *= 2;
            if ((m >> bit)&1) {
                wide.squares(cached,1);
                wide.multiply(cached,cached,j);
                ++size;
            }
        }
        require(size == m,"bad run length");
    }

    template<class Factors>
    void scan(int highest_shift, W correction, Factors factors) {
        const int head = correction ? 63-__builtin_clzll(correction) : -1;
        const int top = std::max(head,highest_shift);
        bool ready = false;
        auto inject = [&](const U* value) {
            if (ready) wide.multiply(right,right,value);
            else copy(right,value);
            ready = true;
        };
        for (int i=top; i>=0; --i) {
            const bool triple = (correction >> i)&1;
            if (i < top) {
                square_bit(right,triple);
            } else if (triple) {
                constant(right,3);
                ready = true;
            }
            factors(i,inject);
            require(ready,"missing leading term");
        }
    }

    void rhs(int k, bool joint) {
        const int h = width+k*(transitions-1);
        const int m = k < direct ? cached_width[k] : 0;
        const int tail = m ? (width-k)%m : 0;
        if (m) cache_run(acc[k],m);
        scan(std::max(h,width-m),joint ? corrections[k] : 0,[&](int i, auto inject) {
            if (i == h) inject(start);
            if (m) {
                if (i >= k && i < width && (width-i)%m == 0) inject(cached);
                if (i >= k && i < k+tail) inject(acc[k]);
            } else if (i == width) {
                inject(acc[k]);
            }
        });
        if (!joint && corrections[k]) {
            constant(factor,3);
            for (int i=62-__builtin_clzll(corrections[k]); i>=0; --i)
                square_bit(factor,(corrections[k] >> i)&1);
            wide.multiply(right,right,factor);
        }
    }

    bool coded_equal() {
        U* const* K = acc+geometric;
        const W* C = corrections+geometric;
        // ((K4^8 K2 K3 X)^4 K1)^2 X K0
        copy(left,K[4]);
        wide.squares(left,3);
        wide.multiply(left,left,K[2]);
        wide.multiply(left,left,K[3]);
        wide.multiply(left,left,current);
        wide.squares(left,2);
        wide.multiply(left,left,K[1]);
        wide.squares(left,1);
        wide.multiply(left,left,current);
        wide.multiply(left,left,K[0]);

        // Pack the five independent buffers before inserting the seed powers.
        copy(cached,K[4]);
        wide.squares(cached,1);
        wide.multiply(cached,cached,K[2]);
        wide.squares(cached,1);
        wide.multiply(cached,cached,K[0]);
        wide.multiply(cached,cached,K[1]);
        wide.multiply(cached,cached,K[3]);
        const W correction = C[0]+C[1]+2*C[2]+C[3]+4*C[4];
        constexpr int n = transitions-1;
        constexpr int shifts[] = {width,width+n,width+2*n+1,width+3*n,width+4*n+2};
        scan(shifts[4],correction,[&](int i, auto inject) {
            if (i == width) inject(cached);
            for (int shift : shifts)
                if (i == shift) inject(start);
        });
        return same(left,right);
    }

    U verify(bool joint, bool coded) {
        require(!same(current,nullptr),"zero endpoint");
        U mask = 0;
        const int count = coded ? geometric : ordinary_rows;
        for (int k=0; k<count; ++k) {
            rhs(k,joint);
            U* lhs = current;
            if (k >= direct) {
                copy(left,acc[k]);
                wide.squares(left,k);
                wide.multiply(left,left,current);
                lhs = left;
            }
            if (!same(lhs,right)) mask |= 1u << k;
        }
        if (coded && !coded_equal()) mask |= 1u << geometric;
        return mask;
    }

    template<class Engine>
    Times interval(Engine& engine, int batch, bool variant, int errors=0) {
        Times result;
        const bool coded = coded_trial && (discovery ? !variant : variant);
        const bool joint = coded_trial || variant;
        check(cudaDeviceSynchronize());
        const auto begin = Clock::now();
        capture(start,engine);
        if (coded_trial) result.accumulation = elapsed(begin);
        for (auto& c : corrections) c = 0;
        for (int i=0; i<transitions; ++i) {
            const int pos = batch*transitions+i;
            auto clock = Clock::now();
            U bits = instructions.get(pos);
            require(bits == expected[pos],"wrong instruction");
            // Change dispatched bits only. The checks read the protected schedule.
            if (errors == 3 && i >= transitions-3) {
                constexpr int change[] = {1,-3,2};
                bits += change[i-(transitions-3)];
                require(bits < (1u << width),"fault outside chunk");
            } else if (errors && i >= transitions-errors) {
                bits ^= coded_trial ? 2u : 1u;
            }
            advance(engine,bits,width);
            result.primary += elapsed(clock);
            clock = Clock::now();
            capture(current,engine);
            accept_sample(i,expected[pos],coded);
            result.accumulation += elapsed(clock);
        }
        const auto finalizing = Clock::now();
        result.mask = verify(joint,coded);
        result.finish = elapsed(finalizing);
        if (!errors) {
            require(result.mask == 0,"clean interval rejected");
            const auto publishing = Clock::now();
            save("end.bin",28+(batch+1)*span,engine,endpoint);
            result.disk = elapsed(publishing);
        }
        result.total = elapsed(begin);
        return result;
    }

    void recover() {
        require(!live_io::load("end.bin",28,endpoint,restored),"stale checkpoint accepted");
        live_io::damage("end.bin");
        require(!live_io::load("end.bin",28+span,endpoint,restored),"damaged checkpoint accepted");
        const Snapshot expected_end = endpoint;
        // The retained wide start is still the seed of the first interval.
        if constexpr (discovery) {
            constant(factor,3);
            wide.multiply(acc[0],acc[0],factor);
            const U isolated = verify(true,false);
            require(isolated == 1 && same(current,wide.input),"direct row not isolated");
            std::printf("ISOLATION %u\n",isolated);
            for (int count = 1; count <= 3; ++count) {
                restore_seed();
                const Times bad = interval(selected,0,true,count);
                constexpr U expected_mask[] = {3,2,0};
                require(bad.mask == expected_mask[count-1] && !same(current,wide.input),
                        "unexpected direct-row fault response");
                std::printf("FAULT %d %u %.9f\n",count,bad.mask,bad.total);
            }
        } else if constexpr (coded_trial) {
            // Batch zero ends on the coded arm. Mutate only its K0.
            constant(factor,3);
            wide.multiply(acc[geometric],acc[geometric],factor);
            const U isolated = verify(true,true);
            require(isolated == 64 && same(current,wide.input),"coded row not isolated");
            restore_seed();
            const Times nine = interval(selected,0,false,2);
            require(nine.mask == 510 && !same(current,wide.input),"nine-row fault missed");
            std::printf("ISOLATION %u %u %.9f\n",isolated,nine.mask,nine.total);
        }
        Times fault;
        if constexpr (!discovery) {
            restore_seed();
            fault = interval(selected,0,true,2);
            const U failed = coded_trial ? 126 : 510;
            require(fault.mask == failed && !same(current,wide.input),"missed opposing transition errors");
        }
        const auto begin = Clock::now();
        restore_seed();
        interval(selected,0,true);
        require(endpoint == expected_end && same(current,wide.input),"recovery endpoint differs");
        if constexpr (discovery) std::printf("RESTORED %.9f\n",elapsed(begin));
        else std::printf("RECOVERY %u %.9f %.9f\n",fault.mask,fault.total,elapsed(begin));
    }

    void run() {
        instructions.prepare();
        wide.seed();
        advance(wide,prefix.first >> 1,27);
        const auto before = gfn::read(wide.input);
        wide.step(quartet_schedule::multiplier);
        const auto after = gfn::read(wide.input);
        auto oracle = std::async(std::launch::async,[&] {
            return verify_prefix(before.data(),after.data());
        });
        advance(reference,prefix.first,28);
        advance(selected,prefix.first,28);
        capture(start,reference);
        capture(current,selected);
        require(same(start,wide.input) && same(current,wide.input),"seed differs");
        save("seed.bin",28,selected,seed);
        std::puts("PASS seed 28");
        for (int batch=0; batch<intervals; ++batch) {
            for (int i=0; i<transitions; ++i) advance(wide,expected[batch*transitions+i],width);
            // Complete the independent reference before either wall timer starts.
            check(cudaDeviceSynchronize());
            for (int order=0; order<2; ++order) {
                const int mode = order^(batch&1);
                const Times t = mode ? interval(selected,batch,true) : interval(reference,batch,false);
                require(same(current,wide.input),"ordinary reference differs");
                std::printf("INTERVAL %d %d %.9f %.9f %.9f %.9f %.9f\n",
                            batch,mode,t.primary,t.accumulation,t.finish,t.disk,t.total);
            }
            if (batch == 0) recover();
        }
        require(oracle.get(),"GMP seed check failed");
        std::puts("PASS GMP");
    }
};
} // namespace live

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u\n",device.name,device.major,device.minor,quartet_radix::D);
    live::Run run;
    run.run();
    if constexpr (live::discovery) std::puts("PASS DISCOVERY");
    else std::puts(live::coded_trial ? "PASS CODED" : "PASS LIVE");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
