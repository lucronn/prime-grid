// The generated include is the archived trial through the paired engine.
#include "gfn_dither_engines.cuh"
#include "gfn_dither_export.cuh"
#include "gfn_export_schedule.h"
#include <cerrno>
#include <sys/random.h>

namespace checkpoint {
using namespace dither_trial;
using Clock = std::chrono::steady_clock;
constexpr size_t wide_bytes = transform::words*sizeof(U);
constexpr size_t table_bytes = size*sizeof(uint16_t);

template<class Work>
double wall_ms(Work work) {
    check(cudaDeviceSynchronize());
    const auto start = Clock::now();
    work();
    check(cudaDeviceSynchronize());
    return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
}

struct State {
    tail_trial::Variant<2> six;
    Engine<true> paired;

    explicit State(Tables& tables) : paired(tables) {
        paired.seed();
    }

    void copy(const State& from) {
        check(cudaMemcpy(six.input,from.six.input,wide_bytes,cudaMemcpyDeviceToDevice));
        check(cudaMemcpy(six.parity,from.six.parity,transform::size,cudaMemcpyDeviceToDevice));
        paired.copy(from.paired);
    }

    void advance(W word, int count) {
        tail_trial::advance(six,word,count);
        tail_trial::advance(paired,word,count);
    }

    // Only draw after validation of the current sample. The refresh uses
    // disjoint buffers and is the first operation of the next transition.
    double refresh() {
        auto& tables = paired.tables;
        const double ms = wall_ms([&] {
            auto* buffer = reinterpret_cast<uint8_t*>(tables.host.data());
            size_t done = 0;
            while (done < table_bytes) {
                const auto received = getrandom(buffer+done,table_bytes-done,0);
                if (received < 0 && errno == EINTR) continue;
                require(received > 0,"random table generation failed");
                done += size_t(received);
            }
            check(cudaMemcpy(tables.draws,buffer,table_bytes,cudaMemcpyHostToDevice));
            dither_refresh::launch(paired.input,paired.parity,tables.draws,paired.work,paired.next);
            check(cudaGetLastError());
        });
        std::swap(paired.input,paired.work);
        std::swap(paired.parity,paired.next);
        return ms;
    }
};

struct Boundary {
    U* wide = allocate<U>(transform::words);
    int8_t* witness = allocate<int8_t>(size);
    U* alarm = allocate<U>(1);
    std::vector<U> exported = std::vector<U>(transform::words);
    std::vector<U> image = std::vector<U>(dither_transform::words);
    std::vector<uint8_t> parity = std::vector<uint8_t>(size);
    tail_trial::Image reference;

    bool validate(const Engine<true>& engine) {
        namespace ex = dither_export;
        check(cudaMemset(alarm,0,sizeof(U)));
        ex::validate<<<size/ex::threads,ex::threads>>>(engine.input,engine.parity,wide,witness,alarm);
        check(cudaGetLastError());
        U status = 1;
        check(cudaMemcpy(&status,alarm,sizeof(U),cudaMemcpyDeviceToHost));
        return status == 0;
    }

    // The destination remains private until validation and the host fence.
    double publish(const State& state) {
        namespace ex = dither_export;
        return wall_ms([&] {
            ex::convert<<<(size+ex::stride-1)/ex::stride,ex::threads>>>(
                state.paired.input,wide,witness);
            check(cudaGetLastError());
            require(validate(state.paired),"rejected staged checkpoint");
        });
    }

    void compare_input(const State& state) {
        check(cudaMemcpy(image.data(),state.paired.input,bytes,cudaMemcpyDeviceToHost));
        check(cudaMemcpy(parity.data(),state.paired.parity,size,cudaMemcpyDeviceToHost));
        require(dither_equivalent(reference.residues.data(),reference.parity.data(),image.data(),
                                  parity.data()),"eleven fields disagree with reference");
    }

    // Separate test oracle outside the production boundary timer.
    double audit(const State& state) {
        const double ms = publish(state);
        reference.read(state.six);
        compare_input(state);
        check(cudaMemcpy(exported.data(),wide,wide_bytes,cudaMemcpyDeviceToHost));
        require(verify_equivalent(exported.data(),reference.residues.data(),reference.parity.data()),
                "wide export disagrees with reference");
        return ms;
    }

    void controls(const State& state) {
        auto& engine = state.paired;
        const auto damage = [&](void* pointer) {
            uint8_t original;
            check(cudaMemcpy(&original,pointer,1,cudaMemcpyDeviceToHost));
            const uint8_t changed = original ^ 1;
            check(cudaMemcpy(pointer,&changed,1,cudaMemcpyHostToDevice));
            require(!validate(engine),"missed checkpoint corruption");
            check(cudaMemcpy(pointer,&original,1,cudaMemcpyHostToDevice));
            require(validate(engine),"checkpoint failed after restoration");
        };
        damage(engine.input+size*2+247);
        damage(engine.input+dither_transform::words-1);
        damage(engine.parity);
        damage(wide);
        damage(wide+transform::words-1);
        damage(witness+size-1);
    }
};

template<class EngineType>
double measure(EngineType& engine, int phase, int block) {
    const int length = phase ? 1537 : 1584;
    return elapsed([&] {
        if (phase) {
            for (int i=0; i<length; ++i) engine.step(1);
        } else {
            for (int i=0; i<33; ++i)
                tail_trial::advance(engine,mixed_words[33*block+i],48);
        }
    },length);
}

void run() {
    Tables tables;
    State mixed(tables), plain(tables);
    Boundary boundary;
    const double seed = boundary.audit(mixed);
    const double first = mixed.refresh();
    boundary.compare_input(mixed);
    mixed.advance(prefix.first>>1,27);
    const double step27 = boundary.audit(mixed);
    const auto before = boundary.exported;
    mixed.advance(prefix.first,1);
    const double step28 = boundary.audit(mixed);
    require(verify_prefix(before.data(),boundary.exported.data()),"GMP prefix failed");
    boundary.controls(mixed);
    plain.copy(mixed);
    const double fork = boundary.audit(plain);
    std::printf("START %08X GMP 0 27 28 FORK DAMAGE 6 %zu %.7f %.7f %.7f %.7f %.7f\n",
                prefix.first,table_bytes,seed,step27,step28,fork,first);
    for (int block=0; block<2; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^block;
            const int paired_first = j^DITHER_REVERSE;
            State& state = phase ? plain : mixed;
            boundary.reference.read(state.six);
            const double refresh = state.refresh();
            boundary.compare_input(state);
            double paired, six;
            if (paired_first) {
                paired = measure(state.paired,phase,block);
                six = measure(state.six,phase,block);
            } else {
                six = measure(state.six,phase,block);
                paired = measure(state.paired,phase,block);
            }
            const double conversion = boundary.audit(state);
            int triples = 0;
            if (!phase) for (int k=0; k<33; ++k)
                triples += __builtin_popcountll(mixed_words[33*block+k]);
            std::printf("MATCH %d %d %d %d %d %.7f %.7f %.7f %.7f\n",
                        block,phase,paired_first,phase ? 1537 : 1584,triples,
                        six,paired,refresh,conversion);
        }
    }
}
} // namespace checkpoint

int main() try {
    std::setvbuf(stdout,nullptr,_IOLBF,0);
    cudaDeviceProp device{};
    transform::check(cudaGetDeviceProperties(&device,0));
    std::printf("DEVICE %s %d.%d D %u W 3\n",device.name,device.major,device.minor,quartet_radix::D);
    checkpoint::run();
    std::puts("PASS EXPORT");
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
