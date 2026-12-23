// The packager extracts the shared oracle and device helpers from the first pilot.
#include "gfn_discovery_shift_trial.cu"

namespace {
using shift_segment::Path;
constexpr char labels[] = "CRDX";
constexpr Path paths[] = {Path::separate, Path::original, Path::separate, Path::shortened};
static_assert(ring::epochs == 142 && sizeof(exponent_bits) == 1218 && exponent_bits[0] == '1');

__global__ void compare(const U* c, const U* r, const U* d, const U* x, U* alarm) {
    const int i = blockIdx.x*blockDim.x + threadIdx.x;
    const U mask = U(c[i]!=r[i]) | (U(c[i]!=d[i])<<1) | (U(c[i]!=x[i])<<2);
    if (mask) atomicOr(alarm, mask);
}

void trial() {
    int ordinal = 0;
    cudaDeviceProp device{};
    check(cudaGetDevice(&ordinal));
    check(cudaGetDeviceProperties(&device, ordinal));
    std::printf("DEVICE %s %d.%d %d %d\n", device.name, device.major, device.minor,
                device.multiProcessorCount, int(device.cooperativeLaunch));
    require(!std::strcmp(device.name,"Tesla T4"), "expected T4");
    shift_segment::resources();
    auto* roots = allocate<Bank>(fields);
    {
        const auto table = pair_transform::roots();
        check(cudaMemcpy(roots, table.data(), fields*sizeof(Bank), cudaMemcpyHostToDevice));
    }
    auto* work = allocate<U>(words);
    auto* alarm = allocate<U>(1);
    U* image[4];
    U* start[2];
    uint16_t* draws[2];
    for (auto& p : image) p = allocate<U>(words);
    for (auto& p : start) p = allocate<U>(words);
    std::mt19937 random(20261221701ULL & 0xffffffffu);
    std::vector<uint16_t> table(length);
    for (auto& p : draws) {
        p = allocate<uint16_t>(length);
        for (auto& v : table) v = uint16_t(8*(random()&8191)+4);
        check(cudaMemcpy(p, table.data(), sizeof(uint16_t)*length, cudaMemcpyHostToDevice));
    }
    for (auto path : {Path::original, Path::shortened})
        oracle({image[0], work, roots, draws[0]}, path);

    const auto match = [&](U expected) {
        check(cudaMemset(alarm, 0, sizeof(U)));
        compare<<<words/256,256>>>(image[0], image[1], image[2], image[3], alarm);
        check(cudaGetLastError());
        U mask = ~0u;
        check(cudaMemcpy(&mask, alarm, sizeof(U), cudaMemcpyDeviceToHost));
        require(mask == expected, "chain mismatch mask");
    };
    U multipliers[33], prefix = 1;
    for (int i=0; i<28; ++i) {
        const U bit = exponent_bits[i+1]-'0';
        multipliers[i] = 1+2*bit;
        prefix = (prefix<<1)|bit;
    }
    for (int phase=0; phase<2; ++phase) {
        check(cudaMemset(start[phase], 0, bytes));
        for (int j=0; j<fields; ++j)
            check(cudaMemcpy(start[phase]+(j+1)*length-1, witness+j, sizeof(U), cudaMemcpyHostToDevice));
        for (int arm=0; arm<4; ++arm) {
            check(cudaMemcpy(image[arm], start[phase], bytes, cudaMemcpyDeviceToDevice));
            shift_segment::advance({image[arm],work,roots,draws[phase]}, multipliers, 28, paths[arm]);
        }
        match(0);
        check(cudaMemcpy(start[phase], image[0], bytes, cudaMemcpyDeviceToDevice));
    }
    const auto damage = [&](U* address, U flag) {
        U saved;
        check(cudaMemcpy(&saved, address, sizeof(U), cudaMemcpyDeviceToHost));
        const U bad = saved^1u;
        check(cudaMemcpy(address, &bad, sizeof(U), cudaMemcpyHostToDevice));
        match(flag);
        check(cudaMemcpy(address, &saved, sizeof(U), cudaMemcpyHostToDevice));
        match(0);
    };
    damage(image[0], 7);
    damage(image[1]+4096, 1);
    damage(image[2]+5*length+247, 2);
    damage(image[3]+7*length, 4);
    damage(image[3]+words-1, 4);
    std::printf("CHAIN START %08X 28 %d 5\n", prefix, words);

    GpuSensor sensor;
    int cursor[2] = {};
    int matched = 0;
    for (int round=0; round<6; ++round) {
        for (int pass=0; pass<2; ++pass) {
            const int phase = pass^(round&1);
            const int count = phase ? 32 : 33;
            sensor.sample(round, phase);
            for (int part=0; part<6; ++part) {
                const int offset = cursor[phase];
                int triples = 0;
                for (int i=0; i<count; ++i) {
                    const bool triple = !phase && exponent_bits[29+offset+i]=='1';
                    multipliers[i] = triple ? 3 : 1;
                    triples += triple;
                }
                const char* order = orders[(round+2)%4][part];
                double ms[4] = {};
                for (int j=0; j<4; ++j) {
                    const char* label = std::strchr(labels, order[j]);
                    require(label && *label, "invalid timing arm");
                    const int arm = int(label-labels);
                    require(ms[arm] == 0, "duplicate timing arm");
                    // Each scored arm sees each physical allocation once per slice position.
                    auto* dst = image[(arm+round)%4];
                    check(cudaMemcpy(dst, start[phase], bytes, cudaMemcpyDeviceToDevice));
                    const Buffers engine{dst, work, roots, draws[phase]};
                    ms[arm] = count*shift_segment::measure(engine, multipliers, count, paths[arm]);
                }
                match(0);
                check(cudaMemcpy(start[phase], image[round%4], bytes, cudaMemcpyDeviceToDevice));
                cursor[phase] += count;
                ++matched;
                std::printf("CHAIN %d %c %d %s %d %d %d %.9f %.9f %.9f %.9f\n",
                            round, phase ? 'P' : 'M', part, order, offset, count, triples,
                            ms[0], ms[1], ms[2], ms[3]);
            }
        }
    }
    for (auto* p : draws) check(cudaFree(p));
    for (auto* p : start) check(cudaFree(p));
    for (auto* p : image) check(cudaFree(p));
    check(cudaFree(alarm));
    check(cudaFree(work));
    check(cudaFree(roots));
    std::printf("CHAIN END %d %d %d %d\n", matched, cursor[0], cursor[1], 3*matched);
}
} // namespace

int main() {
    try {
        trial();
        std::puts("PASS SHIFT PAIR");
    } catch (const std::exception& error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
