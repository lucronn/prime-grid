// SDK-free recorder. No dereference of any synthetic device pointer.
#include "gfn_family_shared_launch.cuh"
#include <cassert>
#include <cstdio>
#include <cstring>

namespace {
using namespace shared_launch;
using Terms = std::array<rows::Word,4>;
using Buffers = std::array<Slice,count>;
constexpr uintptr_t address(int i) {
    return 0x10000000ULL + i*(96ULL<<20);
}
static_assert(rows::joint == 9 && rows::slots == 15 && count == 18);

struct Call {
    char role;
    uintptr_t a = 0, b = 0, c = 0;
};
std::vector<Call> calls;
size_t position, stop;
bool pending, error, verdict;
int decisions, refusals, restarts;
dim3 grid, block;
uintptr_t args[3];
size_t sizes[3], nargs;

bool issue(Call call) {
    assert(!pending && position < calls.size());
    const Call ref = calls[position++];
    assert(call.role == ref.role && call.a == ref.a && call.b == ref.b && call.c == ref.c);
    return position == stop;
}

bool equal(const U* a, const U* b) {
    if (issue({'=',uintptr_t(a),uintptr_t(b)}))
        throw std::runtime_error("simulated comparison failure");
    ++decisions;
    return verdict;
}

// Expand scheduler operations independently of the CUDA adapter.
struct Expected {
    int squares = 0, products = 0, copies = 0, inits = 0;

    void operation(int dst, int a, int b, U factor) {
        assert(dst >= rows::joint && dst < rows::slots);
        const auto x = address(15), y = address(16), table = address(17);
        calls.push_back({'F',x,address(a),table});
        if (a == b) {
            calls.push_back({'S',x,table});
            ++squares;
        } else {
            calls.push_back({'F',y,address(b),table});
            calls.push_back({'P',x,y,table});
            ++products;
        }
        calls.push_back({'I',x,x,table});
        calls.push_back({'C',x,address(dst),factor});
    }

    void multiply(int dst, int a, int b) { operation(dst,a,b,1); }
    void square(int dst, bool triple) { operation(dst,dst,dst,triple ? 3 : 1); }

    void copy(int dst, int src) {
        assert(dst != src && dst >= rows::joint && dst < rows::slots);
        calls.push_back({'D',address(dst),address(src)});
        ++copies;
    }

    void three(int dst) {
        assert(dst == rows::result);
        calls.push_back({'Z',address(dst)});
        for (int j = 0; j < 12; ++j) calls.push_back({'H',address(dst)+j*(8ULL<<20)});
        ++inits;
    }

    bool same(int a, int b) {
        assert(a == rows::result && b == rows::end4);
        calls.push_back({'!'});
        calls.push_back({'=',address(a),address(b)});
        return true;
    }
};

template<class F>
void reject(F fn) {
    try {
        fn();
    } catch (const std::invalid_argument&) {
        assert(!position && !pending && !nargs);
        ++refusals;
        return;
    }
    throw std::logic_error("missed invalid workspace or operation");
}

void controls(const Buffers& buffers) {
    using detail::Engine;
    reject([&] { Engine(nullptr,count,equal); });
    reject([&] { Engine(buffers.data(),count,nullptr); });
    reject([&] { Engine(buffers.data(),count-1,equal); });
    reject([&] { Engine(buffers.data(),count+1,equal); });
    // Leave a gap after each slice so every negative test damages
    // exactly one pair, even with a one-word tail overlap.
    auto spaced = buffers;
    for (int i = 0; i < count; ++i)
        spaced[i].address = reinterpret_cast<void*>(address(2*i));
    Engine(spaced.data(),count,equal);
    for (int i = 0; i < count; ++i) {
        auto trial = spaced;
        auto invalid = [&] { reject([&] { Engine(trial.data(),count,equal); }); };
        for (auto n : {bytes-1,bytes+1}) {
            trial[i].size = n;
            invalid();
        }
        trial[i].size = bytes;
        for (auto start : {uintptr_t(0),address(2*i)+(i == roots ? 4 : 1),UINTPTR_MAX-7}) {
            trial[i].address = reinterpret_cast<void*>(start);
            invalid();
        }
        for (int j = 0; j < i; ++j) {
            for (auto start : {address(2*j),address(2*j)+bytes-(i == roots ? 8 : 4)}) {
                trial[i].address = reinterpret_cast<void*>(start);
                invalid();
            }
        }
    }
    auto boundary = buffers;
    boundary[roots].address = reinterpret_cast<void*>(UINTPTR_MAX-(bytes-1));
    Engine(boundary.data(),count,equal);
    Engine engine(buffers.data(),count,equal);
    for (int id = -1; id <= count; ++id) {
        if (id < rows::joint || id >= rows::slots) {
            reject([&] { engine.multiply(id,0,1); });
            reject([&] { engine.three(id); });
            reject([&] { engine.copy(id,1); });
        } else {
            reject([&] { engine.square(id,false); });
            reject([&] { engine.copy(id,id); });
        }
        if (id < 0 || id >= rows::joint)
            reject([&] { engine.multiply(rows::result,id,1); });
    }
    reject([&] { engine.same(rows::result,rows::end4); });
    reject([&] { engine.same(rows::end1,rows::end4); });

    // Exercise both whole-operand aliases and an all-equal square.
    auto aliases = [](auto& ops) {
        ops.copy(9,0);
        ops.multiply(9,1,9);
        ops.multiply(9,9,2);
        ops.multiply(9,9,9);
        ops.square(9,true);
    };
    Expected expected;
    aliases(expected);
    aliases(engine);
    assert(position == calls.size() && !pending && !nargs);
    calls.clear();
}

void run(const Buffers& buffers, const Terms& terms, size_t fail_at, bool outcome) {
    position = decisions = 0;
    stop = fail_at;
    verdict = outcome;
    try {
        const bool accepted = submit(buffers.data(),buffers.size(),terms,equal);
        assert(!stop && accepted == verdict && position == calls.size() && decisions == 1);
    } catch (const std::runtime_error&) {
        assert(stop && position == stop && !decisions);
        ++restarts;
    }
    assert(!pending && !nargs);
}

void fixture(const Buffers& buffers, int label) {
    Terms terms;
    for (auto& word : terms) {
        rows::Bits input;
        assert(std::fread(input.data(),1,input.size(),stdin) == input.size());
        word = rows::corrections(input).weighted;
    }
    calls.clear();
    Expected expected;
    assert(rows::compare(expected,terms));
    assert(expected.squares == (label == 2 ? 3123 : 3534));
    assert(expected.products == (label == 2 ? 77 : 78));
    assert(expected.copies+expected.inits == 11 && expected.inits == (label != 2));
    const int kernels = 4*expected.squares+5*expected.products;
    assert(calls.size() == size_t(kernels+11+12*expected.inits+2));
    run(buffers,terms,0,true);
    run(buffers,terms,0,false);
    // First product, first square, every initialization and image copy,
    // final launch, device synchronization and comparison.
    std::vector<size_t> cuts{1,2,3,4,5};
    bool found_square = false;
    for (size_t i = 0; i < calls.size(); ++i) {
        const char role = calls[i].role;
        if (role == 'S' && !found_square) {
            for (size_t j = i; j < i+4; ++j) cuts.push_back(j);
            found_square = true;
        }
        if (role == 'Z' || role == 'H' || role == 'D' || i+3 >= calls.size())
            cuts.push_back(i+1);
    }
    assert(found_square);
    for (const size_t cut : cuts) {
        run(buffers,terms,cut,true);
        run(buffers,terms,0,true);
    }
    std::printf("Fixture %d kernels %d events %zu interrupted replays %zu\n",
                label,kernels,calls.size(),cuts.size());
}
} // namespace

const char* cudaGetErrorString(cudaError_t) { return "injected submission failure"; }
int cudaGetLastError() {
    assert(pending);
    pending = false;
    return error;
}

int cudaConfigureCall(dim3 g, dim3 b, size_t extra, void* stream) {
    assert(!extra && !stream && !nargs && !pending);
    grid = g;
    block = b;
    return 0;
}

extern "C" int cudaSetupArgument(void* value, size_t size, size_t offset) {
    assert(nargs < 3 && offset == nargs*sizeof(void*));
    assert(size == sizeof(void*) || size == sizeof(unsigned));
    args[nargs] = 0;
    std::memcpy(&args[nargs],value,size);
    sizes[nargs++] = size;
    return 0;
}

extern "C" int cudaLaunch(const void* kernel) {
    namespace op = shared_wide::op;
    char role = 0;
    if (kernel == reinterpret_cast<const void*>(op::columns<false,false>)) role = 'F';
    if (kernel == reinterpret_cast<const void*>(op::columns<false,true>)) role = 'I';
    if (kernel == reinterpret_cast<const void*>(op::middle<false>)) role = 'S';
    if (kernel == reinterpret_cast<const void*>(shared_wide::product_middle)) role = 'P';
    if (kernel == reinterpret_cast<const void*>(shared_wide::carry)) role = 'C';
    const bool column = role == 'F' || role == 'I';
    assert(role && grid.y == (role == 'C' ? 1u : 12u) && grid.z == 1);
    assert(grid.x == (column ? 256u : role == 'C' ? 8192u : 512u));
    assert(block.x == (column ? 512u : 256u) && block.y == 1 && block.z == 1);
    assert(nargs == (role == 'S' ? 2 : 3));
    for (size_t j = 0; j < nargs; ++j)
        assert(sizes[j] == (role == 'C' && j == 2 ? sizeof(unsigned) : sizeof(void*)));
    error = issue({role,args[0],args[1],nargs == 3 ? args[2] : 0});
    nargs = 0;
    pending = true;
    return 0;
}

int cudaMemcpy(void* dst, const void* src, size_t n, cudaMemcpyKind kind) {
    if (kind == cudaMemcpyDeviceToDevice) {
        assert(n == bytes);
        return issue({'D',uintptr_t(dst),uintptr_t(src)});
    }
    assert(kind == cudaMemcpyHostToDevice && n == sizeof(U) && *static_cast<const U*>(src) == 3);
    return issue({'H',uintptr_t(dst)});
}

int cudaMemset(void* dst, int value, size_t n) {
    assert(value == 0 && n == bytes);
    return issue({'Z',uintptr_t(dst)});
}

int cudaDeviceSynchronize() { return issue({'!'}); }

int main() {
    Buffers buffers;
    for (int i = 0; i < count; ++i) buffers[i] = {reinterpret_cast<void*>(address(i)),bytes};
    controls(buffers);
    for (int i = 0; i < 3; ++i) fixture(buffers,i);
    assert(std::getchar() == EOF);
    std::printf("Rejected %d invalid declarations or operations, restarted %d failures\n",
                refusals,restarts);
}
