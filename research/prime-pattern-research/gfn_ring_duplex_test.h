// Included after the ordinary signed transform replay and the generated ring helpers.
#include <algorithm>
#include <numeric>

namespace ring {
namespace dc = dither_carry;
namespace col = pair_transform::detail;
using Image = std::vector<U>;
using Draws = std::vector<uint16_t>;

template<bool Before, bool Inverse, bool Held>
void half_phase(Ports task, const Bank* bank, S* scratch) {
    col::ColumnWords sent[threads];
    const S q = bank->first[0].value;
    // Capture just the wing shuffle inputs before executing its consumers.
    if constexpr (Before != Inverse) {
        for (int lane=0; lane<threads; ++lane)
            col::column_phase<Before,Inverse,Held>(task.dst,task.src,bank,q,scratch,lane,sent,true);
    }
    for (int lane=threads-1; lane>=0; --lane)
        col::column_phase<Before,Inverse,Held>(task.dst,task.src,bank,q,scratch,lane,sent,false);
}

template<bool Before>
void dispatch(Ports task, const Bank* bank, S* scratch) {
    if (!task.src) return;
    if (!task.inverse)
        half_phase<Before,false,false>(task,bank,scratch);
    else if (task.held)
        half_phase<Before,true,true>(task,bank,scratch);
    else
        half_phase<Before,true,false>(task,bank,scratch);
}

template<int A>
void paired(Image& work, const Draws& draws, const std::vector<Bank>& table) {
    Image scratch(scratch_words,0xa5a5a5a5u);
    std::vector<CarryStorage> state(rows/warps);
    std::array<int,blocks> order;
    std::iota(order.begin(),order.end(),0);
    std::mt19937 random(20261221+A);
    for (int e=0; e<tiles+2; ++e) {
        std::shuffle(order.begin(),order.end(),random);
        for (int block : order) {
            if (block < column_blocks) {
                S shared[2][8192];
                const auto* bank = table.data()+block/2;
                const auto lower = ports(work.data(),scratch.data(),block,0,e);
                const auto upper = ports(work.data(),scratch.data(),block,1,e);
                if (2<=e && e<tiles-1) assert(lower.dst==upper.src);
                dispatch<true>(lower,bank,shared[0]);
                dispatch<true>(upper,bank,shared[1]);
                // Deliberately overwrite the shared global slot first.
                dispatch<false>(lower,bank,shared[0]);
                if (block==0 && e==2) {
                    // A forward read delayed until after that store must see the wrong tile.
                    S late[8192];
                    dispatch<true>(upper,bank,late);
                    assert(!std::equal(late,late+8192,shared[1]));
                }
                dispatch<false>(upper,bank,shared[1]);
            } else if (e>=1 && e<=tiles) {
                const int t = e-1;
                U* current = scratch.data()+(t%slots)*fields*plane;
                const int base = 2*(block-column_blocks);
                if (e==1) {
                    for (int lane=0; lane<2*threads; ++lane) {
                        const int group = base+lane/threads;
                        initialize<A>(work.data(),draws.data(),state[group],group*warps,lane);
                    }
                }
                // A later pass recomputes each lane's own prefix using the same
                // inputs. No other lane writes that lane's field positions.
                for (int pass=0; pass<3; ++pass) {
                    for (int lane=2*threads-1; lane>=0; --lane) {
                        const int group = base+lane/threads;
                        advance<A>(work.data(),current,draws.data(),state[group],group*warps,t,lane,pass);
                    }
                }
            }
        }
    }
}

template<int A>
void separate(Image& data, const Draws& draws, const std::vector<Bank>& table) {
    for (int j=0; j<fields; ++j)
        columns<true>(data.data()+j*length,table.data()+j);
    // Full-image reference in natural order. Keep two predecessors across
    // the negative wrap, independent of the shared edge banks and tile order.
    Lift x;
    Slope prior = dc::lift<true,A>(data.data(),nullptr,length,length-2,x);
    Slope slope = dc::lift<true,A>(data.data(),nullptr,length,length-1,x);
    Quotient previous = dc::quotient<true,A>(x,prior,length-1,draws.back());
    for (U i=0; i<length; ++i) {
        const auto next = dc::lift<true,A>(data.data(),nullptr,length,i,x);
        const auto z = dc::quotient<true,A>(x,slope,i,draws[i]);
        dc::emit<A>(x,z,previous,data.data(),nullptr,length,i);
        previous = z;
        slope = next;
    }
    for (int j=0; j<fields; ++j)
        columns<false>(data.data()+j*length,table.data()+j);
}

template<int A>
void compare(const std::vector<Bank>& table) {
    std::mt19937 random(2522137+A);
    Draws draws(length);
    for (auto& u : draws) u = uint16_t(random());
    draws.front() = 0;
    draws.back() = 65535;
    Image work(fields*length);
    for (int j=0; j<fields; ++j) {
        U* plane_start = work.data()+j*length;
        const int64_t q = oriented::primes[j];
        const int64_t scale = (int64_t(1)<<56)%q;
        std::mt19937 digits(53003+A);
        for (int i=0; i<length; ++i) {
            const int64_t a = int64_t(digits())-(int64_t(1)<<31);
            plane_start[i] = U((a*scale)%q);
        }
        replay(plane_start,table.data()+j);
    }
    Image expected = work;
    separate<A>(expected,draws,table);
    paired<A>(work,draws,table);
    assert(work==expected);
    std::cout << "Multiplier " << A << " matched " << work.size() << " output words\n";
}
} // namespace ring

int main() {
    const auto table = pair_transform::roots();
    ring::compare<1>(table);
    ring::compare<3>(table);
}
