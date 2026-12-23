// Included inside the signed connected test. The physical scratch addresses
// differ from logical indices, which still control signs and draw selection.
namespace row_ring {
constexpr int width = 32;
constexpr int pitch = 4096;
constexpr int rows = size/pitch;
constexpr int tile_words = rows*width;
constexpr int tiles = pitch/width;
static_assert(rows == 512 && tiles == 128 && fields == 11);

struct Record {
    Slope slope;
    Quotient z;
};

// Separate arrays avoid a padding word after each eleven-field quotient.
template<int Count>
struct Bank {
    Slope slopes[Count];
    Quotient quotients[Count];

    Record get(int i) const { return {slopes[i],quotients[i]}; }
    void put(int i, const Record& x) {
        slopes[i] = x.slope;
        quotients[i] = x.z;
    }
};
static_assert(sizeof(Bank<512>)+2*sizeof(Bank<16>) == 32640);

template<int A>
Record initial_record(const Image& state, const Draws& draws, U row) {
    const U last = (row*pitch+size-1)%size;
    Lift x;
    const Slope prior = lift<true,A>(state.data(),nullptr,size,last-1,x);
    const Slope slope = lift<true,A>(state.data(),nullptr,size,last,x);
    return {slope,quotient<true,A>(x,prior,last,draws[last])};
}

// Observe an entire field vector at one row seam. Perturb either consumed
// value, the generation, or the physical row while leaving the source fixed.
template<int A>
void controls(const Image& state, const Draws& draws, const Image& expected) {
    auto changed = [&](U i, Record carry, U sign) {
        Lift x;
        lift<true,A>(state.data(),nullptr,size,i,x);
        const Quotient z = quotient<true,A>(x,carry.slope,sign,draws[i]);
        U values[fields*2];
        emit<A>(x,z,carry.z,values,nullptr,2,sign);
        for (int j=0; j<fields; ++j)
            if (values[2*j+sign] != expected[j*size+i]) return true;
        return false;
    };
    const Record seam = initial_record<A>(state,draws,0);
    assert(changed(0,seam,1));
    Record wrong = seam;
    wrong.slope.hi += I(1)<<30;
    assert(changed(0,wrong,0));
    wrong = seam;
    ++wrong.z.z[0];
    assert(changed(0,wrong,0));
    bool stale = false, row_error = false;
    for (U r=0; r<rows; ++r) {
        const auto old = initial_record<A>(state,draws,r);
        stale |= changed(r*pitch+width,old,1);
        row_error |= changed(r*pitch,initial_record<A>(state,draws,(r+1)%rows),U(r!=0));
    }
    assert(stale && row_error);
}

template<int A, bool Retimed>
void replay(Image& state, const Draws& draws, const Image& expected) {
    constexpr int slots = Retimed ? 40 : 3*fields;
    Image ring(slots*tile_words);
    Bank<rows> records[2];
    for (U r=0; r<rows; ++r) records[0].put(r,initial_record<A>(state,draws,r));
    // The epoch checker verifies arrival and overwrite times independently.
    // Populate the current tile at its live address, then overwrite in place.
    for (int t=0; t<tiles; ++t) {
        const bool held = t == tiles-1;
        const int source_slot = fields*t%slots;
        const auto destination = [&](int j, int r) {
            if (held && Retimed) return state.data()+j*size+r*pitch+t*width;
            return ring.data()+((source_slot+j)%slots)*tile_words+r*width;
        };
        for (int j=0; j<fields; ++j) {
            const int slot = (source_slot+j)%slots;
            for (int r=0; r<rows && !held; ++r) {
                const U index = j*size+r*pitch+t*width;
                std::copy_n(state.data()+index,width,ring.data()+slot*tile_words+r*width);
            }
        }
        for (int r=0; r<rows; ++r) {
            std::array<Lift,width> x;
            std::array<Record,width> lane;
            const Record start = records[t%2].get(r);
            const U first = r*pitch+t*width;
            for (int k=0; k<width; ++k) {
                U input[fields];
                for (int j=0; j<fields; ++j) {
                    const int slot = (source_slot+j)%slots;
                    input[j] = held ? state[j*size+first+k] : ring[slot*tile_words+r*width+k];
                }
                lane[k].slope = lift<true,A>(input,nullptr,1,0,x[k]);
            }
            for (int k=0; k<width; ++k) {
                const Record& prev = k ? lane[k-1] : start;
                lane[k].z = quotient<true,A>(x[k],prev.slope,first+k,draws[first+k]);
            }
            records[(t+1)%2].put(r,lane.back());
            for (int k=0; k<width; ++k) {
                const Record& prev = k ? lane[k-1] : start;
                U values[fields*2];
                const U sign = U(first+k!=0);
                emit<A>(x[k],lane[k].z,prev.z,values,nullptr,2,sign);
                for (int j=0; j<fields; ++j) {
                    destination(j,r)[k] = values[2*j+sign];
                }
            }
        }
        for (int j=0; j<fields; ++j) {
            for (int r=0; r<rows; ++r) {
                const auto* output = destination(j,r);
                assert(std::equal(output,output+width,expected.data()+j*size+r*pitch+t*width));
            }
        }
    }
}

template<int A>
void check(Image& state, const Draws& draws, const Image& expected) {
    controls<A>(state,draws,expected);
    replay<A,false>(state,draws,expected);
    replay<A,true>(state,draws,expected);
    std::cout << "Row and retimed records multiplier " << A << " words " << expected.size()
              << " per layout, five damage controls\n";
}
} // namespace row_ring
