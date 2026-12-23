// Host replay of the shifted eleven-plane image through an ordinary checkpoint.
#pragma once

#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>

namespace checkpoint {
namespace detail {
using I = long;
using U = std::uint32_t;
using Big = mpz_class;
using Signed = std::array<I,11>;
using Plain = std::array<I,12>;
using Lift = std::array<I,6>;
using Terms = std::array<I,9>;
constexpr std::size_t length = std::size_t(1)<<21;
static_assert(sizeof(I)==8 && (-1L>>1)==-1);

#include <gfn_discovery_shift_tables.h>

inline void require(bool valid, const char* reason) {
    if (!valid) throw std::runtime_error(reason);
}

inline I mod(I x, I q) {
    const I r = x%q;
    return r<0 ? r+q : r;
}

inline I centered(I x, I q) {
    const I r = mod(x,q);
    return 2*r>=q ? r-q : r;
}

inline I residue(const Big& x, I q) {
    return I(mpz_fdiv_ui(x.get_mpz_t(),q));
}

template<std::size_t N>
I dot(const std::array<I,N>& terms, const I (&weights)[N]) {
    I sum = 0;
    for (std::size_t j=0; j<N; ++j) sum += terms[j]*weights[j];
    return sum;
}

inline I rounded(const I* terms, int count) {
    I total = 1L<<28;
    for (int j=0; j<count; ++j) total += terms[j]>>1;
    return total>>29;
}

inline bool legal(I w, int j, bool raw) {
    return 16*std::abs(w)<(raw && j<5 ? 17 : 16)*compact[j];
}

inline Signed read_input(const std::vector<U>& image, std::size_t i) {
    Signed row;
    for (int j=0; j<11; ++j) {
        const U bits = image[j*length+i];
        row[j] = I(bits)-I(bits>>31)*(1L<<32);
        require(legal(row[j],j,true),"raw signed word out of range");
    }
    return row;
}

inline Lift lift(Signed row) {
    for (int j=0; j<5; ++j) {
        const I q = compact[j];
        if (row[j]>=q) row[j] -= q;
        if (row[j]<=-q) row[j] += q;
    }
    Lift terms;
    for (int j=0; j<5; ++j) terms[j] = centered(row[j]*factor[j],compact[j]);
    terms[5] = row[5];
    terms[5] = centered(dot(terms,correction),compact[5]);
    require(std::abs(terms[5])<=514,"invalid scaled lift");
    return terms;
}

inline I carry(Lift& terms) {
    const I b = rounded(terms.data(),5);
    const I c = terms[5]+b;
    require(std::abs(b)<=3 && std::abs(c)<=512,"invalid export carry");
    terms[5] = -b;
    return c;
}

inline Plain read_plain(const std::vector<U>& buffer, std::size_t i) {
    Plain row;
    for (int j=0; j<12; ++j) row[j] = buffer[j*length+i];
    return row;
}

inline Terms restore_terms(const Plain& row) {
    Terms terms{};
    for (int j=0; j<6; ++j) terms[j] = centered(row[j]*input[j],ordinary[j]);
    terms[6] = -rounded(terms.data(),6);
    require(std::abs(terms[6])<=3,"invalid ordinary lift");
    I low = terms[6];
    for (int j=0; j<6; ++j) low += terms[j]&511;
    terms[7] = centered(low,512);
    return terms;
}

inline Signed restore(Terms terms, I next) {
    terms[8] = next;
    Signed row;
    for (int j=0; j<11; ++j) row[j] = centered(dot(terms,import_weights[j]),compact[j]);
    return row;
}

// Rebuild the first six mixed-radix coefficients without the conversion weights.
struct Decoder {
    Big prefix[7];
    I inverse[6], unscale[6];
    const I* fields;

    Decoder(const I* primes, const I* scales, const Big& base) : fields(primes) {
        prefix[0] = 1;
        Big inv;
        for (int j=0; j<6; ++j) {
            const Big q = fields[j], z = scales ? scales[j] : 1;
            require(mpz_invert(inv.get_mpz_t(),prefix[j].get_mpz_t(),q.get_mpz_t()),
                    "repeated field");
            inverse[j] = inv.get_si();
            require(mpz_invert(inv.get_mpz_t(),z.get_mpz_t(),q.get_mpz_t()),
                    "invalid field scale");
            unscale[j] = inv.get_si();
            prefix[j+1] = prefix[j]*q;
        }
        require(prefix[6]>2*base,"insufficient digit range");
    }

    Big read(const I* row) const {
        Big digit = 0;
        for (int j=0; j<6; ++j) {
            const I q = fields[j];
            const I target = mod(row[j]*unscale[j],q);
            const I coefficient = mod((target-residue(digit,q))*inverse[j],q);
            mpz_addmul_ui(digit.get_mpz_t(),prefix[j].get_mpz_t(),coefficient);
        }
        if (2*digit>prefix[6]) digit -= prefix[6];
        return digit;
    }
};

inline bool signed_matches(const Signed& words, const Big& value, bool raw) {
    for (int j=0; j<11; ++j) {
        const I q = compact[j];
        if (!legal(words[j],j,raw) || mod(words[j],q)!=residue(value,q)*scale[j]%q)
            return false;
    }
    return true;
}

inline bool plain_matches(const Plain& words, const Big& value) {
    for (int j=0; j<12; ++j)
        if (words[j]!=residue(value,ordinary[j])) return false;
    return true;
}

inline void faults(Signed row, Plain wide, const Big& e, const Big& x) {
    for (int j=0; j<11; ++j) {
        const I saved = row[j];
        row[j] = centered(saved+1,compact[j]);
        require(!signed_matches(row,e,true),"missed compact fault");
        row[j] = saved;
    }
    for (int j=0; j<12; ++j) {
        const I saved = wide[j];
        wide[j] = (saved+1)%ordinary[j];
        require(!plain_matches(wide,x),"missed ordinary fault");
        wide[j] = saved;
    }
}

struct Redraw {
    Big s = 1;
    std::array<Big,5> parts;

    Redraw() {
        for (int j=0; j<5; ++j) s *= compact[j];
        for (int j=0; j<5; ++j) parts[j] = s/compact[j];
    }

    I outgoing(const Signed& row, I draw, std::size_t& exact) const {
        require(4<=draw && draw<=65532 && draw%8==4,"invalid midpoint");
        const auto terms = lift(row);
        constexpr I unit = 1L<<59;
        I estimate = terms[5]*(1L<<50)+draw*(1L<<43);
        for (int j=0; j<5; ++j) estimate += terms[j]*projection[j];
        const I nearest = (estimate+unit/2)>>59;
        if (std::abs(estimate-nearest*unit)>projection_error) return estimate>>59;
        ++exact;
        const I m = 32*(terms[5]-512*nearest)+draw/4;
        require(std::abs(m)<81 && m%2,"invalid midpoint correction");
        Big comparison = m*s;
        for (int j=0; j<5; ++j) comparison += (32*terms[j])*parts[j];
        return nearest-(comparison<0);
    }
};

inline Signed adjust(const Signed& words, I h, I incoming) {
    require(std::abs(h)<=1 && std::abs(incoming)<=1,"invalid adjustment");
    const auto& offsets = adjustment[3*(h+1)+incoming+1];
    Signed updated;
    for (int j=0; j<11; ++j) {
        I word = words[j]+offsets[j];
        if (word>=compact[j]) word -= compact[j];
        if (word<=-compact[j]) word += compact[j];
        updated[j] = word;
    }
    return updated;
}

struct Retained {
    std::size_t projected = 0, exact = 0;

    static I bucket(I c, I draw) {
        require(4<=draw && draw<=65532 && draw%8==4,"invalid midpoint");
        require(std::abs(c)<=512,"invalid carry");
        return 16*c+(draw>>3);
    }

    static bool resolved(I index) {
        const I within = index&8191;
        return 16<=within && within<8192-16;
    }

    I refine(const Redraw& refresh, const Signed& row, I previous, I draw) {
        // Account for the centered low part chosen by the ordinary import.
        // Its change to the compact digit before taking the floor is at most one.
        require(std::abs(previous)<=512,"invalid preceding carry");
        ++projected;
        const I correction = (previous+256)>>9;
        return refresh.outgoing(adjust(row,0,correction),draw,exact);
    }

    // The signed compact image and its export carries must already be verified.
    I outgoing(const Redraw& refresh, const Signed& row, I c, I previous, I draw) {
        const I index = bucket(c,draw);
        if (resolved(index)) return index>>13;
        return refine(refresh,row,previous,draw);
    }
};
} // namespace detail

inline void restart(std::vector<std::uint32_t>& image, const std::vector<std::uint16_t>& draws) {
    using namespace detail;
    require(image.size()==11*length && draws.size()==length,"incorrect checkpoint length");
    const Redraw refresh;
    const Big base = 512*refresh.s;
    const Decoder source(compact,scale,base), replay(ordinary,nullptr,base);
    std::vector<U> buffer(12*length);
    std::vector<std::int16_t> carries(length);
    auto tail = lift(read_input(image,length-1));
    const I first_in = -carry(tail);
    I incoming = first_in;
    for (std::size_t i=0; i<length; ++i) {
        const Signed row = read_input(image,i);
        Lift terms = lift(row);
        const I c = carry(terms);
        carries[i] = std::int16_t(c);
        Plain wide;
        for (int j=0; j<12; ++j) {
            wide[j] = mod(dot(terms,export_weights[j])+incoming,ordinary[j]);
            buffer[j*length+i] = U(wide[j]);
        }
        const Big e = source.read(row.data());
        const Big x = 512*e-base*c+incoming;
        require(abs(e)<=base && signed_matches(row,e,true),"invalid compact digit");
        require(abs(x)<base && plain_matches(wide,x),"invalid ordinary export");
        if (i==0 || i==253 || i+1==length) faults(row,wide,e,x);
        incoming = c;
    }
    require(incoming==-first_in,"export wrap");

    // Run the retained-image path and use the ordinary restart as an exact oracle.
    Retained retained;
    const I final_g = retained.outgoing(refresh,read_input(image,length-1),carries.back(),
                                        carries[length-2],draws.back());
    I prior_g = -final_g;
    // Cache the first low part and last carry before overwriting ordinary rows.
    auto terms = restore_terms(read_plain(buffer,0));
    const I first_low = terms[7];
    const Signed last = restore(restore_terms(read_plain(buffer,length-1)),-first_low);
    std::size_t exact = 0, bootstrap_exact = 0;
    const I first_h = -refresh.outgoing(last,draws.back(),bootstrap_exact);
    require(std::abs(first_h)<=1,"invalid redraw seed");
    incoming = first_h;
    I expected_low = first_low;
    const Big denominator = 32*base;
    for (std::size_t i=0; i<length; ++i) {
        const Plain wide = read_plain(buffer,i);
        const Big x = replay.read(wide.data());
        const I low = centered(residue(x,512),512);
        require(abs(x)<base && plain_matches(wide,x) && low==terms[7],"checkpoint readback");
        require(low==expected_low,"import lookahead");
        const auto following = i+1==length ? Terms{} : restore_terms(read_plain(buffer,i+1));
        const I next = i+1==length ? -first_low : following[7];
        expected_low = next;
        Signed restored = restore(terms,next);
        const Big e = (x-low)/512+refresh.s*next;
        require(abs(e)<=base && signed_matches(restored,e,false),"invalid restored digit");
        const I h = refresh.outgoing(restored,draws[i],exact);
        const Big remainder = 32*e+(draws[i]/4)*refresh.s-h*denominator;
        require(std::abs(h)<=1 && 0<=remainder && remainder<denominator,"incorrect redraw floor");
        const Signed fresh = adjust(restored,h,incoming);
        const Big d = e-h*base+incoming;
        require(abs(d)<=base && signed_matches(fresh,d,false),"invalid fresh digit");
        const Signed original = read_input(image,i);
        const I previous = i ? carries[i-1] : -carries.back();
        const I g = i+1==length ? final_g :
            retained.outgoing(refresh,original,carries[i],previous,draws[i]);
        const Signed updated = adjust(original,g,prior_g);
        require(signed_matches(updated,d,false),"different retained digit");
        for (int j=0; j<11; ++j) buffer[j*length+i] = U(updated[j]);
        prior_g = g;
        terms = following;
        incoming = h;
    }
    require(expected_low==-first_low,"import wrap");
    require(incoming==-first_h,"redraw wrap");
    buffer.resize(image.size());
    image.swap(buffer);
    std::printf("Checkpoint positions %zu, ordinary words %zu, compact input/restore/redraw "
                "words each %zu, exact draws %zu, rejected faults 69\n",
                length,12*length,11*length,exact);
    std::printf("Retained projected %zu, skipped %zu, exact %zu\n",
                retained.projected,length-retained.projected,retained.exact);
}
} // namespace checkpoint
