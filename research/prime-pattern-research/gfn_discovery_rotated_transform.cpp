// Single-threaded signed octet replay. The generated header provides the
// physical column passes, including their original bit and lane permutations.
#include <algorithm>
#include <cassert>
#include <cstdlib>
#include <replay.hpp>

namespace {
using namespace pair_transform;
using dither_ntt::detail::power;
using oriented::I;

struct Field {
    U q, sigma, scale, limit, radix;
};
#include <cases.hpp>

struct Correction {
    S plus, minus;
};

// Keep the split and inverse roots. Change only the wrapped square root,
// then batch-invert 1-v² for v = t/C^8 as in gfn_skip_divide8_native.
std::vector<Correction> prepare(Bank& bank, U c, U q) {
    const W wrap = power(power(c,q-2,q),8,q);
    std::vector<Correction> table(deep);
    W product = 1;
    for (int i=0; i<deep; ++i) {
        const auto root = detail::load<deep>(&bank,2*deep+i,S(q));
        const W t = W(I(root.value)+q)%q;
        const W v = t*wrap%q;
        table[i] = {S(v),S(product)};
        bank.tail[deep+i] = oriented::encode(U(v),q).quotient;
        product = product*(q+1-v*v%q)%q;
    }
    assert(product);
    W inverse = power(U(product),q-2,q);
    for (int i=deep-1; i>=0; --i) {
        const W v = U(table[i].plus);
        const W reciprocal = inverse*U(table[i].minus)%q;
        const W ratio = (q-v)*reciprocal%q;
        const U plus = U(ratio*(1+v)%q);
        const U minus = U(ratio*(q-1+v)%q);
        // For the two signed roots the factors are v/(v-1) and v/(v+1).
        assert(plus*(v+q-1)%q==v && minus*(v+1)%q==v);
        table[i] = {oriented::encode(plus,q).quotient,oriented::encode(minus,q).quotient};
        inverse = inverse*(q+1-v*v%q)%q;
    }
    assert(inverse==1);
    return table;
}

S wide_fold(S x, S q) {
    const S d = oriented::rounded_high(x,4);
    return S(U(x)-U(d)*U(q));
}

S prefix(S* row, S quotient, S q, bool inclusive) {
    S total = 0;
    for (int i=0; i<8; ++i) {
        const S before = total;
        total = wide_fold(total+row[i],q);
        row[i] = inclusive ? total : before;
    }
    const Root factor = {oriented::rounded_high(quotient,q),quotient};
    return oriented::times(total,factor,q);
}

void rotated(S* x, S q, const Bank* bank, int start, Correction pair, bool inclusive) {
    const Root root = detail::load<deep>(bank,start+deep,q);
    // Negate the root explicitly to obtain the raw second octet without
    // the ordinary negative child's extra half fold.
    detail::square8<false>(x,root,q,-q);
    detail::square8<false>(x+8,{-root.value,-root.quotient},q,-q);
    const S da = prefix(x,pair.plus,q,inclusive);
    const S db = prefix(x+8,pair.minus,q,inclusive);
    const S common = wide_fold(da+db,q);
    const S difference = wide_fold(da-db,q);
    const Root inverse = detail::load<deep,true>(bank,start,q);
    for (int i=0; i<8; ++i) {
        const S a = x[i], b = x[8+i];
        x[i] = detail::fold(common-a-b,-q);
        x[i+8] = detail::floor_times(difference-a+b,inverse,q);
    }
}

void weight(std::vector<U>& words, U step, U q) {
    Root roots[8];
    W factor = 1;
    for (auto& root : roots) {
        root = oriented::encode(U(factor),q);
        factor = factor*step%q;
    }
    for (int i=0; i<size; ++i)
        words[i] = U(oriented::times(S(words[i]),roots[i&7],S(q)));
}

U residue(I x, U q) {
    return U((x%q+q)%q);
}

// The geometric series has i+1 nonwrapped products at degree i and
// size-1-i wrapped products. Add the three perturbations independently.
void dense(const Field& f, std::vector<U>& input, std::vector<U>& expected,
           std::mt19937& rng) {
    const U q = f.q;
    std::vector<U> geometric(size);
    W term = 1;
    for (U& x : geometric) {
        x = U(term);
        term = term*17%q;
    }
    const W inv = power(f.sigma,q-2,q);
    const int positions[] = {0,17,size-1};
    const W delta[] = {(2*q-inv-geometric[0])%q,(inv+q-geometric[17])%q,29};
    input = geometric;
    for (int j=0; j<3; ++j) {
        auto& x = input[positions[j]];
        x = U((x+delta[j])%q);
    }
    for (U& x : input) {
        x = U(W(x)*f.sigma%q);
        if (x && (rng()&1)) x -= q;
    }
    assert(residue(S(input[0]),q)==q-1 && residue(S(input[17]),q)==1);
    input[0] = q-1;
    input[17] = 1u-q;
    for (int i=0; i<size; ++i) {
        const I count = I(i+1)-I(size-i-1)*I(term);
        I coefficient = (count%q)*geometric[i]%q;
        for (int j=0; j<3; ++j) {
            const int k = i-positions[j];
            const I cross = I(2*delta[j]*geometric[(k+size)%size]%q);
            coefficient += k<0 ? -cross : cross;
        }
        expected[i] = residue(coefficient,q);
    }
    for (int j=0; j<3; ++j) {
        for (int k=0; k<3; ++k) {
            const int at = positions[j]+positions[k];
            const I correction = I(delta[j]*delta[k]%q);
            auto& x = expected[at%size];
            x = residue(x+(at<size ? correction : -correction),q);
        }
    }
    if (f.radix) {
        // Solve (J-C)k = Jc directly, including k_n = -k_0 at the wrap.
        const W c = f.radix;
        W polynomial = 0;
        for (int i=size-1; i>=0; --i) polynomial = (polynomial*c+expected[i])%q;
        const U divisor = (1+power(f.radix,size,q))%q;
        assert(divisor);
        const W first = polynomial*power(divisor,q-2,q)%q;
        W next = q-first;
        for (int i=size-1; i>=0; --i) {
            next = (expected[i]+next*c)%q;
            expected[i] = U(next);
        }
        assert(expected[0]==first);
    }
    for (auto& x : expected) x = U(W(x)*f.scale%q);
}

void check(const Field& f, Bank& bank, std::mt19937& rng) {
    const U q = f.q;
    detail::make_roots(&bank,q);
    assert(bank.first[0].value==S(q) && bank.first[0].quotient==-S(q));
    std::vector<U> data(size), expected(size);
    dense(f,data,expected,rng);
    const S original_root = bank.tail[deep+7];
    std::vector<Correction> correction;
    if (f.radix) {
        correction = prepare(bank,f.radix,q);
        weight(data,f.radix,q);
    }
    auto damaged = data;
    int bad_prefix = 0, bad_sign = 0;
    auto terminal = [&](S* x, S prime, const Bank* w, int start) {
        if (!f.radix) {
            detail::terminal(x,prime,w,start);
            return;
        }
        const auto pair = correction[start-deep];
        if (start==deep+7) {
            Lane inclusive, positive;
            std::copy_n(x,16,inclusive.begin());
            positive = inclusive;
            rotated(inclusive.data(),prime,w,start,pair,true);
            rotated(positive.data(),prime,w,start,{pair.plus,pair.plus},false);
            rotated(x,prime,w,start,pair,false);
            for (int i=0; i<16; ++i) {
                bad_prefix += (I(inclusive[i])-x[i])%prime!=0;
                bad_sign += (I(positive[i])-x[i])%prime!=0;
            }
            return;
        }
        rotated(x,prime,w,start,pair,false);
    };
    replay(data.data(),&bank,terminal);
    if (f.radix) assert(bad_prefix && bad_sign);
    // Damage one wrapped root, preserving its split and inverse counterparts.
    bank.tail[deep+7] = f.radix ? original_root : bank.tail[deep+6];
    replay(damaged.data(),&bank,terminal);
    int missing = 0;
    if (f.radix) {
        for (int i=0; i<size; ++i) missing += residue(S(data[i]),q)!=expected[i];
        assert(missing>0);
        const U inverse = power(f.radix,q-2,q);
        weight(data,inverse,q);
        weight(damaged,inverse,q);
    }
    int bad_root = 0, bad_scale = 0, negative = 0, positive = 0;
    I peak = 0;
    for (int i=0; i<size; ++i) {
        const S x = S(data[i]);
        peak = std::max(peak,std::abs(I(x)));
        assert(residue(x,q)==expected[i] && peak<=f.limit);
        negative += x<0;
        positive += x>0;
        bad_root += residue(S(damaged[i]),q)!=expected[i];
        bad_scale += 4*W(expected[i])%q!=expected[i];
    }
    assert(bad_root && bad_scale && negative && positive);
    std::cout << q << " " << f.radix << " " << peak << " " << f.limit << " "
              << bad_root << " " << bad_scale << " " << missing << " "
              << bad_prefix << " " << bad_sign << std::endl;
}
} // namespace

int main() {
    verify_vector<256,16>();
    verify_vector<16,1>();
    verify_vector<1,16>();
    verify_vector<16,256>();
    std::mt19937 rng(20261222918ULL & 0xffffffffu);
    std::vector<Bank> bank(1);
    std::cout << "q C_mod_q peak bound bad_root bad_scale omitted_undo prefix sign\n";
    for (const auto& f : cases) check(f,bank[0],rng);
}
