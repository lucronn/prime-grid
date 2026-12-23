"""Stage one live signed checkpoint and square it on all twelve ordinary planes."""

from math import prod
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

from gfn_aligned_octet_boundary import Boundary, REPLAY
from gfn_aligned_octet_carry import FIXED, FiveField, N, R, choose
from gfn_aligned_octet_kernel import KERNEL, PLAN, generate, plan_text, vector_transfer
from gfn_aligned_octet_second import fixture
from gfn_aligned_octet_shift import reduced_axes, source
from gfn_aligned_octet_transform import arithmetic, initializer, rounded
from gfn_dither import shift, square, value
from gfn_five_sources import _replace


def short_carry(base):
    rng = Random(20261222037)
    checks = 0
    for length in (4, 16, 32):
        limit = base + (1 << 24)
        for digits in ([limit]*length, [-limit, 0, limit, -1]*(length//4),
                       [rng.randint(-limit, limit) for _ in range(length)]):
            for a in (1, 3, 1, 3):
                target = a*value(digits, base)**2 % (base**length+1)
                low, mid, top = [], [], []
                for c in square(digits):
                    q, r = divmod(a*c+base//2, base)
                    h, s = divmod(q+base//2, base)
                    low.append(r-base//2)
                    mid.append(s-base//2)
                    top.append(h)
                digits = [r+s+h for r, s, h in zip(low, shift(mid), shift(shift(top)), strict=True)]
                assert max(map(abs, digits)) <= limit and value(digits, base) == target
                checks += 1
    print("Short modular steps", checks)


HOST = r"""
constexpr int count = 12;
constexpr I ordinary[count] = ORDINARY_FIELDS;
constexpr I factors[5] = INPUT_WEIGHTS;
constexpr I correction[6] = CORRECTION_WEIGHTS;
constexpr I matrix[count][6] = OUTPUT_WEIGHTS;
constexpr I wrong_scale[count] = REPLAY_SCALE;
using Signed = std::array<S,fields>;
using Row = std::array<U,count>;
const Big limit = base+(1<<24);
const Big half = base/2;

I center(I value, I q) {
    const I v = mod(value,q);
    return v>q/2 ? v-q : v;
}

bool stage(const Signed& input, Row& output, I& k) {
    for (int j=0; j<fields; ++j)
        if (input[j]<=-I(primes[j]) || input[j]>=I(primes[j])) return false;
    I terms[5];
    I sum = correction[5]*input[5];
    for (int j=0; j<5; ++j) {
        terms[j] = center(input[j]*factors[j],primes[j]);
        sum += terms[j]*correction[j];
    }
    k = center(sum,primes[5]);
    if (std::abs(k)>514) return false;
    for (int j=0; j<count; ++j) {
        I total = k*matrix[j][5];
        for (int t=0; t<5; ++t) total += terms[t]*matrix[j][t];
        output[j] = U(mod(total,ordinary[j]));
    }
    return true;
}

// Recompute all prefixes and inverses from the ordinary primes alone.
struct Garner {
    Big prefix[count+1];
    I inverse[count];

    Garner() {
        prefix[0] = 1;
        for (int j=0; j<count; ++j) {
            const I q = ordinary[j];
            const I weight = residue(prefix[j],q);
            inverse[j] = dither_ntt::detail::power(U(weight),U(q-2),U(q));
            assert(weight*inverse[j]%q==1);
            prefix[j+1] = prefix[j]*long(q);
        }
        assert(prefix[6]>2*limit && prefix[count]>2*size*limit*limit);
    }

    Big read(const Row& row, int used) const {
        Big d = 0;
        for (int j=0; j<used; ++j) {
            const I q = ordinary[j];
            const I term = mod((I(row[j])-residue(d,q))*inverse[j],q);
            mpz_addmul_ui(d.get_mpz_t(),prefix[j].get_mpz_t(),term);
        }
        if (2*d>prefix[used]) d -= prefix[used];
        return d;
    }

    bool verify(const Signed& input, const Row& row, Big& d) const {
        d = read(row,6);
        if (abs(d)>base) return false;
        for (int j=0; j<count; ++j)
            if (row[j]!=residue(d,ordinary[j])) return false;
        for (int j=0; j<fields; ++j) {
            const I q = primes[j], w = input[j];
            if (w<=-q || w>=q || mod(w*out_scale[j],q)!=residue(d,q)) return false;
        }
        return true;
    }
};

Row load(const std::vector<U>& data, int i) {
    Row row;
    for (int j=0; j<count; ++j) row[j] = data[j*size+i];
    return row;
}

void faults(const Garner& decoder, const Signed& input, const Row& row) {
    Big d;
    for (int j=0; j<fields; ++j) {
        Signed damaged = input;
        damaged[j] = S(mod(I(input[j])+1,primes[j]));
        assert(!decoder.verify(damaged,row,d));
        Row altered;
        I k;
        assert(!stage(damaged,altered,k) || !decoder.verify(damaged,altered,d));
        damaged[j] = S(primes[j]);
        assert(!stage(damaged,altered,k));
    }
    for (int j=0; j<count; ++j) {
        Row damaged = row;
        damaged[j] = U((row[j]+1)%ordinary[j]);
        assert(!decoder.verify(input,damaged,d));
        damaged[j] = U(ordinary[j]);
        assert(!decoder.verify(input,damaged,d));
    }
}

void checkpoint(std::vector<U>& data, const Digits& high, const Digits& low,
                const Garner& decoder) {
    const Big split = ((base>>9)-1)>>9;
    int probes = 0, negative_words = 0;
    I low_k = 515, high_k = -515;
    std::array<int,count> changed{};
    for (int i=0; i<size; ++i) {
        Signed input;
        for (int j=0; j<fields; ++j) {
            input[j] = S(data[j*size+i]);
            negative_words += input[j]<0;
        }
        Row output;
        I k;
        assert(stage(input,output,k));
        low_k = std::min(k,low_k);
        high_k = std::max(k,high_k);
        for (int j=0; j<count; ++j) data[j*size+i] = output[j];
        const Row saved = load(data,i);
        Big recovered;
        assert(decoder.verify(input,saved,recovered));
        const Big exact = split*long(high[i])+long(low[i]);
        assert(exact==recovered);
        for (int j=0; j<count; ++j) {
            const I expected = residue(exact,ordinary[j]);
            assert(saved[j]==expected);
            changed[j] += saved[j]!=expected*wrong_scale[j]%ordinary[j];
        }
        if (i==0 || i==253 || i==size-1) {
            faults(decoder,input,saved);
            ++probes;
        }
    }
    int wrong = 0;
    for (int n : changed) {
        assert(n);
        wrong += n;
    }
    assert(probes==3 && negative_words>0 && low_k<0 && high_k>0);
    std::cout << "Export digits, signed negatives, min/max k, bad scale, fault checks "
              << size << " " << negative_words << " " << low_k << " " << high_k << " "
              << wrong << " " << probes*(3*fields+2*count) << std::endl;
}

struct Parts {
    Big low, middle, high, quotient;
};

void divide(const Big& x, Big& quotient, Big& digit) {
    const Big biased = x+half;
    mpz_fdiv_qr(quotient.get_mpz_t(),digit.get_mpz_t(),
                biased.get_mpz_t(),base.get_mpz_t());
    digit -= half;
    assert(-half<=digit && digit<half);
}

Parts split_coefficient(const Big& x) {
    Parts result;
    divide(x,result.quotient,result.low);
    divide(result.quotient,result.high,result.middle);
    assert(abs(result.high)<=size+1);
    return result;
}

void compare(std::vector<U>& data, const Digits& high, const Digits& low,
             const Garner& decoder) {
    const auto hh = square_high(high);
    Oracle oracle(high,hh);
    oracle.advance(size-1);
    auto older = split_coefficient(decoder.read(load(data,size-2),count));
    auto previous = split_coefficient(decoder.read(load(data,size-1),count));
    Big previous_z = -(previous.quotient+older.high);
    older.high = -older.high;
    previous.middle = -previous.middle;
    previous.high = -previous.high;
    int wrap = 0, samples = 0;
    Big max_digit = 0, max_top = 0;
    for (int i=0; i<size; ++i) {
        const Big exact = oracle.advance(i);
        const Row row = load(data,i);
        const Big reconstructed = decoder.read(row,count);
        assert(reconstructed==exact);
        for (int j=0; j<count; ++j) assert(row[j]==residue(exact,ordinary[j]));
        if (i==0 || i==1 || i==253 || i==size/2-1 || i==3*size/4+17 || i==size-1) {
            assert(exact==direct(i,high,low));
            ++samples;
        }
        const auto current = split_coefficient(reconstructed);
        const Big digit = current.low+previous.middle+older.high;
        const Big z = current.quotient+previous.high;
        assert(digit==exact-base*z+previous_z && abs(digit)<=limit);
        if (abs(digit)>max_digit) max_digit = abs(digit);
        if (abs(current.high)>max_top) max_top = abs(current.high);
        if (i==0) wrap += digit!=current.low-previous.middle-older.high;
        if (i==1) wrap += digit!=current.low+previous.middle-older.high;
        for (int j=0; j<count; ++j) data[j*size+i] = U(residue(digit,ordinary[j]));
        assert(decoder.read(load(data,i),6)==digit);
        older = previous;
        previous = current;
        previous_z = z;
    }
    assert(samples==6 && wrap==2);
    std::cout << "Squared ordinary residues, direct dots, wrong wraps, max top, max digit "
              << count*size << " " << samples << " " << wrap << " "
              << max_top << " " << max_digit << std::endl;
}

void consume(std::vector<U>& data, const std::vector<uint16_t>& draws) {
    Digits high(size), low(size);
    first_carry(data,draws,high,low);
    const Garner decoder;
    checkpoint(data,high,low,decoder);
    for (int j=0; j<count; ++j)
        dither_ntt::square(data.data()+j*size,U(ordinary[j]),21);
    compare(data,high,low,decoder);
}
"""


def build(group):
    plan = Boundary(group)
    assert not set(plan.fields).intersection(REPLAY[:6])
    assert prod(REPLAY) > 2*N*(plan.base+2**24)**2
    assert 3*N*(plan.base+2**24)**2 < (3*N+1)*plan.base**2
    host = fixture(group)
    start = host.index("Big exact_quotient(")
    end = host.index("int connected() {", start)
    host = host[:start] + HOST + host[end:]
    host = _replace(host, "constexpr I scales[]", "[[maybe_unused]] constexpr I scales[]")
    host = _replace(host, "std::vector<U> data(words);", "std::vector<U> data(count*size);")
    host = _replace(host, "second(data,draws,rng,bank.data());", "consume(data,draws);")
    for token, values in (("ORDINARY_FIELDS", REPLAY), ("INPUT_WEIGHTS", plan.factors),
                          ("CORRECTION_WEIGHTS", plan.correction),
                          ("OUTPUT_WEIGHTS", [initializer(r) for r in plan.reduction]),
                          ("REPLAY_SCALE", [pow(R, -2, p) for p in REPLAY])):
        host = _replace(host, token, initializer(values))
    return '#include "gfn_dither_ntt.h"\n' + host


def study(folder):
    left, right = reduced_axes()
    chosen, _ = choose(lambda: (left, right))
    group = left[2660][1] + right[1809][1]
    assert prod(group) == 1136119556520794264209259743558914178603810817
    short_carry(512*prod(group))
    plans = [FiveField(group, chosen[2660], a) for a in (1, 3)]
    (folder / rounded.LAYOUT).write_text(source(False))
    (folder / rounded.ARITHMETIC).write_text(arithmetic(group+FIXED))
    (folder / KERNEL).write_text(vector_transfer(generate("forward"), True, source_count=6))
    (folder / PLAN).write_text("".join(plan_text(p, "forward") for p in plans))
    body = folder / "export.cpp"
    body.write_text(build(group))
    run(["clang++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "-I", folder,
         "-I", rounded.ROOT, "-isystem", "/opt/homebrew/include", "-L/opt/homebrew/lib",
         body, "-lgmpxx", "-lgmp", "-o", folder / "export"], check=True, timeout=30)
    run([folder / "export"], check=True, timeout=45)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the signed arithmetic checks")
    with TemporaryDirectory() as tmp:
        study(Path(tmp))
