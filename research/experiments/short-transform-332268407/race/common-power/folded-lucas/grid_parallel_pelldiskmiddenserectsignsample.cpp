// Shared sixth-power scan for Y^2 + Y + 1 and Y^2 - Y + 1.
#include "grid_parallel_pelldiskmiddenserectsigncubic.hpp"

namespace paired {

struct Product {
    int left, right;
};

template <class T>
std::vector<T> read() {
    int count;
    std::cin >> count;
    std::vector<T> result(count);
    for (auto &value : result) std::cin >> value;
    return result;
}

std::istream& operator>>(std::istream& stream, Product& pair) {
    return stream >> pair.left >> pair.right;
}

struct Scan {
    std::vector<Word> bases = read<Word>();
    std::vector<Product> products = read<Product>();
    std::vector<int> columns = read<int>(), rows = read<int>();
    std::vector<Word> values, sixth, prefix;
    std::vector<int> next;
    std::array<int, 4096> heads;
    std::vector<uint8_t> mask;
    Word matches = 0, variables = 0, plus = 0, minus = 0;

    Scan() : values(bases.size() + products.size()), sixth(columns.size()),
             prefix(rows.size()+1), next(columns.size()), mask(columns.size()*rows.size(), 3) {}

    // In Montgomery form, lazy products of two representatives below 2p
    // stay below 2p since 4p < 2^64.
    static Word lazy(const Field& f, Word x, Word y) {
        Wide t = Wide(x) * y;
        Word q = Word(t) * f.neg_inverse;
        return (t + Wide(q)*f.p) >> 64;
    }

    void index(const Field& f) {
        for (size_t i = 0; i < bases.size(); i += 8) {
            Word arms[8]{};
            size_t count = std::min<size_t>(8, bases.size() - i);
            for (size_t j=0; j<count; ++j) arms[j] = f.encode(bases[i+j]);
            for (int level=0; level<14; ++level)
                for (Word& x : arms) x = lazy(f, lazy(f,x,x), x);
            for (size_t j=0; j<count; ++j)
                values[i+j] = arms[j] >= f.p ? arms[j]-f.p : arms[j];
        }
        size_t pos = bases.size();
        for (const auto& [a,b] : products)
            values[pos++] = f.mul(values[a], values[b]);
        heads.fill(-1);
        for (size_t i=0; i<columns.size(); ++i) {
            sixth[i] = f.sixth(values[columns[i]]);
            auto& slot = heads[sixth[i] % heads.size()];
            next[i] = slot;
            slot = i;
        }
    }

    void test(const Field& f, size_t row, Word inverse) {
        Word key = f.sixth(inverse);
        for (int s=heads[key % heads.size()]; s>=0; s=next[s]) {
            if (sixth[s] != key) continue;
            ++matches;
            Word x = f.mul(values[columns[s]],values[rows[row]]);
            if (x == f.one || x == f.p-f.one) continue;
            Word square = f.mul(x,x);
            Word cube = f.mul(x,square);
            bool positive = cube == f.one;
            if (!positive && cube != f.p-f.one)
                throw std::logic_error("inconsistent sixth power");
            Word check = square + f.one + (positive ? x : f.p-x);
            if (check != f.p && check != 2*f.p)
                throw std::logic_error("failed root test");
            ++variables;
            auto& cell = mask[row * columns.size()+s];
            int flag = positive ? 1 : 2;
            if (cell & flag) {
                cell ^= flag;
                if (positive) ++plus;
                else ++minus;
            }
        }
    }

    void screen(Word p) {
        Field f(p);
        index(f);
        prefix[0] = f.one;
        for (size_t j=0; j<rows.size(); ++j)
            prefix[j+1] = f.mul(prefix[j],values[rows[j]]);
        Word inv = f.power(prefix.back(),p-2);
        for (size_t j=rows.size(); j-- > 0;) {
            test(f,j,f.mul(inv,prefix[j]));
            inv = f.mul(inv,values[rows[j]]);
        }
        if (inv != f.one) throw std::logic_error("invalid product inverse");
    }
};
} // namespace paired

int main() {
    rlimit cap{10,11};
    if (setrlimit(RLIMIT_CPU,&cap)) return 2;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    paired::Scan scan;
    auto primes = paired::read<Word>();
    if (!std::cin || scan.columns.empty() || scan.rows.empty()) return 3;
    for (auto p : primes) scan.screen(p);
    std::cout.write(reinterpret_cast<char*>(scan.mask.data()),scan.mask.size());
    std::cerr << "primes, powers, products " << primes.size() << ' ' << scan.bases.size() << ' '
              << scan.products.size() << "\nsixths, hits, plus, minus " << scan.matches << ' '
              << scan.variables << ' ' << scan.plus << ' ' << scan.minus << "\nCPU "
              << double(clock())/CLOCKS_PER_SEC << '\n';
}
