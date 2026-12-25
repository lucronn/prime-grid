// Exact modular rank <= 4 test for the Pell bridge. C++17, assertions on.
// Input: one five-column positive kappa per line. Output: kappa and six
// flags (4 = at most four products, 5 = exactly five). With --pass, emit
// only the five input columns of rows whose six flags are all 4.
// With --exact, replace the flags by exact counts for the interactive map.
#include "gfn_family_four_sign_pell24_output_bridge_common.h"

#include <sstream>
#include <string>
#include <string_view>
#include <unordered_set>

namespace {
using bridge::Row;
using I = bridge::Integer;
using Basis = std::array<Row,5>;
constexpr I stride = 1 << 19;
using Code = std::uint64_t;

// Four independent words have a primitive integer normal of Euclidean
// norm <= sqrt(10)^4 by Hadamard. The nonzero minors stay nonzero in
// each destination field. Coordinate axes extend any smaller rank.
Code pack(const Row& h) {
    Code code = 0;
    for (I a : h) code = code*128+std::abs(a);
    return code;
}

struct Catalog {
    std::unordered_set<Code> normals;
    std::vector<Row> forms;
    std::vector<std::array<int,2>> pairs;
    std::vector<std::array<int,3>> triples;

    // The basis spans normals vanishing on the words chosen so far.
    // Impose one more relation by fraction-free elimination. Starting
    // at 1, B -> 8 B^2 bounds entries through four steps by 2^45.
    void grow(const Basis& basis, int dim, int start, int mask) {
        const int end = int(forms.size())-dim+2;
        for (int k = start; k < end; ++k) {
            const Row& word = forms[k];
            if (dim == 2) {
                I a = bridge::dot(basis[0],word), b = bridge::dot(basis[1],word);
                Row h{};
                int support = 0;
                for (int i = 0; i < 5; ++i) {
                    h[i] = b*basis[0][i]-a*basis[1][i];
                    if (h[i]) support |= 1 << i;
                }
                if (support != mask) continue;
                auto [lo,hi] = std::minmax_element(h.begin(),h.end());
                if (*lo < 0 && *hi > 0) continue;
                h = bridge::primitive(h);
                assert(bridge::dot(h,h) <= 10000);
                normals.insert(pack(h));
                continue;
            }
            int pivot = 0;
            while (pivot < dim && !bridge::dot(basis[pivot],word)) ++pivot;
            if (pivot == dim) continue;
            I scale = bridge::dot(basis[pivot],word);
            Basis next{};
            int n = 0;
            for (int i = 0; i < dim; ++i) {
                if (i == pivot) continue;
                I v = bridge::dot(basis[i],word);
                for (int j = 0; j < 5; ++j)
                    next[n][j] = scale*basis[i][j]-v*basis[pivot][j];
                ++n;
            }
            grow(next,dim-1,k+1,mask);
        }
    }

    Catalog() {
        // Reflection in each coordinate preserves the word box. For every
        // zero slot of a nonnegative normal we can use an axis, and delete
        // this slot from all other words before primitive rescaling. The
        // remaining orthogonal words necessarily have both signs.
        const auto words = bridge::words();
        normals.reserve(145000);
        for (int mask = 1; mask < 32; ++mask) {
            Basis basis{};
            int dim = 0;
            for (int i = 0; i < 5; ++i)
                if (mask >> i & 1) basis[dim++][i] = 1;
            if (dim < 2) continue;  // All five target entries are nonzero.
            forms.clear();
            for (const Row& w : words) {
                assert(bridge::dot(w,w) <= 10);
                if (*std::min_element(w.begin(),w.end()) >= 0) continue;
                int support = 0;
                for (int i = 0; i < 5; ++i) if (w[i]) support |= 1 << i;
                if (!(support & ~mask)) forms.push_back(w);
            }
            grow(basis,dim,0,mask);
        }
        assert(normals.size() == 141112);
        std::set<std::array<int,2>> left;
        std::set<std::array<int,3>> right;
        int directions = 0;
        for (Code code : normals) {
            std::array<int,5> h{};
            int length = 0;
            for (int i = 4; i >= 0; --i) {
                h[i] = int(code%128);
                code /= 128;
                length += h[i] != 0;
            }
            directions += 1 << (length-1);
            left.insert({h[0],h[1]});
            right.insert({h[2],h[3],h[4]});
        }
        assert(directions == 2182552 && left.size() == 973 && right.size() == 5520);
        // The triple can be oriented up to overall sign. Keep both pair
        // orientations, including the case of an all-zero triple.
        for (auto h : left) for (int signs = 0; signs < 4; ++signs) {
            auto x = h;
            for (int i = 0; i < 2; ++i) if (signs >> i & 1) x[i] = -x[i];
            pairs.push_back(x);
        }
        for (auto h : right) for (int signs = 0; signs < 8; ++signs) {
            auto x = h;
            for (int i = 0; i < 3; ++i) if (signs >> i & 1) x[i] = -x[i];
            if (x >= std::array<int,3>{}) triples.push_back(x);
        }
        auto dedup = [](auto& list) {
            std::sort(list.begin(),list.end());
            list.erase(std::unique(list.begin(),list.end()),list.end());
        };
        dedup(pairs);
        dedup(triples);
        assert(pairs.size() == 3809 && triples.size() == 21577);
    }

    bool four(const Row& kappa, I t) const {
        const I q = 1+stride*t;
        // Evaluate 2 kappa_i U / p_i in the actual field, without assuming
        // a rational lift for four terms.
        Row weight{};
        for (int i = 0; i < 5; ++i) {
            I value = 2*kappa[i];
            for (int j = 0; j < 5; ++j)
                if (j != i) value = value*(1+stride*bridge::sources[j])%q;
            assert(value != 0);
            weight[i] = value;
        }
        // Store every matching pair: two different pairs can have the
        // same modular sum, but only one need complete a legal normal.
        auto bucket = [](I n) { return (std::uint32_t(n)*2654435761u) >> 18; };
        std::array<int,16384> head{};
        std::array<int,4096> next, residue;
        for (int i = 0; i < int(pairs.size()); ++i) {
            auto [x,y] = pairs[i];
            I key = (x*weight[0]+y*weight[1])%q;
            if (key < 0) key += q;
            residue[i] = int(key);
            auto& start = head[bucket(key)];
            next[i] = start;
            start = i+1;
        }
        for (auto [z,u,v] : triples) {
            I key = -(z*weight[2]+u*weight[3]+v*weight[4])%q;
            if (key < 0) key += q;
            for (int pos = head[bucket(key)]; pos; pos = next[pos-1]) {
                if (residue[pos-1] != key) continue;
                auto [x,y] = pairs[pos-1];
                Row h{x,y,z,u,v};
                if (normals.count(pack(h))) {
                    assert(bridge::dot(h,weight)%q == 0);
                    return true;
                }
            }
        }
        return false;
    }
};
// For a row passing the four-product test, check three and then two.
// At either rank the field equations lift to rational equations. One
// short word cannot cover all five coordinates.
struct ShortRows {
    std::vector<Row> forms = bridge::words();
    std::set<bridge::Plane> planes = bridge::positive_planes(forms);
    std::array<std::vector<Row>,5> lists;
    std::array<bridge::Destination,6> tests;

    ShortRows() {
        for (int i = 0; i < 5; ++i) lists[i] = bridge::normals(forms,i);
        for (int f = 0; f < 6; ++f) tests[f].init(bridge::fields[f], lists);
    }

    int products(const Row& kappa, int f) {
        auto& test = tests[f];
        if (!test.cheap(kappa,forms)) return 4;
        Row target{};
        for (int i = 0; i < 5; ++i) target[i] = kappa[i]*test.scale[i];
        for (const auto& [a,b] : planes) {
            // The two nonnegative boundary rays have a zero in
            // different positions, giving independent pivot columns.
            int i = int(std::find(a.begin(),a.end(),0)-a.begin());
            int j = int(std::find(b.begin(),b.end(),0)-b.begin());
            assert(i < 5 && j < 5 && i != j);
            int k = 0;
            while (k < 5 && !bridge::minor(a,b,target,i,j,k)) ++k;
            if (k == 5) return 2;
        }
        return 3;
    }
};
} // namespace

#ifndef PELL_BRIDGE_FOUR_LIBRARY
int main(int argc, char** argv) {
    bool pass = argc == 2 && std::string_view(argv[1]) == "--pass";
    bool exact = argc == 2 && std::string_view(argv[1]) == "--exact";
    if (argc != 1 && !pass && !exact) return 2;
    const Catalog catalog;
    // Prior exact controls at the unit lift. The four positive 2090
    // controls have normal (3,0,0,1,-852/z). Perturb the last coordinate.
    for (I t : bridge::fields)
        assert(catalog.four({1,1,1,1,1},t) == (t == 2105));
    for (I z : {142,213,284,852}) {
        assert(catalog.four({63,70,112,90,z},2090));
        assert(!catalog.four({63,70,112,90,z+1},2090));
    }
    std::cerr << "Normals, signed pair and triple probes " << catalog.normals.size()
              << ' ' << catalog.pairs.size() << ' ' << catalog.triples.size() << '\n';
    std::array<int,7> counts{};
    std::string line;
    while (std::getline(std::cin,line)) {
        std::istringstream in(line);
        Row kappa;
        for (I& k : kappa) if (!(in >> k) || k < 1 || k > bridge::limit) return 2;
        if (!(in >> std::ws).eof() || std::accumulate(kappa.begin(),kappa.end(),0) > bridge::limit)
            return 2;
        std::array<int,6> flags{};
        int misses = 0;
        for (int i = 0; i < 6; ++i) {
            flags[i] = catalog.four(kappa,bridge::fields[i]) ? 4 : 5;
            if (exact && flags[i] == 4) {
                static ShortRows rows;
                flags[i] = rows.products(kappa,i);
            }
            misses += flags[i] == 5;
        }
        ++counts[misses];
        if (pass && misses) continue;
        for (int i = 0; i < 5; ++i) std::cout << (i ? " " : "") << kappa[i];
        if (!pass) for (int n : flags) std::cout << ' ' << n;
        std::cout << '\n';
    }
    std::cerr << "Histogram by number of fields requiring five products";
    for (int n : counts) std::cerr << ' ' << n;
    std::cerr << '\n';
}
#endif
