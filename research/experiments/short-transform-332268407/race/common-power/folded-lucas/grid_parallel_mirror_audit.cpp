// Verify the full population by adding integer weights for prime powers.
// Every prime divisor above 65536 leaves a gap of at least 16 binary digits.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <vector>

#ifdef NDEBUG
#error Checks required.
#endif

using Int = uint64_t;
constexpr Int end_d = Int{1} << 27;
constexpr Int end_j = Int{1} << 33;
constexpr Int chunk = Int{1} << 20;
constexpr unsigned char struck = 64;

static int log_floor(Int x) {
    return 63-__builtin_clzll(x);
}

struct Line {
    Int step, first;
    int weight;
};

static std::vector<Line> powers(Int residue) {
    std::vector<Line> lines;
    std::vector<bool> composite(65537);
    for (Int p=2; p<=65536; ++p) {
        if (composite[p]) continue;
        for (Int x=p*p; x<=65536; x+=p) composite[x] = true;
        if (p < 5) continue;
        for (Int q=p; q<end_j; q*=p) {
            // q is its own inverse mod 6. Find the first 6k+residue divisible by q.
            Int k = (q*(q*residue%6)-residue)/6;
            lines.push_back({q, k, log_floor(p)});
        }
    }
    return lines;
}

static Line progression(Int q, Int root, Int residue, int slot) {
    // Lift root to the desired residue class, then change coordinates to k.
    while (root%6 != residue) root += q;
    return {q, (root-residue)/6, slot};
}

int main(int argc, char** argv) {
    assert(argc==3);
    auto start = std::clock();
    std::ifstream input(argv[1]);
    assert(input);
    std::vector<Line> j_roots, d_roots;
    std::vector<int> j_hits, d_hits;
    Int q, r, size;
    while (input >> q >> r >> size) {
        int slot = int(j_hits.size());
        j_hits.push_back(0);
        d_hits.push_back(0);
        j_roots.push_back({q,r,slot});
        j_roots.push_back({q,q-r,slot});
        for (Int i=0; i<size; ++i) {
            Int d;
            input >> d;
            assert(input && d>0 && d<q);
            d_roots.push_back({q,d,slot});
        }
    }
    assert(input.eof() && j_roots.size()==2*67086 && d_roots.size()==4*33605);
    Int eligible = 0, excluded = 0;
    std::vector<bool> good_d(end_d), good_next(end_d);
    std::vector<unsigned char> score(chunk);
    for (Int offset : {1,5}) {
        auto schedule = powers(offset);
        std::vector<Line> roots;
        for (auto item : j_roots)
            roots.push_back(progression(item.step,item.first,offset,item.weight));
        Int stop = (end_j+5-offset)/6;
        for (Int lo=0; lo<stop; lo+=chunk) {
            Int length = std::min(chunk,stop-lo);
            std::fill(score.begin(),score.end(),0);
            for (auto& line : schedule) {
                Int k = line.first;
                for (; k<length; k+=line.step) score[k] += line.weight;
                line.first = k-length;
            }
            for (Int i=0; i<length; ++i) {
                Int k = i+lo, j = 6*k+offset;
                bool smooth = int(score[i]) > log_floor(j)-16;
                if (j<end_d) good_d[j] = smooth;
                if (offset==1 && k<end_d) good_next[k] = smooth;
                score[i] = smooth && j>=289;
                eligible += score[i];
            }
            for (auto& line : roots) {
                Int k = line.first;
                for (; k<length; k+=line.step) {
                    if (score[k]) {
                        ++j_hits[line.weight];
                        excluded += score[k] == 1;
                        score[k] = struck;
                    }
                }
                line.first = k-length;
            }
        }
    }
    assert(eligible==694031743 && excluded==31643255);
    Int valid = 0, lost = 0;
    std::vector<bool> removed(end_d);
    for (Int d=1; d<end_d; ++d) valid += good_d[d] && good_next[d];
    for (auto [p,first,slot] : d_roots) {
        for (Int d=first; d<end_d; d+=p) {
            if (!good_d[d] || !good_next[d]) continue;
            ++d_hits[slot];
            lost += !removed[d];
            removed[d] = true;
        }
    }
    assert(valid==6723555 && lost==307738);
    std::ofstream output(argv[2]);
    for (size_t i=0; i<j_hits.size(); ++i)
        output << j_hits[i] << " " << d_hits[i] << "\n";
    output.close();
    assert(output);
    std::printf("Weighted sieve exclusions %llu and %llu, CPU s %.4f\n",
                (unsigned long long)excluded, (unsigned long long)lost,
                double(std::clock()-start)/CLOCKS_PER_SEC);
}
