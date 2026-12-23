// Count all translations and positive disjoint row spacings of 22 side marks.
// See prime_thirteen_sides.md. Compile as C++17 with assertions enabled.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable the coverage checks.
#endif

namespace {
constexpr int limit = 536'838'145;
constexpr int wheel = 9'699'690;  // product of primes through 19
constexpr int first_large = 78;   // leftmost mark exceeds 71
using Word = std::uint64_t;
using Pair = std::pair<int,int>;
using Cells = std::vector<Pair>;
static_assert(limit / wheel < 64);

bool prime(int n) {
    if (n < 2) return false;
    for (int i = 2; i*i <= n; ++i)
        if (n % i == 0) return false;
    return true;
}

Cells clues(int op, int drop) {
    Cells result;
    for (int r = 0; r <= 12; ++r) {
        for (int x = -6; x <= 6; ++x) {
            if (x == 0 || !prime(14'933'623 + 30'030*r + x)) continue;
            result.emplace_back(op & 2 ? 12-r : r, op & 1 ? -x : x);
        }
    }
    assert(result.size() == 22);
    if (drop >= 0) result.erase(result.begin()+drop);
    return result;
}

// Small first rows get a separate search for marks equal to a prime.
std::vector<Pair> local(const Cells& marks, int p, bool skip_top = false) {
    std::vector<Pair> allowed;
    for (int a = 0; a < p; ++a) {
        for (int d = 0; d < p; ++d) {
            bool possible = true;
            for (auto [r,x] : marks) {
                if ((!skip_top || r > 0) && (a+r*d+x) % p == 0) {
                    possible = false;
                    break;
                }
            }
            if (!possible) continue;
            if (p <= 3) {
                assert(!d);
                for (auto [r,x] : marks) assert((a+x) % p != 0);
            }
            allowed.emplace_back(a,d);
        }
    }
    return allowed;
}

// For each (a,D) modulo p, bit i allows the start a + i*wheel.
template<int P>
struct Steps {
    Word bits[P][P]{};
    explicit Steps(const Cells& marks) {
        for (auto [a,d] : local(marks,P)) {
            for (int i = 0; i < 64; ++i) {
                int base = (a+P-(i*wheel)%P)%P;
                bits[d][base] |= Word(1) << i;
            }
        }
    }
    Word operator()(int a, int d) const { return bits[d%P][a%P]; }
};

struct Divisor {
    int p;
    std::vector<unsigned char> blocked;
    Divisor(int p, const Cells& marks) : p(p), blocked(p*p) {
        for (int d = 0; d < p; ++d) {
            for (auto [r,x] : marks) blocked[d*p+(p-(r*d+x)%p)%p] = 1;
        }
    }
};

struct Search {
    int dropped;
    Cells marks;
    Steps<23> s23;
    Steps<29> s29;
    Steps<31> s31;
    Steps<37> s37;
    Steps<41> s41;
    Steps<43> s43;
    Steps<47> s47;
    Steps<53> s53;
    Steps<59> s59;
    Steps<61> s61;
    Steps<67> s67;
    Steps<71> s71;
    std::vector<Divisor> tables;
    std::vector<int> larger;
    std::map<int, std::int64_t> failures;
    std::map<int,std::vector<Pair>> rivals;
    std::ostream* records = nullptr;
    std::int64_t through71 = 0, classes = 0;

    explicit Search(int op, int drop = -1)
        : dropped(drop), marks(clues(op,drop)), s23(marks), s29(marks), s31(marks), s37(marks),
          s41(marks), s43(marks), s47(marks), s53(marks), s59(marks),
          s61(marks), s67(marks), s71(marks) {
        for (int p = 73; p*p <= limit; ++p) {
            if (!prime(p)) continue;
            if (p <= 359) tables.emplace_back(p, marks);
            else larger.push_back(p);
        }
    }

    bool rejects(int a, int d, int p) const {
        for (auto [r,x] : marks) {
            int n = a+r*d+x;
            if (n != p && n % p == 0) return true;
        }
        return false;
    }

    void finish(int a, int d) {
        ++through71;
        int divisor = 0;
        for (const auto& t : tables) {
            int p = t.p;
            if (t.blocked[(d%p)*p + a%p] && (a > p+6 || rejects(a,d,p))) {
                divisor = p;
                break;
            }
        }
        if (!divisor) {
            for (int p : larger) {
                if (p*p > a+12*d+6) break;
                if (rejects(a,d,p)) {
                    divisor = p;
                    break;
                }
            }
        }
        if (records && (!divisor || divisor > 997)) {
            if (dropped >= 0) *records << dropped << ' ';
            *records << a << ' ' << d << ' ' << divisor << '\n';
        }
        if (!divisor) {
            int centers = 0;
            for (auto [r,x] : marks) assert(prime(a+r*d+x));
            for (int r = 0; r < 13; ++r)
                if (prime(a+r*d)) centers |= 1 << r;
            if (dropped >= 0) std::cout << dropped << ' ';
            std::cout << a << ' ' << d << ' ' << centers << '\n';
            return;
        }
        if (divisor > 997) rivals[divisor].emplace_back(a,d);
        if (dropped < 0) ++failures[divisor];
    }

    void block(int a, int d) {
        int max_index = (limit-a-12*d-6)/wheel;
        Word alive = (Word(2) << max_index) - 1;
        if (a < first_large) alive &= ~Word(1);
        alive &= s23(a,d) & s29(a,d) & s31(a,d) & s37(a,d);
        if (!alive) return;
        alive &= s41(a,d) & s43(a,d) & s47(a,d) & s53(a,d);
        if (!alive) return;
        alive &= s59(a,d) & s61(a,d) & s67(a,d) & s71(a,d);
        while (alive) {
            int index = __builtin_ctzll(alive);
            finish(a+index*wheel,d);
            alive &= alive-1;
        }
    }

    void run() {
        std::vector<Pair> residues{{0,0}};
        int period = 1;
        for (int p : {2,3,5,7,11,13,17,19}) {
            auto choices = local(marks,p);
            std::vector<int> lift(p);
            for (int i = 0; i < p; ++i) lift[i*period % p] = i*period;
            std::vector<Pair> next;
            if (p < 19) next.reserve(residues.size()*choices.size());
            for (auto [a,d] : residues) {
                for (auto [b,e] : choices) {
                    int start = a + lift[(b+p-a%p)%p];
                    int step = d + lift[(e+p-d%p)%p];
                    if (p < 19) {
                        next.emplace_back(start,step);
                        continue;
                    }
                    ++classes;
                    assert(step%30 == 0 && (dropped >= 0 || step%210 == 0));
                    for (int t = step ? step : wheel; start+12*t+6 <= limit; t += wheel)
                        block(start,t);
                }
            }
            period *= p;
            residues.swap(next);
        }
        assert(period == wheel && (dropped >= 0 || classes == 19'966'500));

        // Recompute necessary classes ignoring row zero. Later rows
        // exceed 13 for all a >= 7 and d >= 13.
        std::vector<Pair> small{{0,0}};
        int stride = 1;
        for (int p : {2,3,5,7,11,13}) {
            auto choices = local(marks,p,true);
            std::vector<Pair> next;
            for (auto [a,d] : small) {
                for (auto [b,e] : choices) {
                    int start = a, step = d;
                    while (start%p != b) start += stride;
                    while (step%p != e) step += stride;
                    if (start < first_large) next.emplace_back(start,step);
                }
            }
            stride *= p;
            small.swap(next);
        }
        for (auto [a,step] : small) {
            if (a < 7) continue;
            bool ok = true;
            for (auto [r,x] : marks) {
                if (!r && !prime(a+x)) ok = false;
            }
            if (!ok) continue;
            for (int d = step < 13 ? step + stride : step; a+12*d+6 <= limit; d += stride) {
                bool passes = true;
                for (int p = 17; p <= 71; ++p) {
                    if (prime(p) && rejects(a,d,p)) {
                        passes = false;
                        break;
                    }
                }
                if (passes) finish(a,d);
            }
        }
        if (dropped >= 0) {
            std::int64_t candidates = 0;
            for (const auto& entry : rivals) candidates += entry.second.size();
            std::cerr << dropped << ' ' << classes << ' ' << through71 << ' '
                      << candidates << ' ' << (rivals.empty() ? 0 : rivals.rbegin()->first) << '\n';
            return;
        }
        auto remaining = through71;
        std::cerr << "through 71: " << remaining << '\n';
        for (auto [p,count] : failures) {
            remaining -= count;
            if (p == 97 || p == 251 || p == 359 || p == 997 || remaining <= 5)
                std::cerr << "through " << p << ": " << remaining << '\n';
        }
        int listed = 0;
        for (auto it = rivals.rbegin(); it != rivals.rend() && listed < 5; ++it) {
            for (auto [a,d] : it->second) {
                std::cerr << "rival " << a << ' ' << d << " divisor " << it->first << '\n';
                ++listed;
            }
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    assert(argc >= 2 && argc <= 4);
    if (std::string(argv[1]) == "--erase") {
        assert(argc >= 3);
        const int op = argc == 4 ? std::stoi(argv[3]) : 0;
        assert(op >= 0 && op <= 3);
        std::ofstream records(argv[2]);
        assert(records);
        for (int drop = 0; drop < 22; ++drop) {
            Search search(op,drop);
            search.records = &records;
            search.run();
        }
        records.close();
        assert(records);
        return 0;
    }
    assert(argc <= 3);
    int op = std::stoi(argv[1]);
    assert(op >= 0 && op <= 3);
    Search search(op);
    std::ofstream records;
    if (argc == 3) {
        records.open(argv[2]);
        assert(records);
        search.records = &records;
    }
    search.run();
    if (argc == 3) {
        records.close();
        assert(records);
    }
}
