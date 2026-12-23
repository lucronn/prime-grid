// Direct replay from the viewer's radii, compiled by prime_thirteen_wrap_check.py.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace std;
constexpr int center = 15113803, step = 30030, radius = 7020;
constexpr int bound = 6*step + radius;
constexpr int count_tables = 123283;
using Radii = array<uint16_t, 78>;
using Table = array<int, 169>;
using Sums = array<int, 182>;
using Original = array<int, 28>;
using Centered = pair<Original,array<int,10>>;
using Lines = array<array<int, 13>, 182>;
using Counts = map<int,int>;

vector<char> prime_interval() {
    const int low = center - bound, high = center + bound;
    vector<char> prime(high-low+1, true);
    for (int d = 2; d*d <= high; ++d) {
        int first = (low+d-1)/d*d;
        for (int n = first; n <= high; n += d) prime[n-low] = false;
    }
    return prime;
}

// Place each cell on one line of every slope, indexed by the intercept x - s*r.
int index_of_line(int s, int b) {
    return 13 + 13*s + (b%13+13)%13;
}

Lines make_lines() {
    Lines lines{};
    array<int,182> used{};
    for (int i = 0; i < 169; ++i) {
        int row = i/13, x = i%13-6;
        lines[row][used[row]++] = i;
        for (int s = 0; s < 13; ++s) {
            int j = index_of_line(s, x-s*(row-6));
            assert(used[j] < 13);
            lines[j][used[j]++] = i;
        }
    }
    for (int n : used) assert(n == 13);
    return lines;
}

Table reconstruct(const Radii& radii, const vector<char>& prime) {
    Table table{};
    for (int i = 0; i < 13; ++i) {
        int p = center+(i-6)*step;
        table[13*i+6] = p;
        for (int j = 0; j < 6; ++j) {
            int d = radii[13*j+i];
            assert(0 < d && d <= radius);
            table[13*i+5-j] = p-d;
            table[13*i+7+j] = p+d;
            if (i > 0 && i < 12)
                assert(2*d > radii[13*j+i-1] + radii[13*j+i+1]);
        }
    }
    assert(*max_element(radii.begin(), radii.end()) == radius);
    for (int i = 0; i < 169; ++i) {
        assert(prime[table[i]-center+bound]);
        assert(i == 0 || table[i-1] < table[i]);
    }
    return table;
}

Sums line_sums(const Table& board, const Lines& lines) {
    Sums sums{};
    int64_t cell_moment = 0, line_moment = 0;
    for (int value : board) {
        int64_t delta = value-center;
        cell_moment += delta*delta;
    }
    for (int j = 0; j < 182; ++j) {
        for (int pos : lines[j]) sums[j] += board[pos];
        int64_t delta = sums[j] - 13*center;
        line_moment += delta*delta;
    }
    assert(line_moment == 13*cell_moment);
    return sums;
}

struct Record {
    pair<int,int> best{-1, -1};
    int first = 0, ties = 0;
    void observe(int id, int metric, int secondary = 0) {
        pair<int,int> candidate{metric, secondary};
        if (candidate > best) {
            best = candidate;
            first = id;
            ties = 0;
        }
        if (candidate == best) ++ties;
    }
    void show(const char* name) const {
        cout << name << " maximum " << best.first;
        if (best.second) cout << " secondary " << best.second;
        cout << " first " << first << " ties " << ties << '\n';
    }
};

void histogram(const char* name, const Counts& counts) {
    cout << name;
    for (auto [value, n] : counts) cout << " " << value << ":" << n;
    cout << '\n';
}

template<class Key>
void sizes(const char* name, const map<Key,vector<int>>& groups) {
    int largest = 0, first = count_tables+1;
    int64_t pairs = 0;
    Counts distribution;
    for (const auto& entry : groups) {
        const auto& ids = entry.second;
        int n = static_cast<int>(ids.size());
        ++distribution[n];
        pairs += int64_t(n)*(n-1)/2;
        if (n > largest || (n == largest && ids.front() < first)) {
            largest = n;
            first = ids.front();
        }
    }
    cout << name << " classes " << groups.size() << " largest " << largest
         << " first " << first << " agreeing pairs " << pairs << '\n';
    histogram("Class sizes", distribution);
}

void changed_cells(const map<Original,vector<int>>& groups, const vector<Radii>& boards) {
    int most = -1;
    int64_t ties = 0, adjacent = 0;
    pair<int,int> first, switch_pair;
    for (const auto& entry : groups) {
        const auto& ids = entry.second;
        for (size_t i = 0; i < ids.size(); ++i) {
            const auto& left = boards[ids[i]];
            for (size_t j = i+1; j < ids.size(); ++j) {
                const auto& right = boards[ids[j]];
                int changed = 0;
                for (int k = 0; k < 78; ++k) changed += left[k] != right[k];
                assert(changed > 0);
                pair<int,int> ids_pair{ids[i], ids[j]};
                if (changed > most) {
                    most = changed;
                    first = ids_pair;
                    ties = 0;
                }
                if (changed == most) {
                    ++ties;
                    first = min(first, ids_pair);
                }
                if (inner_product(left.begin(), left.begin()+13, right.begin(), 0,
                                  plus<int>(), equal_to<uint16_t>()) == 0) {
                    if (!adjacent || ids_pair < switch_pair) switch_pair = ids_pair;
                    ++adjacent;
                }
            }
        }
    }
    cout << "Changed cells " << 2*most << " ties " << ties << " first "
         << first.first << "," << first.second << '\n';
    cout << "Both adjacent columns entirely changed " << adjacent
         << " first " << switch_pair.first << "," << switch_pair.second << '\n';
}

Original original_sums(const Sums& sums) {
    Original key{};
    copy_n(sums.begin(), 26, key.begin());
    key[26] = sums[index_of_line(1,0)];
    key[27] = sums[index_of_line(12,0)];
    return key;
}

void center_switches(const map<Centered,vector<int>>& groups, const vector<Radii>& boards,
                     const Lines& lines, const vector<char>& prime) {
    sizes("Original with all centered lines", groups);
    Counts changed;
    using Change = array<int,3>;  // centered row, positive column, signed change
    map<vector<Change>,vector<pair<int,int>>> switches;
    array<int,182> separated{};
    int pairs = 0;
    for (const auto& entry : groups) {
        const auto& ids = entry.second;
        for (size_t i = 0; i+1 < ids.size(); ++i) {
            auto left = reconstruct(boards[ids[i]], prime);
            for (size_t j = i+1; j < ids.size(); ++j) {
                auto right = reconstruct(boards[ids[j]], prime);
                Table delta{};
                vector<Change> pattern;
                int edits = 0;
                for (int k = 0; k < 169; ++k) {
                    delta[k] = right[k]-left[k];
                    if (!delta[k]) continue;
                    ++edits;
                    if (k%13 > 6) pattern.push_back({k/13-6, k%13-6, delta[k]});
                }
                assert(edits > 0 && edits == 2*int(pattern.size()));
                if (pattern.front()[2] < 0)
                    for (auto& move : pattern) move[2] = -move[2];
                switches[pattern].emplace_back(ids[i], ids[j]);
                ++changed[edits];
                ++pairs;

                // Verify each equal sum directly and measure every shifted line
                // using only the differences between the two actual prime tables.
                for (int line = 0; line < 182; ++line) {
                    int total = 0;
                    for (int pos : lines[line]) total += delta[pos];
                    if (line < 26 || line%13 == 0) assert(total == 0);
                    if (total) ++separated[line];
                }
            }
        }
    }
    histogram("Centered pairs by changed cells", changed);
    for (const auto& [pattern, matches] : switches) {
        cout << "Switch";
        for (auto [r, x, value] : pattern) cout << " (" << r << "," << x << "," << value << ")";
        cout << " pairs " << matches.size();
        for (auto [a, b] : matches) cout << " " << a << "," << b;
        cout << '\n';
    }
    int resolving = 0;
    for (int s = 1; s <= 6; ++s) {
        cout << "Slope " << s << " resolving intercepts";
        for (int b = -6; b <= 6; ++b) {
            if (b && separated[index_of_line(s, b)] == pairs) {
                cout << " " << b;
                ++resolving;
            }
        }
        cout << '\n';
    }
    cout << "Shifted lines resolving all " << pairs << " pairs: " << resolving << "/72\n";
}

void check_pairs(const char* file, const vector<Radii>& boards, const Lines& lines,
                 const vector<char>& prime) {
    // Reflection supplies all the negative slopes from these six positive slopes.
    // Each bit in missed[j] marks a pair still indistinguishable after reading j.
    constexpr int choices = 77;
    array<bitset<192>, choices> missed{};
    ifstream input(file);
    assert(input);
    string row;
    size_t pairs = 0;
    while (getline(input, row)) {
        istringstream fields(row);
        int a, b;
        assert(fields >> a >> b);
        fields >> ws;
        assert(fields.eof() && pairs < missed.front().size());
        assert(a > 0 && a <= count_tables && b > 0 && b <= count_tables && a != b);
        auto left = line_sums(reconstruct(boards[a], prime), lines);
        auto right = line_sums(reconstruct(boards[b], prime), lines);
        assert(original_sums(left) == original_sums(right));
        bitset<choices> different;
        int j = 0;
        for (int s = 1; s <= 6; ++s) {
            for (int intercept = 0; intercept < 13; ++intercept) {
                if (s == 1 && intercept == 0) continue;
                int line = index_of_line(s, intercept);
                different[j] = left[line] != right[line];
                missed[j][pairs] = !different[j];
                ++j;
            }
        }
        assert(j == choices && different.any());
        ++pairs;
    }
    assert(input.eof() && pairs > 0);

    // A nonempty intersection supplies a counterexample to this exact five.
    int checked = 0, uncovered = 0;
    for (int a = 0; a < choices-4; ++a) {
        for (int b = a+1; b < choices-3; ++b) {
            auto two = missed[a] & missed[b];
            for (int c = b+1; c < choices-2; ++c) {
                auto three = two & missed[c];
                for (int d = c+1; d < choices-1; ++d) {
                    auto four = three & missed[d];
                    for (int e = d+1; e < choices; ++e) {
                        ++checked;
                        uncovered += (four & missed[e]).none();
                    }
                }
            }
        }
    }
    cout << "Certificate pairs " << pairs << " five-sum choices checked " << checked
         << " without a counterexample " << uncovered << endl;
    assert(checked == 19757815 && uncovered == 0);
}

int main(int argc, char** argv) {
    assert(argc >= 2 && argc%2 == 0);
    vector<int> extra;
    for (int i = 2; i < argc; i += 2)
        extra.push_back(index_of_line(stoi(argv[i]), stoi(argv[i+1])));
    const auto prime = prime_interval();
    const auto lines = make_lines();
    vector<Radii> boards(count_tables+1);
    map<Original,vector<int>> original;
    map<Centered,vector<int>> centered;
    map<array<int,5>,vector<int>> central_five;
    map<array<int,6>,int> binary_keys;
    map<pair<Original,array<int,6>>,int> with_averages;
    map<vector<int>,vector<int>> prime_only, augmented, standalone;
    Record integral, passing, external, champion;
    Counts integral_counts, prime_counts, external_counts;
    for (int id = 1; id <= count_tables; ++id) {
        auto& offsets = boards[id];
        cin.read(reinterpret_cast<char*>(offsets.data()), 78*sizeof(uint16_t));
        assert(cin);
        auto board = reconstruct(offsets, prime);
        auto sums = line_sums(board, lines);
        auto key = original_sums(sums);
        for (int sum : key) assert(sum%13 == 0 && prime[sum/13-center+bound]);
        original[key].push_back(id);
        array<int,10> remaining{};
        for (int s = 2; s <= 11; ++s) remaining[s-2] = sums[index_of_line(s,0)];
        centered[{key, remaining}].push_back(id);
        array<int,5> first{};
        copy_n(remaining.begin(), 5, first.begin());
        central_five[first].push_back(id);
        array<int,6> code{};
        copy(first.begin(), first.end(), code.begin());
        int final_sum = sums[index_of_line(1,1)];
        code[5] = (final_sum / 30) & 1;
        assert(with_averages.emplace(make_pair(key, code), id).second);
        code[5] ^= ((final_sum - 210) / 792) & 1;
        assert(binary_keys.emplace(code, id).second);
        if (!extra.empty()) {
            vector<int> selected;
            for (int line : extra) selected.push_back(sums[line]);
            standalone[selected].push_back(id);
            selected.insert(selected.end(), key.begin(), key.end());
            augmented[selected].push_back(id);
        }
        int whole = 0;
        vector<int> outside, signature;
        for (int j = 0; j < 182; ++j) {
            if (sums[j]%13) continue;
            ++whole;
            int mean = sums[j]/13;
            if (!prime[mean-center+bound]) continue;
            signature.push_back(j);
            signature.push_back(mean);
            if (!binary_search(board.begin(), board.end(), mean)) outside.push_back(mean);
        }
        sort(outside.begin(), outside.end());
        int different = unique(outside.begin(), outside.end())-outside.begin();
        int hits = static_cast<int>(signature.size()/2);
        prime_only[signature].push_back(id);
        ++integral_counts[whole];
        ++prime_counts[hits];
        ++external_counts[different];
        integral.observe(id, whole);
        passing.observe(id, hits);
        external.observe(id, different);
        champion.observe(id, hits, different);
    }
    assert(cin.peek() == char_traits<char>::eof());
    histogram("Integral", integral_counts);
    histogram("Prime", prime_counts);
    histogram("Fresh", external_counts);
    integral.show("Integral");
    passing.show("Prime");
    external.show("Fresh");
    champion.show("Prime, then fresh");
    sizes("Original", original);
    changed_cells(original, boards);
    center_switches(centered, boards, lines, prime);
    sizes("Five central sums alone", central_five);
    cout << "Keys using the bit with and without original averages "
         << with_averages.size() << " " << binary_keys.size() << '\n';
    sizes("Prime only", prime_only);
    if (!extra.empty()) {
        sizes("Original with extra sums", augmented);
        sizes("Extra sums alone", standalone);
    }
    if (argv[1][0]) check_pairs(argv[1], boards, lines, prime);
}
