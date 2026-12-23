// Independent suffix feasibility and exact fixed-end counts for nested prime curves.
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <iterator>
#include <optional>
#include <string>
#include <vector>

using namespace std;
using Line = array<int, 13>;
using Choices = array<vector<int>, 13>;
using Count = unsigned __int128;
constexpr int cap = 15014, grid = 536838145, saved = 14933623;
enum class Shape { any, symmetric, middle, strict_middle };

bool prime(int n) {
    if (n < 2) return false;
    for (int j = 2; j*j <= n; ++j) if (n%j == 0) return false;
    return true;
}

Choices choices(int start, int step, const vector<int>& primes) {
    Choices rows;
    for (int i = 0; i < 13; ++i) {
        int p = start + i*step;
        int r = min({cap, p-2, grid-p});
        assert(r >= 0 && prime(p));
        // Sieve the entire interval at this center, including a possible 2 or 3.
        array<unsigned char, 2*cap+1> composite{};
        int low = p-r;
        for (int q : primes) {
            if (q*q > p+r) break;
            int first = max(q*q, ((low+q-1)/q)*q);
            for (int j = first-low; j <= 2*r; j += q) composite[j] = 1;
        }
        for (int d = 1; d <= r; ++d)
            if (!composite[r-d] && !composite[r+d]) rows[i].push_back(d);
    }
    return rows;
}

Choices reflect(const Choices& rows) {
    Choices common;
    for (int i = 0; i <= 6; ++i) {
        const auto& a = rows[i];
        const auto& b = rows[12-i];
        set_intersection(a.begin(), a.end(), b.begin(), b.end(), back_inserter(common[i]));
        common[12-i] = common[i];
    }
    return common;
}

struct Suffix {
    int value, previous_limit, next;
};

optional<Line> least(const Choices& rows, const Line& inner, Shape shape) {
    int last = shape == Shape::symmetric ? 6 : 12;
    int separation = shape == Shape::middle ? 0 : 1;
    array<vector<Suffix>, 13> states;
    for (int v : rows[last]) if (v > inner[last]) states[last].push_back({v, cap, -1});
    for (int i = last-1; i >= 0; --i) {
        const auto& right = states[i+1];
        // For fixed v, the smallest feasible w gives the largest possible
        // predecessor u under u+w < 2v. Failed upper bounds stay failed as v grows.
        int k = 0;
        for (int v : rows[i]) {
            if (v <= inner[i]) continue;
            while (k < int(right.size()) && (right[k].previous_limit < v ||
                   (shape != Shape::any && i < 6 && right[k].value < v+separation))) ++k;
            if (k == int(right.size())) break;
            int w = right[k].value;
            if (shape != Shape::any && i >= 6 && w > v-separation) continue;
            if (i == 0 || 2*v > w) states[i].push_back({v, 2*v-w-1, k});
        }
    }
    if (states[0].empty()) return nullopt;
    // Lexicographic minimum is pointwise least: coordinatewise minima
    // preserve every domain, edge order and strict concavity inequality.
    Line line{};
    int k = 0;
    for (int i = 0; i <= last; ++i) {
        const auto& state = states[i][k];
        line[i] = state.value;
        k = state.next;
        if (shape == Shape::symmetric) line[12-i] = line[i];
    }
    for (int i = 1; i < 12; ++i) assert(2*line[i] > line[i-1]+line[i+1]);
    return line;
}

// For fixed endpoints the 11 interior positions are multiples of 6,
// giving at most floor(15014/6)^11 choices, safely below 2^128.
Count minimizers(Choices rows, int radius, bool symmetric) {
    int last = symmetric ? 6 : 12;
    for (auto& row : rows) row.erase(upper_bound(row.begin(), row.end(), radius), row.end());
    assert(rows[0] == vector<int>{0});
    vector<Count> ways(rows[1].size(), 1);
    for (int i = 1; i < last; ++i) {
        const auto& a = rows[i-1];
        const auto& b = rows[i];
        const auto& c = rows[i+1];
        vector<Count> next(c.size()*b.size());
        for (size_t j = 0; j < b.size(); ++j) {
            Count count = 0;
            size_t k = 0;
            for (int t = int(c.size())-1; t >= 0; --t) {
                if (symmetric && i == 5 && c[t] <= b[j]) break;
                while (k < a.size() && a[k]+c[t] < 2*b[j]) {
                    count += ways[j*a.size()+k];
                    ++k;
                }
                next[t*b.size()+j] = count;
            }
        }
        ways.swap(next);
    }
    Count result = 0;
    for (Count count : ways) result += count;
    assert(result);
    return result;
}

string digits(Count n) {
    if (n < 10) return to_string(int(n));
    return digits(n/10) + char('0'+n%10);
}

int peak(const Line& line) { return *max_element(line.begin(), line.end()); }

void display(int start, int step, const Line& line) {
    cout << " R=" << peak(line) << " offsets";
    for (int i = 0; i <= 12; ++i) {
        int p = start+i*step;
        assert(prime(p-line[i]) && prime(p+line[i]));
        cout << ' ' << line[i];
    }
    cout << '\n';
}

struct Hit {
    int start, step;
    Line line;
    Count count;
};

void report(string label, const vector<Hit>& hits) {
    cout << label << " feasible=" << hits.size() << '\n';
    if (hits.empty()) return;
    int best = cap;
    for (auto& h : hits) best = min(best, peak(h.line));
    for (auto& h : hits) {
        int radius = peak(h.line);
        if (h.start == saved) {
            int lower = 0, tied = 0;
            for (auto& other : hits) {
                lower += peak(other.line) < radius;
                tied += peak(other.line) == radius;
            }
            cout << "saved lower=" << lower << " tied=" << tied;
        } else if (radius == best) cout << "minimum";
        else continue;
        cout << " start=" << h.start << " step=" << h.step;
        if (h.count) cout << " minimizers=" << digits(h.count);
        display(h.start, h.step, h.line);
    }
}

int main(int argc, char** argv) {
    ifstream input(argc > 1 ? argv[1] : "prime_thirteen.csv");
    string header;
    getline(input, header);
    assert(header == "length,first,step,last");
    vector<int> primes;
    for (int q = 2; q*q <= grid; ++q) if (prime(q)) primes.push_back(q);
    vector<Hit> fixed, reflected, six;
    vector<int> totals;
    vector<pair<int,int>> origins;
    int length, first, step, last, windows = 0;
    char comma;
    while (input >> length >> comma >> first >> comma >> step >> comma >> last) {
        assert(first+(length-1)*step == last && step > 2*cap && last <= grid);
        for (int start = first; start+12*step <= last; start += step) {
            ++windows;
            Choices rows = choices(start, step, primes);
            Choices common = reflect(rows);
            for (bool mirror : {false, true}) {
                Choices ends = mirror ? common : rows;
                ends[0] = ends[12] = {0};
                Line floor{};
                floor[0] = floor[12] = -1;
                auto bow = least(ends, floor, mirror ? Shape::symmetric : Shape::any);
                if (bow) {
                    Count count = minimizers(ends, peak(*bow), mirror);
                    (mirror ? reflected : fixed).push_back({start, step, *bow, count});
                }
                if (start == saved) {
                    auto& allowed = mirror ? common : rows;
                    size_t free_count = allowed[0].size();
                    for (const auto& row : allowed) free_count = min(free_count, row.size());
                    cout << "gapless " << (mirror ? "symmetric" : "any") << " max=" << free_count
                         << " radii";
                    for (size_t j = 0; j < free_count; ++j) {
                        int radius = 0;
                        for (const auto& row : allowed) radius = max(radius, row[j]);
                        cout << ' ' << radius;
                    }
                    cout << '\n';
                }
            }
            for (Shape shape : {Shape::any, Shape::middle, Shape::strict_middle, Shape::symmetric}) {
                if (shape != Shape::any && start != saved) continue;
                Line previous{};
                int layers = 0;
                auto& allowed = shape == Shape::symmetric ? common : rows;
                while (auto bow = least(allowed, previous, shape)) {
                    previous = *bow;
                    ++layers;
                    if (start == saved) {
                        cout << "layer " << layers << " shape " << int(shape);
                        display(start, step, *bow);
                    }
                    if (layers == 6 && shape == Shape::any) {
                        six.push_back({start, step, *bow, 0});
                    }
                }
                if (shape == Shape::any) {
                    totals.push_back(layers);
                    origins.emplace_back(start, step);
                }
                if (start == saved) cout << "shape " << int(shape) << " max=" << layers << '\n';
            }
        }
    }
    assert(windows == 596);
    report("fixed", fixed);
    report("fixed symmetric", reflected);
    report("six layers", six);
    int best = *max_element(totals.begin(), totals.end());
    for (size_t i = 0; i < origins.size(); ++i) {
        if (totals[i] != best && origins[i].first != saved) continue;
        cout << "Full layers " << origins[i].first << ' ' << origins[i].second
             << " layers=" << totals[i] << " higher=" << count_if(totals.begin(), totals.end(),
                   [&](int count) { return count > totals[i]; })
             << " tied=" << count(totals.begin(), totals.end(), totals[i]) << '\n';
    }
}
