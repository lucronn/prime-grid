// Include the original host join with a selectable confirmation rule.
#include <array>
#include <chrono>
#include <cstdint>
#include <utility>
#include <vector>
#include "forest_join.hpp"

namespace {
struct Counts {
    W hits = 0, probes = 0, checks = 0;
    W repeated = 0, pairs = 0, matched = 0, inferred = 0;
    U largest = 0;

    void add(const Report& report) {
        const auto& out = report.out;
        require(!out.errors && out.hits <= out.checks && out.checks <= count*count, "bad counters");
        hits += out.hits;
        probes += out.checks;
        checks += out.checks-report.skipped;
    }
};

using Key = std::pair<W,U>;

U run_end(const std::array<Key,2*count>& keys, U begin, U stop, Counts& stats) {
    U end_pos = begin+1;
    while (end_pos < stop && keys[end_pos].first == keys[begin].first) ++end_pos;
    const U size = end_pos-begin;
    stats.largest = std::max(stats.largest,size);
    stats.repeated += size-1;
    stats.pairs += W(size)*(size-1)/2;
    return end_pos;
}

using Cell = std::array<U,2>;
std::vector<Cell> output(U n) {
    std::vector<Cell> cells;
    for (U k=0; k<n; ++k) cells.push_back({records[k].i,records[k].j});
    std::sort(cells.begin(),cells.end());
    return cells;
}

void verify(U t, Counts& stats) {
    Report plain, linked;
    twist<true,4,false>(t,plain,true);
    const auto expected = output(plain.out.hits);
    twist<false,4,true>(t,linked,false);
    require(plain.out.checks==linked.out.checks && output(linked.out.hits)==expected,
            "changed tagged join");
    stats.add(linked);

    // Reconstruct the match graph from the full keys by sorting each axis.
    std::array<Key,2*count> keys;
    for (U i=0; i<2*count; ++i) keys[i] = {full_keys[i],i%count};
    std::sort(keys.begin(),keys.begin()+count);
    std::sort(keys.begin()+count,keys.end());
    U i = 0, j = count, saved = 0;
    std::vector<Cell> expanded;
    while (i<count || j<2*count) {
        if (j==2*count || (i<count && keys[i].first<keys[j].first)) {
            i = run_end(keys,i,count,stats);
        } else if (i==count || keys[j].first<keys[i].first) {
            j = run_end(keys,j,2*count,stats);
        } else {
            const U next_i = run_end(keys,i,count,stats);
            const U next_j = run_end(keys,j,2*count,stats);
            ++stats.matched;
            saved += (next_i-i-1)*(next_j-j-1);
            for (U a=i; a<next_i; ++a)
                for (U b=j; b<next_j; ++b)
                    expanded.push_back({keys[a].second,keys[b].second});
            i = next_i;
            j = next_j;
        }
    }
    std::sort(expanded.begin(),expanded.end());
    require(expanded==expected && saved==linked.skipped, "full key disagreement");
    stats.inferred += saved;
    for (const auto& cell : expanded) {
        const U hit[] = {t,cell[0],cell[1]};
        require(std::fwrite(hit,sizeof(hit),1,stdout)==1, "hit stream");
    }
}

template<bool Link>
void measure(const std::vector<U>& positions, const Counts& expected) {
    Counts stats;
    const auto wall = std::chrono::steady_clock::now();
    const auto start = std::clock();
    W checksum = 0;
    for (U t : positions) {
        Report report;
        twist<false,4,Link>(t,report,false);
        stats.add(report);
        // Read the common output so the optimizing compiler must emit every address.
        for (U i=0; i<report.out.hits; ++i)
            checksum += W(records[i].i)*count+records[i].j;
    }
    const double cpu = double(std::clock()-start)/CLOCKS_PER_SEC;
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-wall).count();
    require(stats.probes==expected.probes && stats.hits==expected.hits &&
            stats.checks==(Link ? expected.checks : expected.probes), "timed count mismatch");
    std::fprintf(stderr,"TIME %u %.9f %.9f %llu\n",U(Link),cpu,elapsed,Print(checksum));
}

void band(const std::vector<U>& positions, bool reverse) {
    Counts totals;
    for (U t : positions) verify(t,totals);
    require(totals.probes-totals.checks==totals.inferred && totals.inferred<=totals.pairs,
            "bad forest savings");
    std::fprintf(stderr,"TOTAL %zu %llu %llu %llu %llu %llu %llu %u\n",positions.size(),
        Print(totals.hits),Print(totals.probes),Print(totals.checks),Print(totals.repeated),
        Print(totals.pairs),Print(totals.matched),totals.largest);
    for (bool flip : {reverse,!reverse}) {
        for (bool second : {false,true,true,false}) {
            if (flip!=second) measure<true>(positions,totals);
            else measure<false>(positions,totals);
        }
    }
}

void forest_controls() {
    Forest forest;
    forest.reset();
    U paid = 0;
    for (auto cell : {Cell{0,0},Cell{0,1},Cell{1,0},Cell{1,1},Cell{1,2},Cell{1,2}}) {
        const U a = forest.root(cell[0]), b = forest.root(count+cell[1]);
        if (a == b) continue;
        ++paid;
        if (cell[1]!=2) forest.connect(a,b);
    }
    require(paid==5 && forest.root(1)!=forest.root(count+2), "false edges or missed cycle");
    forest.reset();
    require(forest.root(0)!=forest.root(count+1), "stale class");
}
} // namespace

int main() {
    forest_controls();
    graph.read();
    boundaries();
    std::vector<U> low, high;
    U previous = 255, t;
    while (std::cin >> t) {
        require(t>previous && t<65536, "unreleased or unordered prime");
        (t<4096 ? low : high).push_back(t);
        previous = t;
    }
    require(std::cin.eof() && low.size()==289 && high.size()==4569, "incomplete input");
    band(low,false);
    band(high,true);
    require(std::fflush(stdout)==0,"broken stream");
}
