struct Choice {
    U limit = 0;
    U size = 0;
    double sum = 1e30;
};

// Run the same candidates in forward and reverse block-size order.
// The third window samples entire wheel classes so the job lengths
// and padding costs resemble the full search.
Choice compare(W lo, W last, bool subset) {
    Choice fastest;
    const U sizes[3] = {8192, 32768, 65536};
    for (U limit : {8192, 16384, 32768}) {
        double times[3]{};
        W count = 0;
        std::vector<W> factors;
        Scan scan(target, last/(b2+1), limit);
        for (int j : {0,1,2,2,1,0}) {
            width = sizes[j];
            std::cout << "config limit=" << limit << " width=" << width << std::endl;
            auto jobs = schedule(target, lo, last, true, subset);
            if (!times[j]) scan.sample(jobs);
            auto result = scan.execute(jobs, false, "bench");
            if (!count) {
                count = result.powers;
                factors = result.found;
                for (W k : factors) audit_power(target, {k,1,0});
            }
            require(count && count==result.powers && factors==result.found, "width disagreement");
            times[j] += result.time;
        }
        if (lo == boundary(Big(1)<<70)) {
            require(factors.empty(), "unexpected historical factor");
            if (limit == 8192) require(count == 108315120, "historical sample differs");
            if (limit == 16384) require(count == 92582269, "historical sample differs");
        }
        for (int j=0; j<3; ++j) {
            if (times[j] < fastest.sum) fastest = {limit, sizes[j], times[j]};
        }
    }
    return fastest;
}

int main(int argc, char** argv) try {
    require(argc==3 && std::string(argv[1])=="0" && std::string(argv[2])=="16", "unexpected slice range");
    std::cout.precision(12);
    W history = boundary(Big(1)<<70);
    compare(history, history+5499999999ULL, false);
    compare(edge(0), edge(0)+5499999999ULL, false);
    Choice best = compare(edge(0), edge(1)-1, true);
    width = best.size;
    std::cout << "selected " << best.limit << " " << width << std::endl;
    for (auto [p,m,r] : controls) positive(U(p), U(m), r, best.limit);
    Scan scan(target, (edge(16)-1)/(b2+1), best.limit);
    for (U i=0; i<16; ++i) {
        auto start = Clock::now();
        W lo=edge(i), last=edge(i+1)-1;
        std::cout << "slice " << i << std::endl;
        U hits = exception_pass(lo,last);
        std::cout << "interval first=" << lo << " last=" << last << std::endl;
        auto jobs = schedule(target,lo,last,true);
        scan.sample(jobs);
        auto result = scan.execute(jobs,false,"paired");
        for (W k : result.found) audit_power(target,{k,1,0});
        std::cout << "done " << i << " " << elapsed(start) << std::endl;
        if (hits || !result.found.empty()) break;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
