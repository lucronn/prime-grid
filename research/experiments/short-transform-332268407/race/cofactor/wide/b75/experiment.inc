// Timings are interleaved with their reversals. All modes audit the
// same eight blocks before every timed pass.
U compare(W first, W last, bool history) {
    auto jobs = schedule(target,first,last,true,true);
    Scan scan(target,last/(b2+1),16384);
    std::cout << "window " << (history ? "historical" : "current") << std::endl;
    double sum[3]{};
    W powers = 0;
    std::vector<W> hits;
    constexpr U order[] = {0,1,2,2,1,0,1,2,0,0,2,1};
    for (U i = 0; i < (history ? 6 : 12); ++i) {
        mode = order[i];
        std::cout << "mode " << mode << std::endl;
        scan.sample(jobs);
        auto trial = scan.execute(jobs,false,"bench");
        if (i == 0) {
            powers = trial.powers;
            hits = trial.found;
            for (auto k : hits) audit_power(target,{k,1,0});
        }
        require(trial.powers == powers && trial.found == hits, "kernel disagreement");
        sum[mode] += trial.time;
    }
    if (history) require(powers == 114133320 && hits.empty(), "historical result changed");
    return std::min_element(sum,sum+3)-sum;
}

int main(int argc,char** argv) try {
    require(argc == 3 && std::string(argv[1]) == "0" && std::string(argv[2]) == "16",
            "unexpected band");
    std::cout.precision(12);
    width = 65536;
    compare(boundary(Big(16)<<69),boundary(Big(17)<<69)-1,true);
    mode = compare(edge(0),edge(1)-1,false);
    std::cout << "selected " << mode << std::endl;
    for (auto [p,m,r] : controls) positive(U(p),U(m),r,16384);
    Scan scan(target,(edge(16)-1)/(b2+1),16384);
    for (U i=0; i<16; ++i) {
        const auto start = Clock::now();
        const W lo = edge(i), last = edge(i+1)-1;
        std::cout << "slice " << i << std::endl;
        const U hits = exception_pass(lo,last);
        std::cout << "interval first=" << lo << " last=" << last << std::endl;
        auto jobs = schedule(target,lo,last,true);
        scan.sample(jobs);
        auto result = scan.execute(jobs,false,"paired");
        for (auto k : result.found) audit_power(target,{k,1,0});
        std::cout << "done " << i << " " << elapsed(start) << std::endl;
        if (hits || !result.found.empty()) break;
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
}
