// Driver appended to the instrumented grid_parallel_sqlines.cpp in a temporary directory.
#include <random>

int main(int argc, char **argv) {
    assert(argc == 5);
    Mask mask(stride*row_width);
    std::ifstream initial(argv[1],std::ios::binary);
    initial.read(reinterpret_cast<char *>(mask.data()),mask.size());
    assert(initial && initial.peek() == EOF);
    std::ifstream stream(argv[2],std::ios::binary);
    unsigned seed = std::stoul(argv[4]);
    std::mt19937_64 random(seed);
    std::vector<int> characters;
    for (int q = 2; q <= 193; ++q) {
        bool prime = true;
        for (int j = 2; j*j <= q; ++j) if (q%j == 0) prime = false;
        if (prime) characters.push_back(q);
    }
    auto start = std::clock();
    Totals totals;
    std::uint32_t p;
    std::size_t singles = 0, repeated = 0, peak = 0;
    while (stream.read(reinterpret_cast<char *>(&p),sizeof p)) {
        assert(p > 16000000 && p <= max_prime && p%12 == 1);
        if (seed) {
            std::uniform_int_distribution<U> draw(1,p-1);
            two = 2*power(draw(random),2,p)%p;
            three = power(draw(random),2,p);
        }
        group.clear();
        trial(p,mask,totals,characters);
        if (group.size() == 1) ++singles;
        if (group.size() > 1) {
            ++repeated;
            for (int pos : group) mask[pos] |= 8;
        }
        peak = std::max(peak,group.size());
    }
    assert(stream.eof() && totals.primes == 235583);
    std::size_t all_hits = 0, shared_hits = 0;
    for (auto &entry : mask) {
        if (!(entry & 3) && (entry & 4)) ++all_hits;
        if (entry & 8) ++shared_hits;
        entry = (entry & 3) | ((entry & 4) >> 1);
    }
    if (!seed) {
        assert(all_hits == 299844);
        std::ofstream final(argv[3],std::ios::binary);
        final.write(reinterpret_cast<char *>(mask.data()),mask.size());
        final.close();
        assert(final);
    }
    std::printf("Seed %u single-hit primes %zu multi-hit primes %zu incidences %zu "
                "distinct %zu shared %zu peak %zu CPU %.3f\n",seed,singles,repeated,
                std::size_t(totals.fresh),all_hits,shared_hits,peak,
                double(std::clock()-start)/CLOCKS_PER_SEC);
}
