#include "grid_parallel_pelldiskmiddenserectsigncubic.hpp"

int main() {
    const rlimit budget{14, 14};
    if (setrlimit(RLIMIT_CPU, &budget) || setpriority(PRIO_PROCESS, 0, 19)) return 1;
    int bits;
    if (!(std::cin >> bits) || bits < 31 || bits > 40) return 1;
    Range range(bits);
    Grid grid(range);
    size_t eligible = 0, active = 0;
    // N is coprime to 6. For p | N, ord_p(a*v^6) = 6D since D = 6^7.
    for (size_t k = 1; k < range.composite.size(); ++k) {
        if (range.composite[k]) continue;
        ++eligible;
        Field f(Word(k) * step + 1);
        Word a = f.mul(f.power(f.encode(2), 403), f.mul(f.encode(61487), f.encode(21523)));
        Word a_to_d = f.power(a, degree);
        if (!f.active(a_to_d, k)) continue;
        ++active;
        grid.screen(f, a, a_to_d);
    }
    std::cerr << "rows " << range.rows.size() << " population " << grid.population
              << " eligible " << eligible << " active " << active
              << " cubic " << grid.matches << " rejected " << grid.rejected
              << " witnesses " << grid.matches - grid.rejected << " removed " << grid.removed
              << " survivors " << grid.population - grid.removed
              << " cpu " << double(std::clock()) / CLOCKS_PER_SEC << '\n';
    std::cout.write(reinterpret_cast<const char*>(grid.mask.data()), grid.mask.size());
    return std::cout.flush() ? 0 : 1;
}
