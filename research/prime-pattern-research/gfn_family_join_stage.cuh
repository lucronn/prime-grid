// Host-only timing for a cooperative segment. The arm supplies both outer events.
// Allocate once before the paired runs and read only after the last event completes.
struct Trace {
    using Event = parity_segment::Event;
    static constexpr int steps = timing::mixed;
    static constexpr int internal = 2*steps+1;
    Event marks[internal];
    int used = 0;

    void mark() {
        timing::require(used<internal,"too many event markers");
        timing::check(cudaEventRecord(marks[used++].handle));
    }

    void report(int r, const unsigned* factors, Event& first, Event& last) {
        using namespace timing;
        require(used==internal && factors[steps-1]==1,"wrong event count or exit");
        int index = 0;
        auto prior = first.handle;
        auto duration = [&] {
            require(index<=internal,"exhausted markers");
            auto next = index==internal ? last.handle : marks[index].handle;
            ++index;
            float ms = 0;
            check(cudaEventElapsedTime(&ms,prior,next));
            require(ms>0 && std::isfinite(ms),"invalid event duration");
            prior = next;
            return double(ms);
        };

        const double opening = duration();
        double middle = 0, single = 0, triple = 0;
        int ones = 0, threes = 0;
        for (int i=0; i<steps; ++i) {
            middle += duration();
            if (i==steps-1) break;
            if (factors[i]==3) {
                triple += duration();
                ++threes;
            } else {
                single += duration();
                ++ones;
            }
        }
        const double inverse = duration();
        const double exit_ms = duration();
        require(index==internal+1 && ones+threes==steps-1,"incomplete trace");
        std::printf("STAGES %d 1 %d %d %d 1 1 %.6f %.6f %.6f %.6f %.6f %.6f\n",
                    r,steps,ones,threes,opening,middle,single,triple,inverse,exit_ms);
        used = 0;
    }
};
