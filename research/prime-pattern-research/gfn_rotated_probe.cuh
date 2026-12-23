// Diagnostic on one dense square after timing the complete transitions.
// Reuse the same immutable inverse, input parity and rounding table.
void probe(Paired& src, Paired& dst, U* alarm) {
    dither_transform::square(src.input,src.work,src.tables.roots);
    check(cudaGetLastError());
    auto measure = [&](bool rotated, U multiplier) {
        return elapsed([&] {
            for (int step=0; step<8; ++step) {
                if (rotated)
                    rotated_carry::launch<true>(src.work,src.parity,src.tables.draws,
                                                dst.input,dst.next,multiplier);
                else
                    dither_carry::launch<true>(src.work,src.parity,src.tables.draws,
                                               src.input,src.next,multiplier);
            }
        },8);
    };
    for (int block=0; block<4; ++block) {
        for (int j=0; j<2; ++j) {
            const int phase = j^(block&1)^DITHER_REVERSE;
            const U multiplier = phase ? 1 : 3;
            const bool reverse = (block==1 || block==2)^phase^DITHER_REVERSE;
            const double first = measure(reverse,multiplier);
            const double second = measure(!reverse,multiplier);
            std::swap(src.parity,src.next);
            std::swap(dst.parity,dst.next);
            require(identical(src,dst,alarm),"isolated carry disagreement");
            std::swap(src.parity,src.next);
            std::swap(dst.parity,dst.next);
            std::printf("CARRY %d %u %d %.7f %.7f\n",block,multiplier,int(reverse),
                        reverse ? second : first, reverse ? first : second);
        }
    }
}
