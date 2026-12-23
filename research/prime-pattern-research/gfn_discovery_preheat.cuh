// Included inside the comparison namespace after the two engines are defined.
struct Preheat {
    static constexpr int blocks = 3;
    static_assert(sizeof(exponent_bits) == 2 + warm + blocks*mixed);
    Snapshot images[2][blocks];
    Snapshot restored[2];

    // Save the first arm, then require every signed word and parity bit to match.
    static void capture(Snapshot& saved, bool second, const U* image, const uint8_t* bits) {
        if (second) {
            require(saved.identical(image,bits),"preheat pair mismatch");
        } else {
            saved.save(image,bits);
        }
    }

    void run(Challenger& challenger, const publication::GpuSensor& sensor) {
        auto& state = trial->state;
        std::vector<uint16_t> tables[blocks];
        for (auto& table : tables) table.resize(length);
        for (int pass=0; pass<4; ++pass) {
            const int pair = pass/2;
            const bool second = pass%2;
            const bool use_k = pass==1 || pass==2;
            sensor.sample(2*rounds+pass,0);
            check(cudaMemcpy(state.image,start[pair],bytes,cudaMemcpyDeviceToDevice));
            check(cudaMemcpy(state.bits,start_bits[pair],length,cudaMemcpyDeviceToDevice));
            state.publish_checked();
            for (int block=0; block<blocks; ++block) {
                if (!second) publication::generate(tables[block]);
                state.table.swap(tables[block]);
                state.refresh_checked();
                state.table.swap(tables[block]);
                check(cudaMemset(arms[1].next,255,length));
                U factors[mixed];
                int triples = 0;
                const int offset = 1+warm+block*mixed;
                for (int i=0; i<mixed; ++i) {
                    const char bit = exponent_bits[offset+i];
                    require(bit=='0' || bit=='1',"invalid preheat bit");
                    factors[i] = bit=='1' ? 3 : 1;
                    triples += bit=='1';
                }
                const double ms = elapsed([&] {
                    if (use_k) {
                        folded_segment::Buffers live{state.fresh,work,challenger.bank,
                            state.draws,state.freshBits,arms[1].next};
                        folded_segment::advance(live,factors,mixed,true);
                        require(live.parity==state.freshBits,"wrong K preheat parity owner");
                    } else {
                        Buffers live{state.fresh,work,roots,state.draws,state.freshBits,arms[1].next};
                        for (int i=0; i<mixed; i+=33)
                            parity_segment::advance(live,factors+i,33,true);
                        require(live.parity==state.freshBits,"wrong S preheat parity owner");
                    }
                });
                std::swap(state.image,state.fresh);
                std::swap(state.bits,state.freshBits);
                state.publish_checked();
                capture(images[pair][block],second,state.image,state.bits);
                std::printf("PREHEAT %d %c %d %d %d %.6f\n",pass,use_k?'K':'S',
                            offset,mixed,triples,ms);
            }
            state.restore_checked();
            capture(restored[pair],second,state.cold,state.coldBits);
            sensor.sample(2*rounds+pass,1);
        }
    }

    // Called after the main experiment has finished all checks using ordinary[1].
    void verify() const {
        auto* reference = trial->ordinary[1];
        ordinary_ntt::init();
        auto* scratch = allocate<ordinary_carry::I>(ordinary_carry::stride*length);
        for (int block=0; block<blocks; ++block) {
            const int at = warm+block*mixed;
            if (block) {
                const double ms = elapsed([&] {
                    ordinary_check::advance(reference,scratch,at+1,mixed,true);
                });
                std::printf("EXTEND %d %d %.6f\n",at+1,at+mixed,ms);
            }
            for (int pair=0; pair<2; ++pair) {
                const auto& image = images[pair][block];
                ordinary_check::compare_image(image.image,image.bits,reference);
                if (block==blocks-1) {
                    const auto& cold = restored[pair];
                    ordinary_check::compare_image(cold.image,cold.bits,reference);
                }
                std::printf("VERIFIED %d %d %s %d %d\n",pair,at+mixed,
                            block==blocks-1 ? "LIVE+COLD" : "LIVE",words,length);
            }
        }
        check(cudaFree(scratch));
        ordinary_ntt::release();
    }
};
