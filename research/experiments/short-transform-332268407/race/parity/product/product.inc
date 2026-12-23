static constexpr u32 groups = lanes / 32;
    Buffer<u32> weights{nullptr, &gpu.queue, product::length};
    Buffer<u32> left{nullptr, &gpu.queue, groups};
    Buffer<u32> right{nullptr, &gpu.queue, groups};
    Buffer<u32> output{nullptr, &gpu.queue, groups};
    Buffer<u32> productStats{nullptr, &gpu.queue, 2};

    void initProducts() {
        weights.write(product::weights());
        gpu.kfftP.setFixedArgs(3, a, weights, right);
        gpu.kCarryA.setFixedArgs(7, weights, output);
        gpu.kCarryM.setFixedArgs(7, weights, output);
    }

    void checkedMultiply(unsigned k) {
        // The staging register is free between synchronous checks. Keep
        // the left operand for recovery and the final Gerbicz identity.
        gpu.bufStage << gpu.bufCheck;
        productStats.zero();

        // Mirror Gpu::modMul, recording the two transforms separately.
        gpu.kfftP.setFixedArgs(5, right);
        gpu.fftP(gpu.buf1, gpu.bufData);
        gpu.fftMidIn(gpu.buf1);
        gpu.kfftP.setFixedArgs(5, left);
        gpu.kCarryA.setFixedArgs(5, off, productStats);
        gpu.mul(gpu.bufCheck, gpu.buf1, gpu.buf2, false);

        const auto counts = productStats.read();
        const u64 x = product::sum(left);
        const u64 y = product::sum(right);
        const u64 z = product::sum(output);
        const u64 diff = (z + product::q - x*y % product::q) % product::q;
        std::printf("PRODUCT step=%u x=%u y=%u z=%u diff=%u near_limit=%u\n",
                    k, u32(x), u32(y), u32(z), u32(diff), counts[1]);
        if (counts[0]) throw std::runtime_error("square parity applied to a product");
        if (!diff && !counts[1] && (x || y || z)) return;

        const auto expected = product::exact(gpu.readAndCompress(gpu.bufStage), gpu.readData());
#ifdef TEST_WRAP
        const mpz_class span = ((mpz_class(1) << 31) - 1) * ((mpz_class(1) << 61) - 1);
        const mpz_class modulus = (mpz_class(1) << exponent) - 1;
        const mpz_class damaged = (product::integer(expected) + span) % modulus;
        if (diff != 1879048448 || counts[1] || product::integer(gpu.readCheck()) != damaged)
            throw std::runtime_error("wrong injected wrap or syndrome");
        std::puts("PASS raw product differs from GMP by exactly one CRT modulus");
#endif
        gpu.writeIn(gpu.bufCheck, expected);
        expect(gpu.readCheck(), expected, "recovered product from GMP");
    }
