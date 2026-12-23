    void laneControls(unsigned index) {
        if (gpu.N == (11u << 20)) return;
        constexpr unsigned n = 10u << 20;
        static_assert(exponent == 371326717 && exponent/n == 35);
        if (index != 1 || gpu.N != n || gpu.E != exponent || gpu.fft.WordSize != 8)
            throw std::runtime_error("unexpected M19 control plan");

        // X = -D, Y = D-1, with D's digits one below each positive half-base.
        // Every raw coefficient has one sign and n terms weighted by 1 or 2.
        // Even allowing the primary's M31 offset, each centered lift misses
        // by 1..6 multiples of Q. That error survives reduction: Q is coprime
        // to 2^p-1, and even 18*sum(2^e_i) < 2^p-1 since every width is >=35.
        constexpr i128 half = i128(1) << 34;
        constexpr i128 m31 = (i128(1) << 31)-1;
        constexpr i128 q = m31*((i128(1) << 61)-1);
        static_assert(n*(half-2)*(half-2) > q/2 + m31);
        static_assert(2*n*(2*half)*(2*half) < 6*q);
        static_assert(exponent%31 != 0 && exponent%61 != 0);

        // Build the exact reference independently of the native digit packing.
        // D has every bit set except the top bit of each variable-width digit.
        const mpz_class d = [] {
            Words words(wordCount, UINT32_MAX);
            words.back() = (1u << (exponent%32))-1;
            for (unsigned k = 1; k <= n; ++k) {
                const u64 top = (u64(k)*exponent-1)/n;
                words[top/32] &= ~(1u << (top%32));
            }
            return asInteger(words);
        }();
        const mpz_class square = reducedProduct(d, d);
        const mpz_class modulus = (mpz_class(1) << exponent)-1;
        auto upload = [&](Buffer<Word>& buffer, bool positive) {
            std::vector<Word> digits(n);
            for (unsigned k = 0; k < n; ++k) {
                const Word magnitude = (Word(1) << (bitlen(n, exponent, k)-1))-1;
                digits[k] = positive ? magnitude : -magnitude;
            }
            if (positive) --digits[0];
            // The signed overload transposes logical digits into native PFA order.
            gpu.writeIn(buffer, std::move(digits));
        };
        auto check = [](const Words& result, const mpz_class& expected, const char* error) {
            validate(result);
            if (asInteger(result) != expected) throw std::runtime_error(error);
        };

        upload(gpu.bufData, false);
        squares(gpu.bufData, 1);
        check(gpu.readData(), square, "M19 endpoint square mismatch");
        upload(gpu.bufData, false);
        squares(gpu.bufData, 1, true);
        check(gpu.readData(), (3*square)%modulus, "M19 endpoint triple square mismatch");
        // Exercise the full-width leading carry on an aliased operand, then
        // immediately consume its three transformed outputs in a new square.
        upload(gpu.bufData, false);
        squares(gpu.bufData, 2);
        check(gpu.readData(), reducedProduct(square, square), "M19 fused endpoint mismatch");
        upload(gpu.bufData, false);
        upload(gpu.bufCheck, true);
        gpu.modMul(gpu.bufCheck, gpu.bufData);
        gpu.queue.finish();
        // X*Y = D-D^2, so the product control reuses the single GMP square.
        mpz_class product = d-square;
        if (product < 0) product += modulus;
        check(gpu.readCheck(), product, "M19 endpoint unequal product mismatch");
        std::puts("PASS M19 controls");
    }
