    // Sieve the small CPU sample independently. Start at the actual
    // integer r and q, solving for a zero with the Euclidean algorithm.
    std::vector<unsigned char> eliminated(length, 0);
    for (U s : primes) {
        for (auto [initial, step] : std::array<std::pair<Big,Big>,2>{{
                {b.start, wheel}, {first, stride*wheel}}}) {
            int64_t a = step%s, v = s, x = 1, y = 0;
            if (!a) {
                require(initial%s != 0, "constant progression struck");
                continue;
            }
            while (v) {
                const int64_t quotient = a/v;
                int64_t next = a-quotient*v;
                a = v; v = next;
                next = x-quotient*y;
                x = y; y = next;
            }
            require(a == 1, "invalid CPU sieve modulus");
            U index = (s-U(initial%s))*W((x+s)%s)%s;
            require((initial + index*step)%s == 0, "invalid CPU strike");
            for (U i=index; i<length; i+=s) eliminated[i]=1;
        }
    }
    for (U i=0; i<length; ++i)
        require(seen[i] + eliminated[i] == 1, "sieve mismatch");
}
