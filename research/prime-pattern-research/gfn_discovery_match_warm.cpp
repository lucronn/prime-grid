// Test-only driver for small images encoded independently in Python.
#include "gfn_discovery_match_warm.h"
#include <iomanip>
#include <iostream>

int main() {
    using namespace parity_restart::detail;
    std::size_t count = 0, n;
    std::string low, high, failure;
    while (std::cin >> n >> low >> high >> std::quoted(failure)) {
        Image image(11*n);
        Bits bits(n);
        for (auto& x : image) std::cin >> x;
        for (auto& bit : bits) {
            unsigned value = 0;
            std::cin >> value;
            bit = std::uint8_t(value);
        }
        require(bool(std::cin),"short test image");
        const auto* parity = failure=="warm image overlap"
            ? reinterpret_cast<const std::uint8_t*>(image.data()) : bits.data();
        std::string observed;
        try {
            match_warm::detail::verify(image.data(),parity,n,low.c_str(),high.c_str());
        } catch (const std::runtime_error& error) {
            observed = error.what();
        }
        if (observed!=failure) {
            std::cerr << "Case " << count << " expected [" << failure
                      << "] received [" << observed << "]\n";
            return 1;
        }
        ++count;
    }
    require(std::cin.eof() && count,"missing warm tests");
    std::cout << count << '\n';
}
