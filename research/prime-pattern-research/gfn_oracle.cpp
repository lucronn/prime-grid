// Keep the two original host validators in the same translation unit so
// the mixed-product check uses the identical signed-digit decoder.
#include "quartet_lazy_validate.cpp"
#include "quartet_validate.cpp"

bool verify_product(const uint32_t* left, const uint32_t* right, const uint32_t* result) {
    if (!left || !right || !result) return false;
    static const Radix base;
    mpz_class x, y, z;
    if (!base.unpack(left, x) || !base.unpack(right, y) || !base.unpack(result, z))
        return false;

    // Each decoded value has magnitude <2N by the digit bound. Thus
    // |xy-z| < 6N^2, inside the two-step divisibility check's 32N^2 limit.
    x *= y;
    x -= z;
    return base.divisible(x);
}
