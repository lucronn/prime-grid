#if FIELD_MODE != 0
__kernel void check_words(__global ulong *reg, __global const ulong *root) {
    __global ulong *out = reg + 8 * get_global_id(0);
    const ulong x = out[0], y = out[1];
    const ulong b = y >= MOD_P ? y - MOD_P : y;
    const ulong a = x >= MOD_P ? x - MOD_P : x;
    out[0] = mod_mul(x, y);
    out[1] = mod_sqr(x);
    out[2] = mod_muli(x);
    out[3] = mod_add(a, b);
    out[4] = mod_sub(a, b);
    out[5] = loose_add(x, b);
    out[6] = mod_sub(x, b);
    out[7] = reduce(x, y);
}
#endif
