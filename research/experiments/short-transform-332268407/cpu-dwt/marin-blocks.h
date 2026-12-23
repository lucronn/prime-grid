// Standalone CPU continuation using Mlucas 21.0.2's unshifted weighted transform.
// Called in the initialized PRP timing mode, before the stock iteration loop.
enum { search_p = 332268407, transform_n = 20 << 20, block_len = 64,
       phase_bits = search_p % block_len, register_size = (search_p + 7) / 8 };

static void require_ok(int condition, const char *what) {
    if (!condition) {
        fprintf(stderr, "CPU check failed: %s\n", what);
        exit(2);
    }
}

// Canonical files are big-endian, Mlucas converts little-endian limbs.
static void reverse_register(uint8 *bytes) {
    for (int j = 0; j < register_size / 2; ++j) {
        uint8 t = bytes[j];
        bytes[j] = bytes[register_size - j - 1];
        bytes[register_size - j - 1] = t;
    }
}

static void read_register(const char *path, uint8 *bytes) {
    FILE *fp = fopen(path, "rb");
    require_ok(fp != NULL, path);
    memset(bytes, 0, (register_size + 7) & ~7);
    require_ok(fread(bytes, 1, register_size, fp) == register_size &&
               fgetc(fp) == EOF && !ferror(fp) && bytes[0] < 128, path);
    require_ok(fclose(fp) == 0, path);
    reverse_register(bytes);
}

static void encode_register(double *src, uint8 *bytes) {
    convert_res_FP_bytewise(src, bytes, transform_n, search_p, NULL, NULL, NULL);
}

static void compare_register(const char *path, double *src, uint8 *input, uint8 *output) {
    read_register(path, input);
    encode_register(src, output);
    require_ok(memcmp(input, output, register_size) == 0, path);
}

static void restore_register(const char *path, double *dst, uint8 *input, uint8 *output) {
    read_register(path, input);
    require_ok(convert_res_bytewise_FP(input, dst, transform_n, search_p), path);
    compare_register(path, dst, input, output);
}

static void write_register(const char *path, double *src, uint8 *bytes) {
    encode_register(src, bytes);
    reverse_register(bytes);
    FILE *fp = fopen(path, "wbx");
    require_ok(fp != NULL, path);
    require_ok(fwrite(bytes, 1, register_size, fp) == register_size, path);
    require_ok(fclose(fp) == 0, path);
}

static void marin_power(double *reg, uint8 *other, int *scratch) {
    int first, product;
    FILE *fp = fopen("power.txt", "r");
    require_ok(fp != NULL && fscanf(fp, "%d%d", &first, &product) == 2, "power file");
    require_ok(fclose(fp) == 0, "power file close");
    require_ok(first >= phase_bits && first < (search_p + 127) / 128 - block_len &&
               first % block_len == phase_bits && (product == 0 || product == 1), "step bounds");
    uint8 *buffer = (uint8 *)scratch;
    restore_register("input.bin", reg, buffer, other);
    AME = MME = 0;
    AME_ITER_START = 0;
    // For the check product, D_next = D^(2^64) * 3^(2^55).
    // Multiply by 3 after square 9, letting the final 55 squares supply its exponent.
    if (product) {
        const int bit = (first + block_len - phase_bits - 1) % ITERS_BETWEEN_CHECKPOINTS;
        BASE_MULTIPLIER_BITS[bit >> 6] = 1ull << (bit & 63);
    }
    double elapsed = 0;
    int rc = mers_mod_square(reg, scratch, transform_n, first, first + block_len, 0,
                             search_p, 0, &elapsed, FALSE, NULL);
    require_ok(rc == 0 && MLUCAS_KEEP_RUNNING && RES_SHIFT == 0, "transform");
    require_ok(MME > 0.0 && MME < 0.32 && !NERR_ROE, "roundoff");
    write_register("output.bin", reg, buffer);
    compare_register("output.bin", reg, buffer, other);
    printf("POWER %d %d %d max_roundoff %.9f\n", first, first + block_len, product, MME);
}
