"""Build a target-specific experimental header set from pinned Marin sources."""
import hashlib
from pathlib import Path
import shutil

root = Path(__file__).resolve().parent
source = root / "upstream"
target = root / "balanced"
for name, digest in {
    "include/marin/engine_gpu.h": "843cd6508a6afcde7bddc1eb7142b2d567b6c9b03277d11a71b3b581caf031ed",
    "include/marin/ibdwt.h": "0f03cb5b285d64656d267e3af639e42ae0ae8d6e40df758d8325240f1b04cb3b",
    "kernels/marin.cl": "50c83379c30888a908a0c4183d939254c66496ce5453cfaaa32351912ddd9951",
}.items():
    if hashlib.sha256((source / name).read_bytes()).hexdigest() != digest:
        raise ValueError("unexpected pinned source: " + name)

shutil.copytree(source / "include", target / "include", dirs_exist_ok=True)
marin = target / "include/marin"
host = (marin / "engine_gpu.h").read_text()

def once(s, old, new):
    if s.count(old) != 1:
        raise ValueError("ambiguous edit: " + old)
    return s.replace(old, new)

host = once(host, "\n\t\t_reg_count(reg_count), _n(ibdwt::transform_size(q))\n",
            "\n\t\t_reg_count(reg_count), _n(1u << 24)\n")
host = once(host, "const ocl::platform eng_platform = ocl::platform();",
            'if (q != 332268407 || reg_count != 4) throw std::invalid_argument("balanced probe configuration");\n'
            "\t\tconst ocl::platform eng_platform = ocl::platform();")
host = once(host, "return (_q == 0) ? 0xffffffffu : ibdwt::max_small_multiplier(_n, _q);",
            "return 3; /* Maximum small multiplier covered by the signed carry bound. */")
host = once(host, 'if (!_gpu->read_OpenCL("ocl/kernel.cl", "src/ocl/kernel.h", "src_ocl_kernel", src)) src << src_ocl_kernel;',
            "src << src_ocl_kernel;")

start = host.index("\tvoid set(const Reg dst, uint64 * const d) const override")
end = host.index("\n\tvoid set_mpz", start)
host = host[:start] + '''	void set(const Reg dst, uint64 * const d) const override
	{
		const size_t n = _n;
		std::vector<uint64> x(n);
		int64_t incoming = uint32(d[n - 1]) >> (_digit_width[n - 1] - 1);
		for (size_t k = 0; k < n; ++k)
		{
			const int64_t radix = int64_t(1) << _digit_width[k];
			const int64_t unsigned_digit = uint32(d[k]);
			if (unsigned_digit >= radix) throw std::invalid_argument("noncanonical upload digit");
			const int64_t outgoing = unsigned_digit >= radix / 2;
			const int64_t digit = unsigned_digit + incoming - radix * outgoing;
			incoming = outgoing;
			const uint64 field = digit < 0 ? MOD_P - uint64(-digit) : uint64(digit);
			const size_t pair = k / 4 + (k % 4) * (n / 4);
			x[k] = mod_mul(field, _weight[2 * pair]);
		}
		_gpu->write_reg(x.data(), size_t(dst));
	}
''' + host[end:]
start = host.index("\tvoid get(uint64 * const d, const Reg src) const override", start)
end = host.index("\n\tvoid copy(", start)
host = host[:start] + '''	void get(uint64 * const d, const Reg src) const override
	{
		const size_t n = _n;
		_gpu->read_reg(d, size_t(src));
		int64_t carry = 0;
		for (size_t k = 0; k < n; ++k)
		{
			const size_t pair = k / 4 + (k % 4) * (n / 4);
			const uint64 field = mod_mul(d[k], _weight[2 * pair + 1]);
			const int64_t value = field <= MOD_P / 2 ? int64_t(field) : -int64_t(MOD_P - field);
			const unsigned w = _digit_width[k];
			const int64_t radix = int64_t(1) << w;
			if (value < -radix/2 - 1 || value > radix/2 + 1)
				throw std::runtime_error("balanced digit bound exceeded");
			const int64_t s = value + carry;
			d[k] = uint64(s) & uint64(radix - 1);
			carry = s >> w;
		}
		while (carry != 0)
		{
			for (size_t k = 0; k < n && carry != 0; ++k)
			{
				const unsigned w = _digit_width[k];
				const int64_t s = int64_t(d[k]) + carry;
				d[k] = uint64(s) & ((uint64(1) << w) - 1);
				carry = s >> w;
			}
		}
		for (size_t k = 0; k < n; ++k) d[k] |= uint64(_digit_width[k]) << 32;
	}
''' + host[end:]
(marin / "engine_gpu.h").write_text(host)

cl = (source / "kernels/marin.cl").read_text()
start = cl.index("// Unweight, mul by a, carry (pass 1)")
end = cl.index("__kernel", cl.index("void carry_weight_mul_p1(", start))
cl = cl[:start] + (root / "balanced-carry.cl").read_text() + "\n" + cl[end:]
start = cl.index("// Carry, weight (pass 2)")
end = cl.index("__kernel", cl.index("void carry_weight_p2(", start))
cl = cl[:start] + cl[end:]
(target / "marin.cl").write_text(cl)
(marin / "ocl/kernel.h").write_text('#pragma once\nstatic constexpr char src_ocl_kernel[] = R"BALANCED(' + cl + ')BALANCED";\n')
