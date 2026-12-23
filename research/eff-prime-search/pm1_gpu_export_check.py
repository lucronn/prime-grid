"""Exercise the exporter with a genuine M25633 Mlucas control and pinned PrMers sources."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import pm1_gpu_export as converter
from pminus1_stage2 import FIRST, SECOND


P = 25633
FFT = 2048
DEPTH = 30
Q = 1971023903


def require(value, message):
    if not value:
        raise ValueError(message)


def span(contents, begin, end):
    start = contents.index(begin)
    return contents[start:contents.index(end, start)]


def build_stock_control(prmers, tmp):
    def pinned(path):
        return subprocess.check_output(
            ["git", "-C", prmers, "show", f"{converter.PRMERS_COMMIT}:{path}"], text=True)

    utils = pinned("include/core/AlgoUtils.hpp")
    mode = pinned("src/modes/RunPM1.cpp")
    writer = span(utils, "static inline constexpr uint64_t CHKSUMMOD", "static inline bool read_mers_file")
    reader = span(utils, "static inline bool read_text_file", "static inline std::vector<uint8_t> hex_to_bytes_reversed_pad8")
    loader = span(mode, "static bool load_pm1_s1_from_save(const std::string& path,\n",
                  "static bool load_pm1_s1_from_p95")
    preamble = """
#include <gmpxx.h>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
namespace core::algo {
"""
    control = """
int main(int argc, char **argv) {
    if (argc < 2 || argc > 4) return 1;
    uint64_t b1 = 0;
    uint32_t p = 0;
    mpz_class x;
    if (!load_pm1_s1_from_save(argv[1], b1, p, x)) return 2;
    if (argc == 2) return 0;
    if (argc == 4) {
        if (p != std::stoul(argv[2]) || b1 != std::stoull(argv[3]) || x <= 1 ||
            x >= ((mpz_class(1) << p) - 1)) return 7;
        const size_t width = (uint64_t(p) + 7) / 8;
        const size_t used = (mpz_sizeinbase(x.get_mpz_t(), 2) + 7) / 8;
        std::vector<unsigned char> bytes(width, 0);
        size_t count = 0;
        mpz_export(bytes.data() + width - used, &count, 1, 1, 1, 0, x.get_mpz_t());
        if (count != used) return 8;
        std::cout.write(reinterpret_cast<const char*>(bytes.data()), width);
        return std::cout ? 0 : 9;
    }
    if (p != 25633 || b1 != 10000) return 3;
    mpz_class base = 3, e = 1, m = (mpz_class(1) << p) - 1;
    for (unsigned long i = 2; i <= b1; ++i)
        mpz_lcm_ui(e.get_mpz_t(), e.get_mpz_t(), i);
    e *= 2 * p;
    mpz_class fresh, derived, direct;
    mpz_powm(fresh.get_mpz_t(), base.get_mpz_t(), e.get_mpz_t(), m.get_mpz_t());
    const mpz_class ratio = mpz_class(2) * 10007 * 10009 * 10037;
    mpz_powm(derived.get_mpz_t(), fresh.get_mpz_t(), ratio.get_mpz_t(), m.get_mpz_t());
    e *= ratio;
    mpz_powm(direct.get_mpz_t(), base.get_mpz_t(), e.get_mpz_t(), m.get_mpz_t());
    if (derived != x || direct != x) return 4;
    const unsigned long stage2prime = 38447, expected = 1971023903;
    if (2UL * p * stage2prime + 1 != expected) return 5;
    mpz_class z, factor;
    mpz_powm_ui(z.get_mpz_t(), x.get_mpz_t(), stage2prime, m.get_mpz_t());
    z -= 1;
    mpz_gcd(factor.get_mpz_t(), z.get_mpz_t(), m.get_mpz_t());
    if (factor != expected || !mpz_divisible_ui_p(m.get_mpz_t(), expected)) return 6;
    writeEcmResumeLine(argv[2], b1, p, x);
    return 0;
}
"""
    source = tmp / "stock.cpp"
    source.write_text(preamble + writer + reader + "\n}\nusing namespace core::algo;\n" + loader + control)
    compiler = shutil.which("c++")
    if not compiler:
        raise ValueError("C++ compiler required for the pinned reader/writer control")
    flags = []
    if Path("/opt/homebrew/opt/gmp").is_dir():
        flags = ["-isystem", "/opt/homebrew/opt/gmp/include", "-L/opt/homebrew/opt/gmp/lib"]
    executable = tmp / "stock-check"
    subprocess.run([compiler, "-std=c++17", "-O2", *flags, source, "-lgmpxx", "-lgmp", "-o", executable],
                   check=True)
    return executable


def expect_rejected(f, error, message):
    try:
        f()
    except error:
        return
    raise ValueError(message)


def check_export(output, stock):
    result = json.loads((output / "export.json").read_bytes())
    p, b1 = result["exponent"], result["B1"]
    name = f"resume_p{p}_B1_{b1}.save"
    save = output / name
    require(result["format_commit"] == converter.PRMERS_COMMIT and result["save_name"] == name,
            "wrong PrMers format or resume filename")
    require(converter.digest(save) == result["save_sha256"], "portable file SHA-256 mismatch")
    sha = hashlib.sha256()
    size = 0
    with subprocess.Popen([stock, save, str(p), str(b1)], stdout=subprocess.PIPE) as reader:
        while block := reader.stdout.read(1024 * 1024):
            sha.update(block)
            size += len(block)
        require(reader.wait() == 0, "stock PrMers reader rejected the resume file")
    require(size == (p + 7) // 8 == result["residue_bytes"] and sha.hexdigest() == result["residue_sha256_be"],
            "integer recovered by the stock reader differs from the Mlucas export")
    return {"exponent": p, "B1": b1, "prmers_reader_commit": converter.PRMERS_COMMIT,
            "save_sha256": result["save_sha256"], "residue_bytes": size, "residue_sha256_be": sha.hexdigest()}


def run(fixture, prmers, tmp):
    # Keep the control in its own directory and force several encoder chunks.
    converter.CHUNK = 29
    root = tmp / "native"
    shutil.copytree(fixture / FIRST, root / FIRST)
    stage = root / SECOND
    stage.mkdir()
    verifier = stage / "checkpoint-gcd"
    shutil.copy(fixture / SECOND / verifier.name, verifier)
    marker = stage / "predecessor.json"
    output = tmp / "export"

    def export():
        return converter.export(root, output, P, FFT, DEPTH)

    expect_rejected(export, FileNotFoundError, "missing predecessor was accepted")
    require(not output.exists(), "missing predecessor produced a publish directory")
    shutil.copy(fixture / SECOND / marker.name, marker)
    original_marker = marker.read_bytes()
    bad = json.loads(original_marker)
    bad["res64"] = "0000000000000000"
    marker.write_text(json.dumps(bad))
    expect_rejected(export, ValueError, "mismatching terminal log accepted")
    marker.write_bytes(original_marker)
    archive = root / FIRST / f"p{P}.s1"
    original = archive.read_bytes()
    corrupt = bytearray(original)
    corrupt[256] ^= 0x80
    archive.write_bytes(corrupt)
    expect_rejected(export, ValueError, "native residue corruption accepted")
    forged_marker = json.loads(original_marker)
    forged_marker["sha256"] = hashlib.sha256(corrupt).hexdigest()
    marker.write_text(json.dumps(forged_marker))
    expect_rejected(export, subprocess.CalledProcessError, "rehashed damaged native residue accepted")
    require(not output.exists(), "bad native data produced a publish directory")
    marker.write_bytes(original_marker)
    archive.write_bytes(original)
    result = export()
    size = (P + 7) // 8
    raw = original[10:10+size]
    save = output / result["save_name"]
    saved = save.read_bytes()
    matched = re.fullmatch(rb"METHOD=P-1; B1=10000; N=2\^25633-1; X=0x([0-9a-f]+); "
                           rb"CHECKSUM=(\d+); PROGRAM=PrMers; X0=0x3; Y=0x0; Y0=0x0; WHO=; TIME=;\n", saved)
    require(matched and matched[1] == format(int.from_bytes(raw, "little"), "x").encode(),
            "serialized canonical hex differs from native bytes")
    require(result["residue_bytes"] == size and result["residue_sha256_be"] == hashlib.sha256(raw[::-1]).hexdigest()
            and result["residue_sha256_le"] == hashlib.sha256(raw).hexdigest(), "canonical residue digest mismatch")
    require(result["mlucas_exponent_over_fresh_prmers"] == 2010613104662, "bad exponent ratio")
    require(result["save_sha256"] == hashlib.sha256(saved).hexdigest(), "bad .save SHA-256")
    require(json.loads((output / "export.json").read_bytes()) == result, "manifest did not round-trip")
    stock = build_stock_control(prmers, tmp)
    check_export(output, stock)
    rewritten = tmp / "stock.save"
    subprocess.run([stock, save, rewritten], check=True)
    require(rewritten.read_bytes() == saved, "pinned PrMers wrote a different .save")
    # (q−1)/(2p) is prime, so a single stock stage-two exponent yields the factor.
    require(pow(2, P, Q) == 1, "a reported factor fails independent modular verification")
    require(export() == result, "idempotent export differs")
    archive.rename(stage / archive.name)
    require(export() == result, "stage-two archive fallback differs")
    wrong = saved.replace(b"CHECKSUM=" + matched[2], b"CHECKSUM=0")
    save.write_bytes(wrong)
    require(subprocess.run([stock, save], stderr=subprocess.DEVNULL).returncode == 2,
            "pinned loader accepted a corrupt CHECKSUM")
    expect_rejected(export, ValueError, "corrupt existing export was accepted")
    require(save.read_bytes() == wrong, "corrupt existing output was overwritten")
    print(json.dumps({"exponent": P, "verified_factor": Q, "stage2_prime": 38447, **result}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path, help="M25633 Mlucas control directory, or export directory with --check-export")
    parser.add_argument("prmers", type=Path, help="PrMers git checkout with the pinned commit")
    parser.add_argument("--check-export", action="store_true",
                        help="hash the full-width integer recovered by the stock reader from an existing .save")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="pm1-export-control-") as work:
        if args.check_export:
            print(json.dumps(check_export(args.path, build_stock_control(args.prmers, Path(work))), indent=2))
        else:
            run(args.path, args.prmers, Path(work))
