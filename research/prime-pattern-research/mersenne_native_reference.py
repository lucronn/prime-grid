"""Single-threaded GMP reference for the native base-3 Gerbicz intervals."""

from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import monotonic, process_time

from mersenne_guarded_replay import ARCHIVE, check_host, digest

EXPONENT = 408_944_629
BLOCK = 8
ENDPOINTS = (69, 133)

# Full-size GMP 6.3.0 replay. Check all four before reusing any files.
EXPECTED = {
    "residue-69.bin": "88777fb5b74106136d49248dc9518c439b65773c296252741f7125906be0a2a8",
    "product-69.bin": "4e52d52f3e7015a4c1678ce1488de497e97a6f7d5588b038d30cdd9d3a742b51",
    "residue-133.bin": "3c16bcab45d61d99c7fa9f03c489a34b13eda3d678584c6cdbf2b464ed4c0255",
    "product-133.bin": "6fd67a014b09a3e53d15e2be403b6d8b994e2ef5b53b151a83458100a8f3c720",
}


def verify(folder: Path):
    for name, expected in EXPECTED.items():
        path = Path(folder) / name
        if path.stat().st_size != (EXPONENT+7)//8 or digest(path) != expected:
            raise ValueError(f"Endpoint differs from independent GMP replay: {name}")
    print("MATCH all four GMP checkpoint digests", flush=True)


def _save(path, value, width):
    raw = value.to_bytes(width, "big")
    expected = sha256(raw).hexdigest()
    if path.exists():
        if path.stat().st_size != width or digest(path) != expected:
            raise ValueError(f"Existing endpoint differs from GMP: {path.name}")
    else:
        with TemporaryDirectory(dir=path.parent) as staging:
            pending = Path(staging) / path.name
            pending.write_bytes(raw)
            pending.replace(path)
    print("REFERENCE", path.name, "bytes", width, "sha256", expected, flush=True)


def generate(folder: Path):
    """Write or verify four fixed-width big-endian endpoints under the caller's lock."""
    sys.path.insert(0, str(ARCHIVE / "prmers-handoff/vendor"))
    import gmpy2 as g

    check_host()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    p = EXPONENT
    modulus = (g.mpz(1) << p) - 1
    width = (p + 7) // 8

    def fold(value):
        # The product of two canonical residues is below modulus squared.
        result = (value & modulus) + (value >> p)
        return result - modulus if result >= modulus else result

    phase = p % BLOCK
    residue = product = g.powmod(3, 1 << phase, modulus)
    print("REFERENCE", g.mp_version(), "gmpy2", g.version(), "p", p, "start", phase, flush=True)
    for step in range(phase + BLOCK, ENDPOINTS[-1] + 1, BLOCK):
        wall, cpu = monotonic(), process_time()
        for j in range(BLOCK):
            if j % 4 == 0:
                check_host()
            residue = fold(residue * residue)
        # D_k includes the initial residue and every eighth residue thereafter,
        # including those in the interval preceding the current checkpoint.
        product = fold(product * residue)
        if not (0 < residue < modulus and 0 < product < modulus):
            raise ArithmeticError(f"Invalid register at step {step}")
        print(f"BLOCK {step} wall {monotonic()-wall:.3f} cpu {process_time()-cpu:.3f}", flush=True)
        if step in ENDPOINTS:
            check_host()
            _save(folder / f"residue-{step}.bin", residue, width)
            _save(folder / f"product-{step}.bin", product, width)
