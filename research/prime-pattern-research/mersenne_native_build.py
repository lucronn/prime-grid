"""Stage the experimental 10M PRPLL sources and build the Metal driver."""

from hashlib import sha256
from pathlib import Path
import shutil
import subprocess

from mersenne_guarded_replay import RACE


PRPLL = RACE / "checked-prpll"
REVISION = "1f58cbc624bc8659f01ee556398bf164f32a500d"
ARCHIVED = PRPLL / "build-metal"


def _change(path: Path, old: str, new: str) -> None:
    text = path.read_text()
    if text.count(old) != 1:
        raise ValueError(f"Unexpected PRPLL source in {path.name}: {old}")
    path.write_text(text.replace(old, new))


def _stage(work: Path, overrides: dict[str, str], *, guard=False) -> Path:
    if (PRPLL / "revision").read_text().strip() != REVISION:
        raise ValueError("Unexpected PRPLL revision")
    src = work / "src"
    shutil.copytree(PRPLL / "src", src, dirs_exist_ok=True,
                    ignore=shutil.ignore_patterns("bundle.cpp"))
    patch_sources(src, overrides, guard=guard)
    return src


def patch_sources(src: Path, overrides: dict[str, str], *, guard=False) -> None:
    """Apply the same 10M host and kernel changes to either backend's source tree."""
    cl = src / "cl"
    unknown = overrides.keys() - {p.name for p in cl.glob("*.cl")}
    if unknown:
        raise ValueError(f"Unknown kernel overrides: {sorted(unknown)}")
    for name, text in overrides.items():
        # genbundle.sh reads newline-terminated lines.
        (cl / name).write_text(text if text.endswith("\n") else text + "\n")

    _change(src / "FFTConfig.h", "return r == 3 || r == 7 || r == 9 || r == 11 ||",
            "return (t == FFT3161 && m == 10) || r == 3 || r == 7 || r == 9 || r == 11 ||")
    # The symbolic FFT3161 constant is defined later in base.cl.
    _change(cl / "base.cl", "#if NTT_GF31 && (PFA == 5 || PFA == 15)",
            "#if NTT_GF31 && (PFA == 15 || (PFA == 5 && (FFT_TYPE != 1 || MIDDLE != 10)))")
    # Both the tail tables and the host's PFA_W31 define use this function.
    # The quadratic slots supply the row shift. Only the binary phase remains.
    signature = "u64 pfaRootOfUnity(u32 q, u32 R) {"
    _change(src / "TrigBufCache.cpp", signature,
            signature + "\n  if (q == 31 && R == 5) return 1;")
    if guard:
        # The bounded driver only multiplies bufCheck by bufData. All other
        # inputs are squares of bufData or bufStage. Fused squares feed the
        # following input slot directly from their final carry pass.
        _change(src / "Gpu.cpp", "  kfftP(*out, in);",
                """  const u32 slot = 3*carryPos + (&in == &bufCheck ? 1u : 0u);
  kfftP(*out, in, bufTrigW, bufStatsCarry, slot);""")


def _host_objects(src: Path, flags: list[str]) -> list[Path]:
    # FFTShape::pfaMiddle is inline. Rebuild every dependent translation unit
    # so LTO cannot select a copy with the old predicate.
    cache = src.parent / "objects"
    cache.mkdir(exist_ok=True)
    headers = sha256(repr(flags).encode())
    for header in sorted(src.rglob("*.h")):
        headers.update(header.read_bytes())
    objects = []
    for obj in sorted(ARCHIVED.glob("*.o")):
        if obj.stem in ("main", "bundle"):
            continue
        dependencies = (ARCHIVED / ".d" / f"{obj.stem}.d").read_text()
        if "src/FFTConfig.h" not in dependencies:
            objects.append(obj)
            continue
        source = src / f"{obj.stem}.cpp"
        key = headers.copy()
        key.update(source.read_bytes())
        target = cache / f"{obj.stem}-{key.hexdigest()}.o"
        if not target.exists():
            partial = target.with_suffix(".partial")
            subprocess.run([*flags, "-c", source, "-o", partial],
                           cwd=cache, check=True, timeout=60)
            partial.replace(target)
        objects.append(target)
    return objects


def build(folder: Path, code: str, overrides: dict[str, str], *, guard=False, table=False,
          orbit=False) -> Path:
    """Use the same scratch folder to reuse host objects when varying kernels."""
    folder = folder.resolve()
    work = folder / "native-prpll"
    src = _stage(work, overrides, guard=guard)
    if table:
        if guard:
            raise ValueError("The carry table and checksum use different kernel signatures")
        from mersenne_table_patch import patch_metal
        patch_metal(src)
    if orbit:
        from mersenne_orbit_chain import patch_chain
        patch_chain(src)
    flags = ["clang++", "-std=c++20", "-O3", "-DNDEBUG", "-flto", "-DMETAL_BACKEND",
             "-I", str(src), "-I", str(src / "metal"), "-I", str(folder),
             "-I", str(RACE / "parity/product"), "-isystem", "/opt/homebrew/include"]
    objects = _host_objects(src, flags)
    driver = work / "driver.cpp"
    driver.write_text(code)
    bundle = work / "bundle.cpp"
    files = sorted((src / "cuda").glob("*.cuh")) + sorted((src / "cl").glob("*.cl"))
    gcd = sorted((src / "cl/gcd").glob("*.cl"))
    with bundle.open("wb") as out:
        subprocess.run(["bash", PRPLL / "genbundle.sh", *files, "--", *gcd],
                       cwd=work, stdout=out, check=True, timeout=30)
    binary = work / "native-square"
    subprocess.run([*flags, "-L/opt/homebrew/lib", driver, bundle, *objects, "-lgmpxx", "-lgmp",
                    "-framework", "Metal", "-framework", "Foundation", "-o", binary],
                   cwd=work, check=True, timeout=60)
    return binary
