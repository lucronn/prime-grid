"""Check the PrMers Aevum plugin against exact LL residues on an Apple M4."""

import argparse
import ctypes as C
import hashlib
from pathlib import Path
from time import monotonic


P = 344700023
HANDLE = C.c_void_p
SIZE = C.c_size_t
WORD = C.c_uint32
WORDS = C.POINTER(WORD)


def probe(library, refs, tune, requested_plan=None, dense_only=False):
    dll = C.CDLL(str(library.resolve()))

    def bind(name, result, *args):
        f = getattr(dll, "aevum_engine_" + name)
        f.restype = result
        f.argtypes = list(args)
        return f

    version = bind("version", C.c_char_p)
    error = bind("last_error", C.c_char_p)
    resolve = bind("resolve_fft", C.c_int, WORD, C.c_char_p, C.c_char_p, SIZE)
    create = bind("create_ex", HANDLE, WORD, SIZE, WORD, C.c_int, C.c_char_p, C.c_char_p, WORD)
    destroy = bind("destroy", None, HANDLE)
    word_count = bind("word_count", SIZE, HANDLE)
    sync = bind("sync", C.c_int, HANDLE)
    seed = bind("set_u32", C.c_int, HANDLE, SIZE, WORD)
    write = bind("set_words", C.c_int, HANDLE, SIZE, WORDS, SIZE)
    read = bind("get_words", C.c_int, HANDLE, SIZE, WORDS, SIZE)
    square = bind("square_mul", C.c_int, HANDLE, SIZE, WORD)
    sub = bind("sub_u32", C.c_int, HANDLE, SIZE, WORD)

    def check(result, label):
        if not result:
            raise RuntimeError(f"{label}: {error().decode(errors='replace')}")

    spec = C.create_string_buffer(256)
    requested = requested_plan.encode() if requested_plan else None
    check(resolve(P, requested, spec, C.sizeof(spec)), "resolve_fft")
    print(f"M{P} Aevum {version().decode()} plan={spec.value.decode()}", flush=True)
    start = monotonic()
    h = create(P, 3, 0, 1, spec.value, bytes(tune.resolve()), 2)
    check(h, "create LL engine")
    try:
        check(sync(h), "constructor synchronization")
        print(f"setup_seconds={monotonic() - start:.6f}", flush=True)
        count = word_count(h)
        if count != (P + 31) // 32:
            raise RuntimeError(f"unexpected count of 32-bit words: {count}")
        words = (WORD * count)()

        def read_value(label):
            check(read(h, 0, words, count), label)
            return int.from_bytes(memoryview(words).cast("B"), "little")

        check(seed(h, 0, 4), "set seed")
        check(sync(h), "sync seed")
        got = read_value("seed readback")
        if got != 4:
            raise ValueError(f"seed readback differs from 4, bits={got.bit_length()}, low64={got & (2**64-1):016X}")
        print("CPU match seed=4", flush=True)
        if dense_only:
            data = (refs / "expected-48.bin").read_bytes()
            digest = hashlib.sha256(data).hexdigest()
            if digest != "630b365a63f58e0d9928874a3e395d34997a06266f0f6f118987e57595a9ee75":
                raise ValueError("step-48 seed digest")
            expected = int.from_bytes(data, "big")
            packed = expected.to_bytes(count * 4, "little")
            C.memmove(words, packed, len(packed))
            check(write(h, 0, words, count), "upload dense seed")
            check(sync(h), "synchronize dense seed")
            if read_value("step-48 dense seed readback") != expected:
                raise ValueError("uploaded dense step-48 residue mismatch")
            print(f"full CPU match seed LL(48) sha256={digest}", flush=True)
            for step in range(49, 53):
                start = monotonic()
                check(square(h, 0, 1), "dense square")
                check(sync(h), "synchronize dense square")
                squared = monotonic()
                check(sub(h, 0, 2), "dense subtraction")
                check(sync(h), "synchronize dense subtraction")
                end = monotonic()
                got = read_value(f"LL({step}) readback")
                expected = int.from_bytes((refs / f"expected-{step}.bin").read_bytes(), "big")
                print(f"LL({step}) dense_square_ms={(squared - start) * 1000:.3f} "
                      f"subtract_ms={(end - squared) * 1000:.3f} "
                      f"low64={got & (2**64 - 1):016X} full_match={got == expected}", flush=True)
                if got != expected:
                    raise ValueError("GPU and CPU dense iteration differ")
            return
        start = monotonic()
        check(square(h, 0, 1), "first square")
        check(sync(h), "synchronize first square")
        print(f"first_square_seconds={monotonic() - start:.6f}", flush=True)
        got = read_value("square readback")
        if got != 16:
            raise ValueError(f"first square differs from 16, bits={got.bit_length()}, low64={got & (2**64-1):016X}")
        print("CPU match first_square=16", flush=True)
        check(sub(h, 0, 2), "subtract 2")
        check(sync(h), "synchronize first subtraction")
        if read_value("LL(1) readback") != 14:
            raise ValueError("LL(1) differs from 14")
        print("CPU match LL(1)=14", flush=True)
        expected = 14
        first = 1
        for stop in (8, 16, 24, 32, 40, 48):
            print(f"begin group {first + 1}..{stop}", flush=True)
            start = monotonic()
            for _ in range(first, stop):
                check(square(h, 0, 1), "square")
                check(sub(h, 0, 2), "subtract 2")
            check(sync(h), "synchronize group")
            seconds = monotonic() - start
            got = read_value(f"LL({stop}) readback")
            if stop <= 16:
                for _ in range(first, stop):
                    expected = expected * expected - 2
            else:
                expected = int.from_bytes((refs / f"expected-{stop}.bin").read_bytes(), "big")
            print(f"LL({stop}) group_steps={stop - first} seconds={seconds:.6f} "
                  f"ms_per_step={seconds * 1000 / (stop - first):.3f} "
                  f"low64={got & (2**64 - 1):016X} full_match={got == expected}", flush=True)
            if got != expected:
                raise ValueError("GPU and CPU residues differ")
            first = stop
    finally:
        destroy(h)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("tune_directory", type=Path)
    parser.add_argument("--plan", help="request an alternative compatible transform shape")
    parser.add_argument("--dense-only", action="store_true", help="start at LL(48), compare through LL(52)")
    args = parser.parse_args()
    probe(args.library, args.references, args.tune_directory, args.plan, args.dense_only)
