# Mlucas to stock PrMers Lucas–Lehmer checkpoint

The CPU converter reads a SHA-256-identified, unshifted Mlucas 21.0.2 checkpoint of \(2^{344700023}-1\) and writes the `llunsafe_m_344700023.ckpt` accepted by stock PrMers. The production transfer started at **8,000 completed squarings**, with low 64 bits `58B83979C6B89E2B`. The two source saves had SHA-256 `f67e31240241c81ddaa7850085a8102a2c39d3dc71c2c214836ce00ae334c2a0`. The canonical 43,087,503-byte big-endian residue had SHA-256 `f97fabe68ca860372394b533b35ce56133360d0783f6836acba5bdc29fc26cf8`. The unmodified GPU client reported that it resumed the checkpoint at iteration 8,000. [Native archive reader](prmers-target-import.py) · [CPU converter](mlucas_export_marin.cpp) · [Stock CLI resume path](https://github.com/cherubrock-seb/PrMers/blob/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a/src/modes/RunPrpOrLlMarin.cpp#L153)

The native v2 header carries the exponent, LL mode 2, Marin backend 1, completed iteration, and elapsed time. The initial transfer sets the elapsed time to zero. Stock allocates eight registers of 20,971,520 words. The converter weights each mixed-width digit of the canonical residue into R0, sets R1 to one, and initializes the scratch registers to zero. Stock rebuilds its transient registers on resume. The seeded file occupies about 160 MiB of allocated storage via sparse zero registers, with a logical length of 1,342,177,312 bytes. The wrapper verifies the whole R0 payload both ways and validates the stock CRC before publishing a new filename. [IBDWT digit widths and weights](https://github.com/cherubrock-seb/PrMers/blob/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a/include/marin/ibdwt.h#L151) · [Marin register upload and carry](https://github.com/cherubrock-seb/PrMers/blob/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a/include/marin/engine_gpu.h#L1606) · [Checkpoint wrapper](mlucas_export.py)

Build with the pinned PrMers include tree. The native file reader does the final CRC check. The following commands create a seed in a fresh save directory and launch the classic LL mode. Run PrMers from the isolated directory so it sees only the intended assignment. A local `Test=344700023` line uses the same exponent. The pinned worktodo parser tests passed with the actual exponent in the `Test`, `DoubleCheck`, assignment-ID and PRP cases. [Stock worktodo parser](https://github.com/cherubrock-seb/PrMers/blob/aa48ff32564597ce6b1f0e48a0b0dabf43c1835a/src/io/WorktodoParser.cpp#L293)

~~~zsh
clang++ -O3 -std=c++20 -I"$prmers_source/include" mlucas_export_marin.cpp -lz -o "$scratch/mlucas_export_marin"
python3 -B mlucas_export.py "$mlucas_archive" "$native_sha256" "$scratch/mlucas_export_marin" "$save_dir"
cd "$save_dir" && "$prmers_cli" 344700023 -llunsafe -engine-marin -d 0 -f "$save_dir"
~~~

To inspect a GPU-generated current or `.old` save, extract the state into a scratch directory. The extractor reads every register into the native CRC, decodes the actual R0 register, propagates wrap-around carries and canonicalizes zero. Its output name, `expected-STEP.bin`, uses the binary header's completed iteration. Existing output files are compared byte for byte. For example, the first GPU-generated checkpoint contained step **10,048** although the accompanying informational log printed `iter + 1=10049`. Its canonical SHA-256 is `3410d980cf0885af28d44ea9e887caa59ea8ad77eaf96f25d7010bae2eb355b6`.

~~~zsh
"$scratch/mlucas_export_marin" extract 344700023 "$gpu_checkpoint" "$output_dir"
python3 -B mlucas_export_compare.py "$independent_cpu_archive" "$cpu_sha256" "$output_dir/expected-10048.bin"
~~~

The second command uses `gmpy2` to advance a separate Mlucas state and compare the entire result. The CPU independently reached 10,000 at 04:22:48 UTC on December 9, 2026. Its native archive had SHA-256 `b7c205718ccd40582af1f9fb9f410a106d94c1ab2d4c9a731e76ea948ec1aa13`. The next 48 GMP updates took 134.33 seconds and matched **every byte of the GPU result at 10,048**, including low 64 bits `C0BEF2B723713622`. The stock file itself had SHA-256 `a1afa9a2c27c684e19c6bd67a7d97d92606dfca7a290f952799bf30f5a5d45c2`. [Independent arithmetic comparison](mlucas_export_compare.py)

The CPU then reached 12,000 at 04:33:49 UTC, with native archive SHA-256 `be7014814fe47ec5efd078fbcbd83b2c74efc7221a305180da1d0ffb20f55880` and low 64 bits `44D01A8138C7E2C8`. The next 96 GMP updates took **264.98 seconds** and matched **all 43,087,503 bytes of the GPU's terminal residue at 12,096**. Its canonical SHA-256 was `967ea35bfa5e3447b3325f8dff276422f786f2d5265bd9b70e7734d2ab4ae864`, and the low 64 bits were `599CC2D59745D157`. The full stock checkpoint file had SHA-256 `d28fb0f8f0a959cafe66bb3f7d6012c6f3544480cb56be47b570d1aab61f99b8`. This compares 4,096 GPU updates from the shared 8,000 anchor against an independently executed CPU continuation. [Independent arithmetic comparison](mlucas_export_compare.py)

Read-only APFS clones of the CPU checkpoints at 8,000, 10,000 and 12,000 are retained in `~/Library/Application Support/eff-prime-search/mlucas_export_archives`, with names of the form `p344700023.iter-12000`.

The CPU format audit also reconstructed and extracted archives at steps 121, 549, 1,477, 4,610 and 5,000. All five retained their recorded Mlucas hashes, three residue checksums, zero shift, and every original payload byte. The step-121 residue also has a prior independent GMP replay. The small format tests use a direct weight formula, a known LL recurrence, a synthetic cyclic carry over the high bit, and a corrupted stock CRC. [Five-archive audit](mlucas_export_audit.py)

~~~zsh
python3 -B mlucas_export_audit.py "$scratch/mlucas_export_marin" "$mlucas_archives" "$scratch"
~~~
