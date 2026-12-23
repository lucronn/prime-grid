"""Run a fixed-temperature-warmup split-ring comparison at identical input positions."""

from pathlib import Path
import sys

import gfn_ring_split_t4 as split
import gfn_t4


ROUNDS = 32
WARMUP = 24


def repeat(source):
    """Every order restores the same input and must reach the same reference output."""
    from gfn_five_sources import _replace

    source = _replace(source, "    U state = 0x54e33f21u;", "    U state = 0x6B93F2A7u;")
    source = _replace(source, "    int matched = 0;", """    int matched = 0;
    auto* saved = allocate<U>(words);
    int repeats = 0;""")
    source = _replace(source, "round<16;", f"round<{ROUNDS};")
    source = _replace(source, "if (round==8)", "if (round>0 && round%8==0)")
    source = _replace(source, "orders[(slice+round)%6]", "orders[(round&1) ? 5-slice : slice]")
    source = _replace(source, "                if (slice==5) {", """                if (!slice) {
                    check(cudaMemcpy(saved,image[0],bytes,cudaMemcpyDeviceToDevice));
                } else {
                    check(cudaMemset(alarm,0,sizeof(U)));
                    compare_chain<<<words/256,256>>>(saved,image[0],image[0],alarm);
                    check(cudaGetLastError());
                    U mismatch = ~0u;
                    check(cudaMemcpy(&mismatch,alarm,sizeof(U),cudaMemcpyDeviceToHost));
                    require(!mismatch,"control endpoint changed between orders");
                    ++repeats;
                }
                if (slice==5) {""")
    source = _replace(source, """                }
                check(cudaMemcpy(start[phase],image[0],bytes,cudaMemcpyDeviceToDevice));
                cursor[phase] += count;""", """                    check(cudaMemcpy(start[phase],image[0],bytes,cudaMemcpyDeviceToDevice));
                    cursor[phase] += count;
                }""")
    source = _replace(source, "matched==192 && cursor[0]==3168 && cursor[1]==3072",
                      "matched==384 && repeats==320 && cursor[0]==1056 && cursor[1]==1024")
    return _replace(source, "    check(cudaFree(alarm));", """    check(cudaFree(saved));
    check(cudaFree(alarm));
    std::printf("REPEATS %d\\n",repeats);""")


class Trial(split.Trial):
    name = "gfn-ring-position-four"
    driver = Path(__file__).name
    files = (*split.Trial.files, driver)
    identity = {"calibration": name}
    success = "PASS RING POSITION"
    window = 340

    @classmethod
    def payload(cls):
        from gfn_five_sources import _replace

        data = split.Trial.payload()
        data[cls.driver] = (gfn_t4.DIR/cls.driver).read_text()
        chain = "gfn_ring_chain.cuh"
        data[chain] = repeat(data[chain])
        unit = "gfn_ring_probe.cu"
        data[unit] = _replace(data[unit], split.Trial.success, cls.success)
        return data


if __name__ == "__main__":
    args = sys.argv[1:]
    if args == ["--run"]:
        from gfn_inverse_t4 import run_free

        run_free(Trial)
    else:
        gfn_t4.require(not any("--run".startswith(arg) for arg in args if arg.startswith("--")),
                       "use --run alone for a supervised free trial")
        gfn_t4.main(Trial, __doc__)
