"""Build and independently check the gate and the scheduled fourth-power join."""
from array import array
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from struct import pack, unpack
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
from time import perf_counter

from flint import fmpz
import numpy as np

import gfn_family_four_gate as gate
import gfn_family_four_gate90 as gate90
import gfn_family_four_wave_inverse as inverse
import gfn_family_four_wave_plan as graph
import gfn_family_four_twist_host as reference
from gfn_discovery_fingerprint_host import HEADER, PRIMARY, configuration, manifest
from gfn_discovery_grid_reference import RADIX
from gfn_family_four_even_census import REFERENCE
from gfn_family_four_twist import N
from gfn_family_square_host import passing
from gfn_five_sources import _replace
from gfn_fourth_codegen import audit
from structure import progression_primes


HEADER_WAVE = Path(__file__).with_suffix(".cuh")
HOST = Path(__file__).with_name("gfn_family_four_wave_host.cpp")
THREADS = (256, 320, 384)
DIGIT = (1 << 29)-1
REPLAY = "4d7b5817c5df457d6cbf3681a0f511fdc403543f7759052a356bb8afc5d7f5fd"


def helpers(data):
    """Reuse the measured 128-bit inverse, six-product tag, and full confirmation."""
    h = data[HEADER]
    source = data["gfn_discovery_grid.cu"]
    tags = h[h.index("__device__ __forceinline__ Big inverse128"):h.index("template<bool Left>")]
    check = source[source.index("__device__ Digits convert"):
                   source.index("__device__ __forceinline__ Digits pair_product")]
    assert "s<21" in check and "U tag(" in tags
    return ("#pragma once\nnamespace four_wave {\nusing namespace progression;\n"
            +tags+check+"} // namespace four_wave\n")


def fast_gate():
    code = gate.HEADER.read_text()
    code = _replace(code, '#include "gfn_progression_gate.cuh"',
                    '#include "gfn_progression_gate.cuh"\n#include "gfn_family_four_gate90.cuh"')
    return _replace(code, "    if (k < (W(1)<<48) || k >= (W(1)<<62)) return gate_detail::euler(k);",
                    "    if (t >= (W(1)<<60)) return four_gate90::passes(t);\n"
                    "    if (k < (W(1)<<48)) return gate_detail::euler(k);")


def headers(data, fast=False):
    result = {
        "gfn_progression.cuh": data["gfn_progression.cuh"],
        "gfn_inverse_gate.cuh": data["gfn_inverse_gate.cuh"],
        "gfn_progression_gate.cuh": gate.gate_header(data),
        gate.HEADER.name: gate.HEADER.read_text(),
        "gfn_family_four_ops.cuh": helpers(data),
        HEADER_WAVE.name: HEADER_WAVE.read_text(),
    }
    if fast:
        result[gate.HEADER.name] = fast_gate()
        result[gate90.HEADER.name] = gate90.HEADER.read_text()
    return result


def prepare(folder, sources):
    for name, body in sources.items():
        (folder/name).write_text(body)
    code = gate.DEVICE+'#include "gfn_family_four_wave.cuh"\nnamespace four_wave {\n'
    for n in THREADS:
        code += (f"template __global__ void screen<{n}>(const W*,const Plan*,U,"
                 "Output*,Hit*,U,W,Digits*);\n")
    (folder/"wave.cu").write_text(code+"}\n")
    compiled = audit(folder,"wave.cu")
    assert len(compiled)==4
    sizes = []
    for name, item in compiled.items():
        assert item["min_blocks"]==2 and item["local"]==0
        assert not any("local." in op for op in item["ops"])
        if "four_gate" in name:
            assert (item["shared"], item["max_threads"], item["barriers"])==(17412,256,3)
        else:
            assert "four_wave" in name
            assert item["shared"]==32388 and item["barriers"]==10
            sizes.append(item["max_threads"])
    assert sorted(sizes)==list(THREADS)
    binary = folder/"verify"
    (folder/"verify.cpp").write_text(gate.serial_prefix()+HOST.read_text())
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         "-fsanitize=undefined", "-fno-sanitize-recover=all", "verify.cpp", "-o", binary],
        cwd=folder, check=True, timeout=45)
    return binary


def positive_control(x):
    first = gate.LAST-gate.WIDTH
    t = next(t for t in passing(first,24)[1] if fmpz((t << 24)+1).is_prime())
    q = (t << 24)+1
    v = next(v for v in range(2,256) if pow(v,(q-1)//2,q)==q-1)
    assert (q-1) % (2*N)==0
    root = pow(v,(q-1)//(2*N),q)
    factor = 20*x**4
    partner = root*pow(factor,-1,q) % q
    assert q.bit_length()==85 and pow(factor*partner,N,q)==q-1
    assert pow(factor*(partner+1),N,q)!=q-1
    print("Planted and changed confirmation at 85 bits", t, q)
    return pack("<Q",t)+partner.to_bytes(16,"little")+(partner+1).to_bytes(16,"little")


def read_hits(stream, sample, side=graph.SIDE):
    hits, checks, errors = unpack("<3Q",stream.read(24))
    assert not errors and hits <= checks and hits <= 1 << 19
    keys = stream.read(2*side*12) if sample else None
    triples = np.frombuffer(stream.read(16*hits), dtype=[("t","<u8"),("i","<u4"),("j","<u4")])
    assert len(triples)==hits
    if hits:
        assert triples["i"].max()<side and triples["j"].max()<side
    return triples, checks, keys


def check_census(stream, positions, *, side=graph.SIDE, expected_bands=None):
    if expected_bands is None:
        expected_bands = ((36, 760_010, REFERENCE[36][1]), (40, 1_505_438, REFERENCE[40][1]))
    digest = sha256()
    count = seen = probes = 0
    for bits, expected, hit_digest in expected_bands:
        while seen<len(positions) and positions[seen] < 1 << (bits-24):
            t = positions[seen]
            triples, checks, _ = read_hits(stream, False, side)
            assert (triples["t"]==t).all()
            packed = np.empty((len(triples),3),dtype="<u4")
            packed[:,0], packed[:,1], packed[:,2] = t, triples["i"], triples["j"]
            digest.update(packed)
            seen += 1
            count += len(triples)
            probes += checks
        primes = np.array(positions[:seen],dtype="<u8")*(1<<24)+1
        assert (sha256(primes).hexdigest(), digest.hexdigest()) == (REFERENCE[bits][0], hit_digest)
        assert count==expected
        print("Census bits, primes, hits, probes and ordered digest",bits,seen,count,probes,
              digest.hexdigest())
    assert seen==len(positions)


def expected_keys(x,y,t):
    q = (t << 24)+1
    # direct() returns negated right keys for its complementary lookup.
    left, right = reference.direct(x,y,t)
    return [RADIX*v % q for v in left]+[-RADIX*v % q for v in right]


def matches(data, expected):
    words = np.frombuffer(data,dtype="<u4").reshape(-1,3)
    if len(words)!=len(expected) or words.max()>DIGIT:
        return False
    return all(a+(b<<29)+(c<<58)==target
               for (a,b,c),target in zip(words.tolist(),expected,strict=True))


def check_windows(stream, starts, x, y, *, shallow_hits=461):
    side = len(x)
    assert side == len(y)
    probes_by_window = {}
    masked = tested = probes = count = 0
    digest = sha256()
    for start in starts:
        expected_mask, accepted = passing(start,24)
        sizes = unpack("<2I",stream.read(8))
        assert sizes==(expected_mask,len(accepted))
        positions = stream.read(len(accepted)*8)
        assert positions==array("Q",accepted).tobytes()
        triples, checks, keys = read_hits(stream, True, side)
        probes_by_window[start] = checks
        t = accepted[0]
        expected = expected_keys(x,y,t)
        assert matches(keys,expected)
        if start==reference.SHALLOW:
            assert triples.tolist()==reference.shallow(x,y)
            assert len(triples) == shallow_hits
            damaged = bytearray(keys)
            damaged[len(damaged)//2] ^= 1
            assert not matches(damaged,expected)
            altered = expected.copy()
            q = (t << 24)+1
            altered[side:] = [v*pow(5,N,q)%q for v in altered[side:]]
            assert not matches(keys,altered)
        elif start>=1<<46:
            assert not len(triples)
        else:
            for s,i,j in triples.tolist():
                q = (s << 24)+1
                assert s in accepted and pow(20*(x[i]*y[j])**4,N,q)==q-1
        digest.update(positions)
        digest.update(keys)
        digest.update(triples)
        masked += expected_mask
        tested += len(accepted)
        probes += checks
        count += len(triples)
    print("Synthetic windows, masked, positions, keys, hits, probes, digest",
          len(starts),masked,tested,len(starts)*2*side,count,probes,digest.hexdigest())
    return probes_by_window


def replay(binary, plan, x, y):
    primes = progression_primes(1<<24, (1<<40)-1)
    positions = [q>>24 for q in primes if q > 1 << 32]
    assert len(positions)==4858
    starts = [start+i*gate.WIDTH for start,n in gate.panels() for i in range(n)]
    request = (plan+pack("<I",len(positions))+array("Q",positions).tobytes()
               + positive_control(x[0])+pack("<I",len(starts))+array("Q",starts).tobytes())
    start = perf_counter()
    result = run([binary],input=request,stdout=PIPE,cwd=binary.parent,check=True,timeout=55)
    print("Instrumented replay wall seconds",perf_counter()-start)
    stream = BytesIO(result.stdout)
    check_census(stream,positions)
    check_windows(stream,starts,x,y)
    assert not stream.read(1)
    print("Complete replay bytes and digest",len(result.stdout),sha256(result.stdout).hexdigest())
    assert sha256(result.stdout).hexdigest()==REPLAY


def main():
    data = configuration(0).payload()
    assert manifest(data)==PRIMARY
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        plan, x, y = graph.build(folder)
        graph.damage_checks(plan,x,y)
        gate.verify(gate.prepare(folder,data))
        binary = prepare(folder,headers(data))
        inverse.verify(folder,plan)
        replay(binary,plan,x,y)
        print("Integrated high-band variant")
        binary = prepare(folder,headers(data,fast=True))
        replay(binary,plan,x,y)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable all arithmetic and layout checks")
    main()
