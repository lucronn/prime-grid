"""Validate a shared inverse scan against individual FLINT primality decisions."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpz

from batch import locate, lucas, number
from check import HERE, check


def verify():
    count = 1 << 21
    source = HERE/"stream.cpp"
    with TemporaryDirectory() as temp:
        binary = Path(temp)/"stream"
        subprocess.run(["c++","-std=c++17","-O3",str(source),"-o",str(binary)],check=True)
        start = monotonic()
        result = subprocess.run([str(binary)],capture_output=True,check=True)
        scan_seconds = monotonic()-start
    divisors,pairs,coprime = map(int,result.stderr.split())
    bits = result.stdout
    check(len(bits) == count//8, "short result")
    start = monotonic()
    independent = bytearray(len(bits))
    for j in range(count):
        if fmpz(number(26,24,j)).is_prime():
            independent[j//8] |= 1 << (j%8)
    validation_seconds = monotonic()-start
    check(independent == bits, "scan disagrees with FLINT")

    # Exercise all contiguous groups of 16 in the partition. The score of
    # the group is available from the scan; check every selected candidate.
    stats = Counter()
    for offset in range(0,len(bits),2):
        occupancy = bits[offset]+256*bits[offset+1]
        index = locate(16,lambda j: (occupancy >> j).bit_count()%2)
        stats["groups"] += 1
        stats["nonempty"] += int(bool(occupancy))
        stats["primes"] += occupancy.bit_count()
        if index is not None:
            n = number(26,24,offset*8+index)
            check(lucas(n), "Lucas proof failed")
            stats["selected_and_proved"] += 1
    data = dict(count=count,first=number(26,24,0),last=number(26,24,count-1),
                input_bits=51,output_bytes=len(bits),divisors=divisors,
                pairs=pairs,coprime_pairs=coprime,bitmap_sha256=sha256(bits).hexdigest(),
                results=dict(stats))
    return data,dict(scan=scan_seconds,flint=validation_seconds)


if __name__ == "__main__":
    data,timings = verify()
    path = HERE/"stream.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as out:
            json.dump(dict(**data,seconds=timings),out,indent=2)
            out.write("\n")
    saved = json.loads(path.read_bytes())
    saved.pop("seconds")
    check(saved==data,"changed interval")
    print(data,timings)
