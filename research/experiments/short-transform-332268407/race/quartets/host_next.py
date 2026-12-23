"""Audit the row permutation, unchanged field operations, and the new proof schedule."""
from pathlib import Path
from hashlib import sha256
import json
import re
import sys
from math import prod

root = Path(__file__).resolve().parent
src = Path.home()/"Projects/eff-prime-search"
old = root/"cuda-lazy/source"
def digest(s):
    return sha256(s.encode()).hexdigest()

previous = (old/"quartet_lazy.cuh").read_text()
control = json.loads((root/"host-lazy.json").read_bytes())
assert digest(previous) == control["source"]
current = (src/"quartet_lazy.cuh").read_text()
assert current[:current.index("template<class Field, bool Paired")] == previous[:previous.index("template<class Field>\n__global__ void __launch_bounds__(256,3)")]
def inner(text):
    begin = text.index("Field f(moduli",text.index("middle(U*"))
    return text[begin:text.index("\n}",begin)]
assert inner(current) == inner(previous)
def permute(text):
    return text[text.index("template<int Stride"):text.index("__constant__ U moduli")]
assert permute((old/"quartet_bench.cu").read_text()) == permute((src/"quartet_bench.cu").read_text())
assert "if (Paired) block = (block >> 1) ^ ((block & 1) ? 1023 : 0);" in current
assert "int row = 1024+(block%64)*16+block/64;" in current
pairs = [i//2 ^ (1023 if i%2 else 0) for i in range(1024)]
assert sorted(pairs) == list(range(1024))
rows = [1024+(i%64)*16+i//64 for i in pairs]
assert sorted(rows) == list(range(1024,2048))
assert all(a+b == 3071 for a,b in zip(rows[::2],rows[1::2]))
for a,b in zip(rows[::2],rows[1::2]):
    for stride in (1,16,256):
        for j in range(stride):
            assert 3072*stride-1-(a*stride+j) == b*stride+stride-1-j
schedules = json.loads((root/"next-prefix/prefixes.json").read_bytes())
header = (src/"quartet_schedule.h").read_text()
qs = list(map(int,re.search(r"primes\[\] = \{(.*?)\}", current)[1].split(",")))
assert prod(qs) == control['product']
for record in schedules.values():
    begin = header.index(f'case {record["d"]}u:')
    code = header[begin:header.index(';',begin)]
    bits = int(''.join(re.findall(r"0x([0-9A-F]+)",code)),16)
    assert bits == int(record["exponent_head_1024"],16) >> (1024-413)
    assert record["L"]*(record["B"]//2+(1<<24)+1)**2 < prod(qs)
result = dict(source=digest(current), schedule=digest(header), field_control=control["source"],
              pairs=len(pairs)//2, proof_schedules=len(schedules))
if sys.argv[1:] == ["--record"]:
    with (root/"host-next.json").open("x") as out:
        json.dump(result,out,indent=2)
else:
    assert result == json.loads((root/"host-next.json").read_bytes())
print(result)
