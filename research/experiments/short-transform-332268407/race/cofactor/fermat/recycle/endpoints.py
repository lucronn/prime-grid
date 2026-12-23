"""Read one terminal residue per public Fermat proof, using HTTP ranges on F29."""
from hashlib import md5, sha256
import json
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
SITE = "https://64ordle.au/fermat/"
CHECKS = {12: "ca149f8a47442b0e06861746d4045364", 14: "093bb8f69a52b108cdde8c4a76ef643a",
          16: "fa830f3839d64025e1f859d083d29fb8"}
BIG_HEADER = b"PRP PROOF\nVERSION=2\nHASHSIZE=64\nPOWER=6x2\nNUMBER=(F29)/2405286912458753\n"
WIDTH = 1 << 26
OFFSET = len(BIG_HEADER) + 7*WIDTH
FACTOR = 2_405_286_912_458_753


def check(value, reason):
    if not value:
        raise ValueError(reason)


def path(n):
    return HERE / ("F29.endpoint" if n==29 else f"F{n}.proof")


def get(n, byte_range=None):
    headers = {"Accept-Encoding": "identity"}
    size = 60_000
    if byte_range:
        start, size = byte_range
        headers["Range"] = f"bytes={start}-{start+size-1}"
    request = Request(f"{SITE}F{n}.proof", headers=headers)
    with urlopen(request,timeout=35) as response:
        if byte_range:
            expected = f"bytes {start}-{start+size-1}/{len(BIG_HEADER)+14*WIDTH}"
            check(response.status==206 and response.headers.get("Content-Range")==expected,
                  "wrong proof range")
        else:
            check(response.status==200, "failed to read proof")
        raw = response.read(size+1)
        check(len(raw)==size if byte_range else len(raw)<=size, "incorrect proof length")
    return raw


def verify_big(raw):
    known = json.loads((HERE.parent/"audit.json").read_bytes())["cases"][0]
    check(known["n"]==29 and known["P"]==FACTOR and len(raw)==WIDTH, "unexpected F29 record")
    check(sha256(raw[:256]).hexdigest()==
          "443be113614bd349647891ce206030c9d5ee4c7a0681a5c84436ed61a0f2eec9", "res2048 changed")
    moduli = (1 << 64, (1 << 35)-1, (1 << 36)-1, FACTOR)
    values = [0] * len(moduli)
    # Descending blocks keep the working integers much smaller than the proof.
    step = 65536
    scales = [pow(2,step*8,q) for q in moduli]
    for end in range(WIDTH,0,-step):
        v = int.from_bytes(raw[end-step:end],"little")
        values = [(z*s + v%q)%q for z,s,q in zip(values,scales,moduli,strict=True)]
    check(values[:3]==known["A"], "Suyama projections differ")
    check(pow(3,pow(2,1<<29,FACTOR-1),FACTOR)==values[3], "factor projection")
    return dict(width=WIDTH, offset=OFFSET, projections=values[:3], factor_residue=values[3],
                sha256=sha256(raw).hexdigest())


def small(n, raw):
    check(md5(raw).hexdigest()==CHECKS[n], "different public proof file")
    match = re.match(rb"PRP PROOF\nVERSION=2\nHASHSIZE=64\nPOWER=(\d+)\nNUMBER=([^\n]+)\n",raw)
    check(match is not None and f"F{n}".encode() in match[2], "wrong proof identity")
    width = 1 << (n-3)
    check(len(raw)==match.end()+(int(match[1])+1)*width, "wrong proof size")
    value = int.from_bytes(raw[match.end():match.end()+width],"little")
    check(0<value<1<<(1<<n), "noncanonical residue")
    return value, dict(offset=match.end(), width=width, number=match[2].decode(),
                       low=f"{value%(1<<64):016X}", sha256=sha256(raw).hexdigest())


def fetch(n):
    if path(n).exists():
        raw = path(n).read_bytes()
    elif n==29:
        check(get(n,(0,len(BIG_HEADER)))==BIG_HEADER,"F29 proof changed")
        raw = get(n,(OFFSET,WIDTH))
    else:
        raw = get(n)
    info = verify_big(raw) if n==29 else small(n,raw)[1]
    if not path(n).exists():
        with NamedTemporaryFile(dir=HERE, delete=False) as out:
            out.write(raw)
        Path(out.name).replace(path(n))
    return info


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--small"],["--record"]), "use --small or --record to retrieve")
    if not sys.argv[1:]:
        check(all(path(i).exists() for i in (*CHECKS,29)), "missing local endpoint")
    results = {}
    for index in CHECKS if sys.argv[1:]==["--small"] else (*CHECKS,29):
        results[str(index)] = fetch(index)
        print(index,results[str(index)],flush=True)
    output = HERE/"endpoints.json"
    if sys.argv[1:]==["--record"]:
        with output.open("x") as f:
            json.dump(results,f,indent=2)
            f.write("\n")
    if sys.argv[1:]!=["--small"]:
        check(json.loads(output.read_bytes())==results,"archive replay changed")
