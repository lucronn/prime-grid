"""Check the two full-size reference residues from the leading schedule."""
import json
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def check_seed():
    row = json.loads((HERE/"plans.json").read_bytes())["schedules"][0]
    fields = ("B","v2","odd_part","witness","first_reduction","prefix","modulus_bits",
              "main_squares","plain_suffix","before_bits","raw_bits","head_1024")
    data = " ".join(str(row[field]) for field in fields)+"\n"
    flags = shlex.split(subprocess.check_output(
        ["pkg-config","--cflags","--libs","gmpxx","libcrypto"],text=True))
    with tempfile.TemporaryDirectory() as folder:
        exe = Path(folder)/"seed"
        subprocess.run(["clang++","-std=c++20","-O2","-Wall","-Wextra",
                        "-Wno-deprecated-literal-operator",HERE/"seed.cpp","-o",exe,*flags],check=True)
        log = subprocess.check_output([exe],input=data,text=True,timeout=50)
    output = []
    for line in log.splitlines():
        i,bits,low,digest = line.split()
        if len(bytes.fromhex(digest))!=32:
            raise ValueError("digest length")
        output.append(dict(step=int(i),bits=int(bits),low64=low,sha256=digest))
    w = row["witness"]
    if [r["step"] for r in output]!=[26,27] or (
        int(output[0]["low64"],16)!=pow(w,row["prefix"]>>1,1<<64)):
        raise ValueError("unreduced prefix differs")
    return dict(rank=row["rank"],witness=w,width=(row["modulus_bits"]+7)//8,
                byteorder="big",residues=output)


if __name__=="__main__":
    if sys.argv[1:] not in ([],["--record"]):
        raise ValueError("usage: seed.py [--record]")
    result = check_seed()
    path = HERE/"seed.json"
    if sys.argv[1:]:
        with path.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    if result!=json.loads(path.read_bytes()):
        raise ValueError("recorded hashes differ")
    print(result)
