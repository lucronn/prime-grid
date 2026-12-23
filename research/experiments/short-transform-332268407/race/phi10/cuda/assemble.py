"""Build the fused four-channel transform from the measured quartet implementation."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RACE = ROOT.parent
PROJECT = Path.home()/"Projects/eff-prime-search"
PLAN = json.loads((ROOT/"plans.json").read_bytes())["schedules"][0]
PACKED = json.loads((ROOT/"packed.json").read_bytes())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def changed(text, old, new):
    require(text.count(old)==1, "source changed at "+old[:48])
    return text.replace(old,new)


def cut(text,start,end):
    begin = text.index(start)
    return text[begin:text.index(end,begin)]


def series(name,values):
    return "constexpr U "+name+"[] = {"+",".join(map(str,values))+"};\n"


def arithmetic():
    require(PLAN["rank"]==0 and PLAN["B"]==79200457<<53 and PLAN["witness"]==11,
            "wrong prefix")
    require(PACKED["m"]==1<<20 and PACKED["targets"][0]["radix"]==PLAN["B"] and
            2*PACKED["targets"][0]["max_abs_coefficient"] < PACKED["Q"],"CRT range")
    moduli,fifths,roots = zip(*PACKED["fields"],strict=True)
    driver = (PROJECT/"quartet_bench.cu").read_text()
    original = (PROJECT/"quartet_lazy.cuh").read_text()
    compressed = (RACE/"quartets/normalized/deep/compressed.cuh").read_text()
    common = cut(driver,"namespace transform {","constexpr U primes[]")
    common += "constexpr int degree = size/4;\nconstexpr int length = degree/2;\n"
    common += series("primes",moduli)+series("fifths",fifths)+series("roots",roots)
    common += cut(driver,"U power(","// W[j]")
    pack = cut(driver,"void pack(","struct Field {")
    pack = changed(pack,"old(w,w+size)","old(w,w+length)")
    pack = changed(pack,"{1024,16384,262144}","{256,4096,65536}")
    pack = changed(pack,"width <= 8","width <= 8 && width*base < length")
    common += pack+cut(driver,"template<int Stride, int Width>","template<int From, int To, int Width>")
    common += cut(original,"struct Shoup {","template<class Field>\nvoid prepare(")
    common += compressed+"\n"
    ntt = cut(original,"template<class Field>\nvoid prepare(","template<class Field, bool Inverse>")
    ntt = changed(ntt,"std::vector<U> w(size)","std::vector<U> w(length)")
    ntt = changed(ntt,"Base >= 1024","Base >= 256")
    ntt = changed(ntt,"c*(size/2)/2^32 = c/2048","c*(degree/2)/2^32 = c/8192")
    ntt = changed(ntt,"*262144","*65536")
    return common+ntt+(HERE/"mix.cuh").read_text()+"\n}\n"+(HERE/"stages.cuh").read_text()


def schedule():
    prefix = bin(int(PLAN["head_1024"],16))[2:]
    require(len(prefix)==1024 and int(prefix[:28],2)==PLAN["prefix"]==148562114
            and prefix[413]=="1",
            "wrong leading exponent")
    # One extra bit after the prefix at step 27 supplies a dense GMP check.
    parts = [int(prefix[i:i+64],2) for i in range(29,29+64*6,64)]
    text = "constexpr unsigned head = "+str(int(prefix[:29],2))+"u;\n"
    text += "constexpr uint64_t blocks[] = {"+", ".join(hex(x)+"ULL" for x in parts)+"};\n"
    return text


def gpu_source():
    base = (PROJECT/"quartet_bench.cu").read_text()
    kernels = cut(base,"void check(cudaError_t","U power(")
    kernels += cut(base,"template<int From, int To, int Width>","__constant__ U moduli")
    return changed((HERE/"bench.cu").read_text(),"// CUDA_HELPERS",kernels)


def bundle():
    names = ["packed_carry.cuh","validate.cpp","remote.py"]
    files = {name:(HERE/name).read_text() for name in names}
    files.update({"arithmetic.cuh":arithmetic(),"schedule.h":schedule(),"bench.cu":gpu_source()})
    return files


def hashes(files):
    return {name:sha256(body.encode()).hexdigest() for name,body in files.items()}


def cpu_check():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root/"arithmetic.cuh").write_text(arithmetic())
        exe = root/"control"
        subprocess.run(["clang++","-std=c++17","-O3","-Wall","-Wextra","-Werror",
                        "-Wno-pass-failed","-I",root,HERE/"check.cpp","-o",exe],check=True)
        log = subprocess.check_output([exe],text=True,timeout=50)
    expected = [f"PASS {q} {4*PACKED['m']}" for q,z,r in PACKED["fields"]]
    require(log.splitlines()==expected, "incomplete transform check")
    return log


def checked():
    files = bundle()
    record = json.loads((HERE/"controls.json").read_bytes())
    carry = json.loads((HERE/"check_carry.json").read_bytes())
    require(record["sources"]==hashes(files) and carry["compared_words"]==442368 and
            carry["header_sha256"]==record["sources"]["packed_carry.cuh"],"preflight required")
    return files


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"],["--math"]),"usage: assemble.py [--record | --math]")
    log = cpu_check()
    print(log,end="")
    if "--math" not in sys.argv:
        doc = dict(sources=hashes(bundle()),test=sha256((HERE/"check.cpp").read_bytes()).hexdigest(),log=log)
        path = HERE/"controls.json"
        if "--record" in sys.argv:
            with path.open("x") as f:
                json.dump(doc,f,indent=2)
                f.write("\n")
        require(doc==json.loads(path.read_bytes()),"changed controller")
