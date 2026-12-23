"""Replay raw-mask pruning and check compressed recovery by independent trial division."""
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pool import check, primes
from tower import nmod_poly, ONE, next_layer, transform

SOURCE = HERE/"mask.cpp"
BOUND = 1<<16
M = 332_192_808


def generate(exe, m, width, bound):
    command = [str(exe),str(m),str(width),str(bound)]
    run = subprocess.run(command,check=True,capture_output=True)
    length = (1<<width)//8
    check(len(run.stdout)==2*length and sys.byteorder=="little","mask format")
    return run.stdout[:length],run.stdout[length:],int(run.stderr)


def bit(bits, j):
    return (bits[j//8] >> (j%8)) & 1


def crosscheck_stratum(possible, rough, phase, stride):
    # Solve directly for the index in j=phase+stride*k using positive
    # modular powers, independently of the C++ lifting procedure.
    size = 8*len(possible)//stride
    always = bytearray([1])*size
    allowed = bytearray([1])*size
    for p in primes(BOUND):
        if p==2:
            continue
        p2 = p*p
        coef = pow(2,M,p2)
        root = -(1+(2*phase+1)*coef)*pow(2*stride*coef,-1,p2)%p2
        if root%p >= size:
            continue
        saved = allowed[root::p2]
        for row in (always,allowed):
            row[root%p::p] = bytes(1+(size-1-root%p)//p)
        allowed[root::p2] = saved
    for row, bits in ((always,rough),(allowed,possible)):
        check(row==bytes(bit(bits,phase+stride*i) for i in range(size)),"wrong stratum")
    return size


def summary(bits):
    total = int.from_bytes(bits,"little").bit_count()
    # The four classes correspond to j mod 4, with two bits per byte.
    counts = [sum(bits.translate(bytes((b & (17<<i)).bit_count() for b in range(256))))
              for i in range(4)]
    check(sum(counts)==total,"wrong residue counts")
    return dict(kept=total, by_class=counts, sha256=sha256(bits).hexdigest())


def production(exe):
    possible, rough, unproved = generate(exe,M,27,BOUND)
    check(unproved==0,"additional N/q square checks needed for replay")
    tested = sum(crosscheck_stratum(possible,rough,phase,2048)
                 for phase in (0,1,2,3,777,2047))
    check(int.from_bytes(rough,"little") & ~int.from_bytes(possible,"little")==0,
          "missing rough numbers")
    return dict(m=M, width=27, bound=BOUND, possible=summary(possible),
                rough=summary(rough), unproved=unproved, checked_positions=tested)


def controls(exe):
    # Use a single independently generated transformed series on small rows.
    series = transform(19)
    rows = []
    for m in (10, 11, 12):
        width = min(m-4, 18-m)
        size = 1<<width
        possible, rough, unproved = generate(exe,m,width,251)
        stop = 2*size
        truth = []
        for j in range(size):
            n = 1+((2*j+1)<<m)
            check(isqrt(n)**2!=n,"square in controls")
            count = sum(n%d==0 for d in range(1,isqrt(n)+1,2))
            if count%2:
                truth.append(2*j+1)
                check(bit(possible,j), "lost a true raw hit")
            if count==1:
                check(bit(rough,j),"removed prime")
        # V=t/Q+tQ with Q the inverse of Delta. For the small self-check,
        # recover Q below stop by running the short tower.
        v = ONE
        for i in range(1, stop.bit_length()):
            v = next_layer(v,(1<<(i+1))-2,stop+1)
        q = nmod_poly([],2)
        for u in range(1,stop,8):
            q[u] = v[u+1]
        mod = ONE.left_shift(stop)
        correction = nmod_poly([],2)
        hits = []
        queried = 0
        for j in range(size):
            if not bit(possible,j):
                continue
            u = 2*j+1
            queried += 1
            if series[u<<m] != correction[u]:
                hits.append(u)
                correction += q.pow_mod(u,mod)
        check(hits==truth,"pruned triangular inversion")
        rows.append(dict(m=m,count=size,queried=queried,raw=len(truth),
                         unproved=unproved, known_composite_hits=sum(not bit(rough,u//2) for u in truth)))
    return rows


if __name__=="__main__":
    check(sys.argv[1:] in ([],["--record"]),"use --record or no arguments")
    with TemporaryDirectory(dir=HERE) as work:
        exe = Path(work)/"mask"
        subprocess.run(["clang++","-O3","-std=c++17","-Wall","-Wextra",str(SOURCE),"-o",str(exe)],
                       check=True)
        result = dict(source=sha256(SOURCE.read_bytes()).hexdigest(),controls=controls(exe),
                      full=production(exe))
    report = HERE/"result.json"
    if sys.argv[1:]:
        with report.open("x") as f:
            json.dump(result,f,indent=2)
            f.write("\n")
    check(json.loads(report.read_bytes())==result, "changed results")
    print(result)
