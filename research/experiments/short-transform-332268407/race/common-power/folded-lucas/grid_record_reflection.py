"""Find all bright pixel pairs whose product lift has the first factor past 41M."""
import json
from flint import ctx, fmpz

from grid_record_pixels import LAST, LIMIT, RECORD, SCREEN, WIDTH, cpu, multiplier, viewer_rows

Q = 41_000_017
ROOT = 5


def reflection(h):
    assert [q for q in range(SCREEN+1, Q+1) if fmpz(q).is_prime()] == [Q]
    c = int(h % Q)*(pow(2, RECORD, Q)-1)**2 % Q
    target = (1-pow(c, -1, Q)) % Q
    assert c == 35_796_378 and target == 18_965_739
    assert pow(target, Q//2, Q) == Q-1
    assert all(pow(ROOT, (Q-1)//int(d), Q) != 1 for d, _ in fmpz(Q-1).factor())
    return c, target


def histogram(target):
    """Multiply the two coordinates in opposite directions to traverse each orbit."""
    program = f"""
    const q={Q}, step={ROOT}, inverse={pow(ROOT,-1,Q)}, target={target};
    const W={WIDTH}, low={LIMIT}, frequencies=new Uint8Array(q);
    """ + """
    let total=0;
    for(let high=last;high>low;high-=W){
        const length=Math.min(W,high-low), row=primeProgression(high,length,1);
        for(let x=0;x<length;x++){
            if(row[x]){
                frequencies[(high-x)%q]++;
                total++;
            }
        }
    }
    let a=1,b=target,occupied=0,rank=0,hits=0,peak=0,example=[];
    for(let i=0; i<q-1; i++){
        const ac=frequencies[a],bc=frequencies[b];
        if(ac) occupied++;
        if(ac && bc) rank++;
        if(a<b){
            hits+=ac*bc;
            if(ac*bc>peak){
                peak=ac*bc;
                example=[a,b,ac,bc];
            }
        }
        a=a*step%q;
        b=b*inverse%q;
    }
    if(a!==1 || b!==target) throw Error("Incomplete cycle");
    process.stdout.write(JSON.stringify({total,zero:frequencies[0],occupied,rank,hits,peak,example}));
    """
    result = json.loads(viewer_rows(program))
    assert result["total"] == 28_188_513 and result["zero"] == 1
    assert result["rank"] % 2 == 0
    return result


def labels(residue):
    start = LIMIT+1+(residue-LIMIT-1) % Q
    return [n for n in range(start, LAST+1, Q) if fmpz(n).is_prime()]


def verify(c, target, result):
    a, b, ac, bc = result["example"]
    assert a*b % Q == target
    left, right = labels(a), labels(b)
    assert len(left) == ac and len(right) == bc and ac*bc == result["peak"]
    for n in left+right:
        assert (1+c*(n*n-1)) % Q
    for n in left:
        for m in right:
            assert (1+c*(n*m-1)) % Q == 0
    return left, right


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for the replay")
    ctx.threads = 1
    start = cpu()
    c, target = reflection(multiplier())
    result = histogram(target)
    assert (result["occupied"], result["rank"], result["hits"], result["peak"]) == (
        22_017_462, 11_821_802, 9_687_126, 16)
    print(result)
    print("Cross every left label with every right label", verify(c, target, result))
    print("CPU seconds including viewer", round(cpu()-start, 3))
