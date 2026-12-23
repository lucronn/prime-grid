"""Run the character-only search on compact inputs and independently verify divisors."""
import json
from math import prod
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import monotonic

from flint import arb, ctx, fmpz

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"full-order"))
from control import P, D, OTHER, check, signed_coordinates
from ideals import chain, evaluate, UNIT
from replay import replay


def character_data(d, gates, p):
    # The generation code evaluates just the residue of X needed for the
    # observations. The recognizer receives neither the circuit nor d or p.
    primes = [q for q in range(3,512,2) if fmpz(q).is_prime()]
    modulus = 8*prod(primes)
    trace, _ = signed_coordinates(p,d,gates,modulus)
    n = (pow(2,d+2,modulus)-trace*trace)%modulus
    return fingerprint(n,primes)


def fingerprint(n,primes):
    symbols = []
    for q in primes:
        residue = int(n%q)
        if not residue:
            continue
        bit = pow(residue,(q-1)//2,q)
        check(bit in (1,q-1), "Euler criterion")
        symbols.append((q,1 if bit == 1 else -1))
        if len(symbols) == 64:
            break
    check(len(symbols) == 64, "insufficient observations")
    return symbols


def query(binary,symbols):
    payload = "".join(f"{q} {s}\n" for q,s in symbols)
    started = monotonic()
    result = run([binary],input=payload,text=True,capture_output=True,check=True)
    elapsed = monotonic()-started
    rows = result.stdout.splitlines()
    windows, slots = map(int,rows[0].split())
    matches = list(map(int,rows[1:]))
    print(f"{slots} slots in {elapsed:.3f}s, matches {matches}")
    for p in matches:
        for q,sign in symbols:
            check(fmpz(p).jacobi(q) == sign,"character mismatch")
    return dict(windows=windows, slots=slots, matches=matches, symbols=symbols)


def positive(binary,p,d):
    check(p%16 == 7 and fmpz(p).is_prime(),"test discriminant")
    ideals,gates = chain(p,d)
    check(ideals[d] == UNIT,"generator missing")
    record = query(binary,character_data(d,gates,p))
    check(record["matches"] == [p],"kernel recovery")
    found = record["matches"][0]
    trace,v = replay(p,d,8*found**2)
    n = (pow(2,d+2,found**2)-trace*trace)%found**2
    check(n%found == 0 and n != 0 and v%found, "independent divisor test")
    (x,y),_ = evaluate(p,gates,arb)[d]
    digits = (p*y*y).log()/arb(10).log()
    count = int(digits.floor().unique_fmpz())+1
    check(count > 20,"divisor must be proper")
    record.update(d=d, digits=count, first_power=True)
    return record


def checks(binary):
    ctx.prec = 4096
    control = positive(binary,P,D)
    examples = []
    for base,d in ((1729,68229),(77773,5520261),(923456,273765613),
                   (1987345,1524696683)):
        start = base**3
        p = next(k for k in range(start+(7-start)%16,start+1024,16)
                 if fmpz(k).is_prime())
        row = positive(binary,p,d)
        row.update(base=base, displacement=p-start)
        examples.append(row)
    # If outside the search range there can be no inference from a miss.
    primes = [q for q in range(3,512,2) if fmpz(q).is_prime()]
    outside = query(binary,fingerprint(OTHER,primes))
    check(not outside["matches"], "unexpected negative-control match")
    return dict(control=control, additional=examples, negative_control=outside)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        binary = Path(folder)/"recognize"
        run(["clang++","-O3","-Wall","-Wextra","-std=c++17",
             str(HERE/"recognize.cpp"),"-o",binary],check=True)
        results = checks(binary)
    path = HERE/"result.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as output:
            json.dump(results,output,indent=2)
            output.write("\n")
    check(json.loads(path.read_bytes()) == json.loads(json.dumps(results)),"changed results")
    print([row["digits"] for row in [results["control"]]+results["additional"]])
