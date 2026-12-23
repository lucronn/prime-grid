"""Audit the two prize-sized Fermat cofactor tests in Gostin's table.

Run python3 -B audit.py offline or add --sources to recheck the two pages.
F = 2^(2^n)+1 = P*C. Published canonical residues are R = 3^((F-1)/2)
mod F, A = R^2 mod F, B = 3^(P-1) mod F, and D = (A-B) mod C.
If C is prime, F-1 = P(C-1)+(P-1) forces A = B mod C, so D = 0.
The audit uses archived residues, without rerunning the original powers.
"""
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import subprocess
import sys
from urllib.request import urlopen

sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from cofactor_screen import WORD, decimal_digits, require

BASE = "http://www.prothsearch.com/"
PDF = BASE + "Fermat_Cofactors_MF_4.pdf"
FACTORS = BASE + "fermat.html"
HASHES = {
    PDF: "1ecaaf79dc70e9fb01364e8a0316293bec672685b880f00bdcb0fc2961747bd0",
    FACTORS: "6b67e6261fa0754fa5970c19f0ff322c89e961db522c2e4bde8d1f23b1d63ef6",
}
# Exact text after collapsing pdftotext -layout whitespace. The second F29
# test gives only the low 64 bits of R, followed by all three A, B, D words.
ROWS = (
    "F29 1 A+ Ernst Mayer ewmayer 5/13/2022 Mlucas v21 proto 5 "
    "BECE1E5FFBE5EC12 17796269382 21246329964 9BD416DB3918C152 32748692453 58920206666 "
    "30AFC6010F62884B 7473784009 6544795868 AB3DBCEFFE907786 13349243207 41564307636 MF 605834",
    '"mathwiz" mathwiz 11/1/2023 mprime+cofact 30.14+0.8 5 BECE1E5FFBE5EC12 '
    "9BD416DB3918C152 32748692453 58920206666 30AFC6010F62884B 7473784009 6544795868 "
    "AB3DBCEFFE907786 13349243207 41564307636 MF 642130",
    "F30 2 B+ Ernst Mayer ewmayer 5/13/2022 Mlucas v21 proto 5 "
    "A70C2A3DB98D6D9D 26425548225 59810773698 1D7AA56A5428333C 30698378043 40327643421 "
    "6F856680482D3F4E 9072042323 48656226334 EDFCE7FC50271D44 9723857098 34401987830 MF 605834",
)
DIVISORS = {29: [2405286912458753], 30: [640126220763137, 1095981164658689]}
WORDS = (WORD, 2**35 - 1, 2**36 - 1)


def fetch(url):
    with urlopen(url, timeout=12) as response:
        data = response.read(500_000)
    require(sha256(data).hexdigest() == HASHES[url], "source changed " + url)
    return data


def verify_sources():
    text = subprocess.check_output(["pdftotext", "-layout", "-", "-"], input=fetch(PDF)).decode()
    lines = [" ".join(line.split()) for line in text.splitlines()]
    require(all(lines.count(row) == 1 for row in ROWS), "archive rows differ")
    page = fetch(FACTORS)
    require(all(str(q).encode() in page for qs in DIVISORS.values() for q in qs),
            "factor list differs")


def centered_crt(words):
    modulus = prod(WORDS)
    total = 0
    for w, x in zip(WORDS, words, strict=True):
        other = modulus // w
        total += other * (x * pow(other, -1, w) % w)
    return (total + modulus//2) % modulus - modulus//2


def check(n, factors, columns):
    R, A, B, D = columns
    for triple in columns:
        require(all(0 <= x < w for x, w in zip(triple, WORDS, strict=True)), "bad word")
    P = prod(factors)
    exponent = 1 << n

    def cofactor_mod(m):
        c, rem = divmod((pow(2, exponent, P*m) + 1) % (P*m), P)
        require(rem == 0, "factor product does not divide F")
        return c

    # A-B-D = t*C. Because 0 <= A,B < P*C and 0 <= D < C,
    # -P <= t < P. The three projections determine at most one such t.
    cs = [cofactor_mod(w) for w in WORDS]
    t = centered_crt([(a-b-d)*pow(c, -1, w) % w for a,b,d,c,w in zip(A,B,D,cs,WORDS)])
    require(prod(WORDS) > 2*P and -P <= t < P, "inconsistent CRT quotient")
    require(all((a-b-t*c) % w == d for a,b,d,c,w in zip(A,B,D,cs,WORDS)), "bad correction")

    # Independently predict A under C prime using only B and small powers
    # mod P. The unknown multiple of C in A-B then lies strictly inside (-P,P).
    period = lcm(*(f-1 for f in factors))
    require(pow(3, period, P) == 1, "invalid period for base 3")
    rp = pow(3, pow(2, exponent-1, period), P)
    ap = pow(3, pow(2, exponent, period), P)
    bp = pow(3, P-1, P)
    require(ap == rp*rp % P, "incorrect exponent reduction")
    cp = cofactor_mod(P)
    k = (ap-bp)*pow(cp, -1, P) % P
    predictions = []
    for j in ([k, k-P] if k else [0]):
        guess = [(b+j*c) % w for b,c,w in zip(B,cs,WORDS)]
        predictions.append(dict(lift=j, A=guess, matches=guess == A))
    return dict(n=n, factors=factors, P=P, R=R, A=A, B=B, D=D, C_words=cs, t=t,
                mod_P=dict(C=cp, R=rp, A=ap, B=bp, inferred_D=(ap-bp-t*cp) % P),
                prime_predictions=predictions, passes=any(x["matches"] for x in predictions))


def control(n, p, witness):
    F = 2**(1 << n) + 1
    C = F // p
    if witness:
        # Pocklington with one prime factor larger than sqrt(C).
        r = witness
        require(all(r % d for d in range(2, isqrt(r)+1)) and (C-1) % r == 0 and r*r > C
                and pow(3, C-1, C) == 1 and gcd(pow(3, (C-1)//r, C)-1, C) == 1, "bad proof")
    else:
        factor = 7455602825647884208337395736200454918783366342657
        require(1 < factor < C and C % factor == 0, "bad factor")
    R = pow(3, (F-1)//2, F)
    A, B = R*R % F, pow(3, p-1, F)
    D = (A-B) % C
    result = check(n, [p], [[x % w for w in WORDS] for x in (R,A,B,D)])
    require(result["passes"] == bool(witness) and result["t"] == (A-B)//C
            and result["mod_P"]["inferred_D"] == D % p, "control mismatch")
    return dict(n=n, P=p, passes=result["passes"], t=result["t"])


def evaluate():
    controls = [control(5, 641, 17449), control(7, 59649589127497217, 733803839347),
                control(9, 2424833, None)]
    require(controls[0]["t"] > 0 > controls[1]["t"], "missing a signed lift")
    cases = []
    for row in (ROWS[0], ROWS[2]):
        n = int(row.split()[0][1:])
        words = row.split(" proto 5 ")[1].split(" MF ")[0].split()
        if n == 29:
            repeated = ROWS[1].split(" 5 ")[1].split(" MF ")[0].split()
            require(repeated == words[:1]+words[3:], "F29 independent check differs")
        nums = [int(x, 16 if i%3 == 0 else 10) for i,x in enumerate(words)]
        result = check(n, DIVISORS[n], [nums[i:i+3] for i in range(0,len(nums),3)])
        # The log10(1+2^(-2^n)) correction is below the boundary tolerance.
        result["digits"] = decimal_digits(1 << n, result["P"])
        require(result["digits"] >= 100_000_000 and all(result["D"]) and not result["passes"],
                "review archived cofactor")
        for pred in result["prime_predictions"]:
            require(all(x != y for x,y in zip(pred["A"], result["A"], strict=True)),
                    "review matching projection")
        cases.append(result)
    return dict(source_sha256=HASHES, moduli=list(WORDS), controls=controls, cases=cases)


if __name__ == "__main__":
    require(sys.argv[1:] in ([], ["--sources"], ["--record"]), "invalid option")
    if sys.argv[1:]:
        verify_sources()
    report = evaluate()
    path = Path(__file__).with_name("audit.json")
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
    require(report == json.loads(path.read_bytes()), "saved report differs")
    for row in report["cases"]:
        words = [f'{p["A"][0]:016X}' for p in row["prime_predictions"]]
        print(row["n"], row["digits"], row["t"], f'{row["A"][0]:016X}', words)
