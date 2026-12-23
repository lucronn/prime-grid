from pathlib import Path
import json
import sys
from tempfile import TemporaryDirectory
from subprocess import run

def trial(source, rows, lower, upper):
    data = [f"{source['p']} {source['suffix_plus']} {lower} {upper}"]
    for row in rows:
        data.append(" ".join(map(str, row['initial'])))
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "batch"
        run(["c++", "-std=c++17", "-O3", str(Path(__file__).with_name("batch.cpp")),
             "-o", str(exe)], check=True)
        result = run([str(exe)], text=True, input="\n".join(data)+"\n",
                     check=True, capture_output=True)
    tested, *factors = map(int, result.stdout.split())
    assert len(factors) == len(rows)
    return tested, factors


def apply(matrix, x, modulus):
    return tuple(sum(a*b for a, b in zip(row, x)) % modulus for row in matrix)


def product(matrix, right, modulus):
    columns = tuple(zip(*right))
    return tuple(apply(columns, row, modulus) for row in matrix)


def state(prefix, suffix, modulus):
    # Independent powering of the original four-by-four matrix.
    v = 1, 1, 1, 1
    for letter in prefix:
        a, b, c, d = v
        s = 1 if letter == "+" else -1
        v = a+2*s*d, a-2*s*d, b, c
    power = ((1, 0, 0, 2), (1, 0, 0, -2), (0, 1, 0, 0), (0, 0, 1, 0))
    while suffix:
        if suffix & 1:
            v = apply(power, v, modulus)
        power = product(power, power, modulus)
        suffix >>= 1
    return v


def relative(v, modulus):
    a, b, c, d = v
    half = pow(2, -1, modulus)
    return ((a-b)*half % modulus, d, c, ((a+b)*half-c)*half % modulus)


def norm(v):
    C, d, c, D = v
    return C*C+2*d*d+2*(c+D)**2+2*D*D, 2*C*d+c*c+2*D*D+4*c*D


def mul(v, w):
    # Multiplication in Z[t,lambda], t^2=2 and lambda^2=-2-t.
    a, b, c, d = v
    x, y, z, u = w
    p, q = c*z+2*d*u, c*u+d*z
    return (a*x+2*b*y-2*p-2*q, a*y+b*x-p-2*q,
            a*z+2*b*u+c*x+2*d*y, a*u+b*z+c*y+d*x)


def conjugate(v):
    return v[0], v[1], -v[2], -v[3]


def flip_multiplier(q, T, root):
    from math import isqrt

    # Positive generator a+t*b of the chosen ideal above q in Z[t].
    for d in range(isqrt(q)+1):
        a2 = q+2*d*d
        a = isqrt(a2)
        if a*a == a2:
            b = d if (a+T*d) % q == 0 else -d
            assert (a+T*b) % q == 0
            break
    else:
        raise ArithmeticError("no balanced generator")
    first = {}
    for C in range(isqrt(a)+1):
        dmax = isqrt((a-C*C)//2)
        for d in range(-dmax, dmax+1):
            first[C*C+2*d*d, 2*C*d] = C, d

    # Solve the remaining binary norm and choose the branch of the root.
    for E in range(isqrt(a//2)+1):
        bound = isqrt(a//2-E*E)
        for D in range(-bound, bound+1):
            c = E-D
            key = (a-2*(E*E+D*D), b-c*c-2*D*D-4*c*D)
            if key not in first:
                continue
            C, d = first[key]
            delta = (C, d, c, D)
            if (C+T*d+root*(c+T*D)) % q:
                delta = conjugate(delta)
            assert norm(delta) == (a, b)
            assert (delta[0]+T*delta[1]+root*(delta[2]+T*delta[3])) % q == 0
            other = conjugate(delta)
            return delta, mul(mul(other, other), (a, -b, 0, 0))
    raise ArithmeticError("no generator above q")


def witness(source, row, q):
    from math import isqrt

    assert q % 16 in (1, 7)
    assert all(q % d for d in range(3, isqrt(q)+1, 2))
    q2 = q*q
    h = source["h"]
    word = state(row["prefix"], source["suffix_plus"], q2)
    alpha = relative(word, q2)
    U, x = norm(alpha)
    assert (U-pow(2, h+2, q2)) % q2 == 0
    n = (pow(2, source["p"], q2)-x*x) % q2
    assert n and n % q == 0
    T = -x*pow(pow(2, h+1, q), -1, q) % q
    C, d, c, D = alpha
    root = -(C+T*d)*pow(c+T*D, -1, q) % q
    assert (root*root+2+T) % q == 0
    k = -2*root*pow(n//q, -1, q) % q
    assert k and (root+k*(n//q)) % q == -root % q

    delta, multiplier = flip_multiplier(q, T, root)
    assert norm(multiplier) == (q2, 0)
    numerator = mul(alpha, multiplier)
    assert all(a % q == 0 for a in numerator)
    alternative = tuple(a//q % q for a in numerator)
    C, d, c, D = alternative
    root2 = -(C+T*d)*pow(c+T*D, -1, q) % q
    assert root2 == -root % q
    assert all((a-b) % q == 0 for a, b in zip(norm(alpha), norm(alternative)))
    return dict(factor=q, trace_mod_q=x % q, root_mod_q=root,
                flip_coefficient=k, delta=delta, multiplier=multiplier)


def main():
    import hashlib

    path = Path(__file__).resolve()
    pool = path.parents[1]/"pal-unique"/"pell.json"
    source = json.loads(pool.read_text())
    rows = source["selected"]
    limit = 1 << 27
    tested, factors = trial(source, rows, source["trial_limit"], limit)
    removed = []
    retained = []
    for i, (row, q) in enumerate(zip(rows, factors), 1):
        if q:
            removed.append(dict(row=i, prefix=row["prefix"], **witness(source, row, q)))
        else:
            retained.append(i)
    report = dict(source_sha256=hashlib.sha256(pool.read_bytes()).hexdigest(),
                  p=source["p"], suffix=source["suffix_plus"],
                  previous=source["trial_limit"], limit=limit, tested=tested,
                  rejected=removed, remaining=retained)
    output = path.with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with output.open("x") as handle:
            json.dump(report, handle, indent=2)
            handle.write("\n")
    assert json.loads(output.read_text()) == json.loads(json.dumps(report))
    print("eligible primes", tested, "rejected", len(removed), "remaining", len(retained))
    print([(item["row"], item["factor"]) for item in removed])


if __name__ == "__main__":
    main()
