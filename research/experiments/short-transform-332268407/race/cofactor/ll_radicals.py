"""Check the three unresolved Lucas–Lehmer cofactor classes using small controls.

For M = fC = 2^p-1 and C prime let t = 2^((p+1)/2) mod C, u²=3 in
F_(C²), beta = (1+u)/t and alpha = beta² = 2+u. For s = (3/C),
beta^C = s beta^s. Thus tau = beta^((C-s)/2) satisfies tau²=s, and
alpha^(2^(p-2)) = tau^f beta^j, j=(fs+1)/2. Adding its inverse gives L.

When C≡23 mod 24, j=2n+1, L=tau*t*u*U_n(1,3). When C≡17, j=-(2n+1)
and tau^f=-tau, giving L=tau*t*U_n(1,5). When C≡7, j=-2n and tau^f=tau,
giving L=-2*tau*u*U_n(0,1). Here n=f//4 and U_{n+2}=4 U_{n+1}-U_n.
L=0 would force ord(alpha)=2^p, impossible since ord(alpha) divides C-s
and f>1. Each radical is therefore recoverable up to sign from a full L mod C.

Run with python3 -B ll_radicals.py. Only the small controls run LL or PRP.
"""

from collections import Counter
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(Path.home() / "Projects/eff-prime-search"))
from cofactor_screen import WORD, cached_csv, get_factors, lift_word, require, traces


NORM_FACTOR = 24**2
# The root R is Y/3^e mod C, where Y=3^(2^(p-2)) mod M. The two signs
# below refer to R, so they work independently of any choice of u.
CLASSES = {
    7: dict(f_mod_24=1, s=-1, D=-3, initial=[0, 1], scale="2",
            j="-2n", n="(f-1)/4", e="(f-1)/4", root="3^((C+1)/4)"),
    17: dict(f_mod_24=23, s=-1, D=-1, initial=[1, 5], scale="t",
             j="-(2n+1)", n="(f-3)/4", e="(f+1)/4", root="-(3^((C-1)/4))"),
    23: dict(f_mod_24=17, s=1, D=3, initial=[1, 3], scale="t",
             j="2n+1", n="(f-1)/4", e="(f-1)/4", root="3^((C+1)/4)"),
}


def indices(f, c24):
    rule = CLASSES[c24]
    require(f % 24 == rule["f_mod_24"], "inconsistent factor class")
    j = (f * rule["s"] + 1) // 2
    n = f // 4
    e = (f + 1) // 4
    require(j == {7: -2*n, 17: -2*n-1, 23: 2*n+1}[c24], "incorrect signed index")
    require(4*e == (f+1 if c24 == 17 else f-1), "incorrect checkpoint exponent")
    return j, n, e


def signed_root(c, t, root):
    """Evaluate tau=x+y*u in the quadratic algebra u²=3 on small controls."""
    c24 = c % 24
    s = CLASSES[c24]["s"]
    inv = pow(t, -1, c)
    x, y = 1, 0
    for bit in bin((c-s)//2)[2:]:
        x, y = (x*x + 3*y*y) % c, 2*x*y % c
        if bit == "1":
            x, y = (x + 3*y)*inv % c, (x + y)*inv % c
    require((x*x + 3*y*y - s) % c == 0 and x*y % c == 0, "tau^2 differs from s")
    if c24 == 7:
        require(x == 0, "tau should be a multiple of u")
        return -3*y % c  # -tau*u
    if c24 == 17:
        require(y == 0, "tau should belong to the base field")
        return x  # tau
    return (x + y*root)*root % c  # tau*u at u=R


def check_control(p, c):
    m = (1 << p) - 1
    f = m // c
    c24 = c % 24
    rule = CLASSES[c24]
    j, n, e = indices(f, c24)
    t = pow(2, (p+1)//2, c)
    require(t*t % c == 2, "bad square root of two")
    # Direct whole-number endpoints, then independent small-cofactor arithmetic.
    ll = 4
    for _ in range(p-2):
        ll = (ll*ll - 2) % m
    y = pow(3, 1 << (p-2), m)
    root = y * pow(3, -e, c) % c
    # For C=17 mod 24, 3 is a nonresidue and f=3 mod 4. The odd power
    # (3^((C-1)/4))^f selects the negative of this square root of -1.
    expected = -pow(3, (c-1)//4, c) if c24 == 17 else pow(3, (c+1)//4, c)
    require(root == expected % c and (root*root-rule["D"]) % c == 0, "bad checkpoint root")

    # V_0=2, V_1=4. Express U_n in the integer trace basis, reducing
    # the denominators only after obtaining V_n and V_{n+1}.
    a, b = rule["initial"]
    v, w = traces(n, c)
    u = (3*a*v + (b-2*a)*(w-2*v)) * pow(6, -1, c) % c
    scale = 2 if c24 == 7 else t
    value = scale * u * root % c
    require(value and (value*value - 2 - rule["s"]*traces(abs(j), c)[0]) % c == 0,
            "inconsistent squared trace")
    signed = signed_root(c, t, root)
    sign = 1 if signed == root else -1
    require(signed == sign*root % c, "incorrect signed radical")
    require((ll-sign*value) % c == 0, "direct Lucas–Lehmer mismatch")
    z = traces(1 << (p-2), f)[0]
    predicted = lift_word(p, f, value, 0, value % f, sign, z)
    require(predicted == ll % WORD, "whole-number low word mismatch")
    return dict(p=p, C=c, c_mod_24=c24, f=str(f), j=str(j), n=str(n), e=str(e),
                Y_mod_C=y % c, R=root, U_mod_C=u, sign=sign, L_mod_C=ll % c,
                whole_ll_word=f"{predicted:016X}")


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def controls():
    counts = Counter()
    examples = {}
    for p in range(5, 1000, 2):
        if not prime(p):
            continue
        m = (1 << p) - 1
        for c in range(2*p+1, min(m, 500_000), 2*p):
            if c % 24 not in CLASSES or m % c or not prime(c):
                continue
            result = check_control(p, c)
            key = (c % 24, result["sign"])
            counts[key] += 1
            examples.setdefault(key, result)
    require(len(counts) == 6, "missing a class or a sign")
    return dict(total=sum(counts.values()), p_below=1000, C_below=500_000,
                by_class={k: dict(positive=counts[k, 1], negative=counts[k, -1])
                          for k in CLASSES},
                examples=[examples[key] for key in sorted(examples)])


def archive_cases():
    coverage = json.loads((ROOT / "coverage.json").read_bytes())
    archived = {r["p"]: r for r in coverage["ll_lifts"]["cases"]}
    reports = cached_csv(ROOT / "ll-factored.csv", "", False, "Later Factored LL test results")
    cases = []
    for row in reports:
        p = int(row["Exponent"])
        _, factors = get_factors(ROOT, p, False)
        f = prod(factors)
        c24, rem = divmod(pow(2, p, 24*f)-1, f)
        require(rem == 0 and gcd((pow(2, p, f*f)-1)//f, f) == 1, "invalid cofactor")
        if c24 == 1:
            continue
        require(c24 == archived[p]["c_mod_24"] and row["Residue"] == archived[p]["low"],
                "inconsistent archived result")
        j, n, e = indices(f, c24)
        # If (P/Q)^2 = D mod C for P=a+bt, Q=c+dt, C divides the
        # integer norm of P^2-DQ^2 evaluated at t=sqrt(2). This norm is
        # nonzero since D is not a square in Q(sqrt(2)) and Q is invertible.
        # With coefficients bounded by B, both conjugates are bounded by
        # 4(1+sqrt(2))^2 B^2 < 24 B^2. Thus |norm| < 576 B^4.
        lower = p - 1 - f.bit_length()
        max_log_b = (lower - NORM_FACTOR.bit_length()) // 4
        require(4*max_log_b + NORM_FACTOR.bit_length() <= lower, "norm bound too large")
        cases.append(dict(p=p, f=str(f), c_mod_24=c24, D=CLASSES[c24]["D"],
                          j=str(j), n=str(n), e=str(e), published_low=row["Residue"],
                          log2_C_lower_bound=lower, excluded_log2_B=max_log_b))
    require(sorted(r["p"] for r in cases) == sorted(coverage["remaining_ll"]) == sorted(archived),
            "remaining LL coverage mismatch")
    require(Counter(r["c_mod_24"] for r in cases) == {7: 4, 17: 8, 23: 4},
            "unexpected class counts")
    return cases


if __name__ == "__main__":
    cases = archive_cases()
    print(json.dumps(dict(
        formula="L mod C = +/- scale * R * U_n, U_(n+2)=4 U_(n+1)-U_n, t=2^((p+1)/2)",
        checkpoint="R = 3^(2^(p-2)) / 3^e mod C, R^2 = D mod C under C prime",
        classes=CLASSES, controls=controls(),
        norm_bound="0 < |Norm(P^2-DQ^2)| < 576 B^4 < C for |a|,|b|,|c|,|d| <= B, P=a+b*t, Q=c+d*t, Q invertible",
        excluded_log2_B_all=min(r["excluded_log2_B"] for r in cases),
        remaining_ll=cases,
    ), indent=2))
