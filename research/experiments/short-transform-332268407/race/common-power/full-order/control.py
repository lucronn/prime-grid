"""An exact-order composite at a prize-scale exponent, evaluated by short circuits."""
from pathlib import Path
import json
import sys

from flint import arb, ctx, fmpz
from ideals import UNIT, TWO, chain, class_order, evaluate, multiply
from replay import replay

P = 1_000_000_000_000_000_183
D = 343_044_685
PERIOD = 19_253_807_052_480
OTHER = P + 3*PERIOD
BOUND = 1 << 20


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def power_class(p, n):
    m = (p+1)//4
    value = UNIT
    for bit in bin(n)[2:]:
        value = multiply(m, value, value)
        if bit == "1":
            value = multiply(m, value, TWO)
    return value


def validate_rows(p, ideals, gates):
    """Verify each output lattice basis by its index and cross-product."""
    m = (p+1)//4
    for k, i, j, rows in gates:
        a, r = ideals[i]
        b, s = ideals[j]
        c, t = ideals[k]
        coordinates = ([a*b, -a*s, -b*r, r*s-m], [0, a, b, 1-r-s])
        (x,y), (u,v) = [
            [sum(w*h for w,h in zip(row,col)) for col in coordinates]
            for row in rows
        ]
        check(x*v-y*u == a*b, "wrong index")
        check((c*u, c*v) == (-x*t-m*y, x+(1-t)*y), "wrong basis ratio")
        check(x*x+x*y+m*y*y == a*b*c, "norm discrepancy")


def controls():
    """For small discriminants recover the first order by ordinary integers."""
    count = 0
    for p in range(23, 8000, 16):
        if not fmpz(p).is_prime():
            continue
        d = class_order(p, 21, step=5)
        first = None
        for n in range(1,22,2):
            size = 1 << (n+2)
            for v in range(1, int(fmpz(size//p).isqrt())+1, 2):
                if fmpz(size-p*v*v).is_square():
                    first = n
                    break
            if first:
                break
        check(first == d, "direct order enumeration")
        if d:
            ideals, gates = chain(p,d)
            validate_rows(p, ideals, gates)
            (x, y), _ = evaluate(p,gates,lambda z: z)[d]
            check(abs(y) == v and (2*x+y)**2+p*y*y == 1 << (d+2),
                  "direct norm representation")
            test_modulus = 8*3*5*7*11*13
            check(replay(p,d,test_modulus) == signed_coordinates(p,d,gates,test_modulus),
                  "independent scalar replay")
        count += 1
    return count


def signed_coordinates(p, exponent, gates, modulus):
    (x, y), _ = evaluate(p,gates,lambda z: z%modulus)[exponent]
    trace = 2*x+y
    if trace%8 != 5:
        trace, y = -trace, -y
    check(trace%8 == 5, "trace sign")
    check((trace**2+p*y*y-pow(fmpz(2),exponent+2,modulus))%modulus == 0,
          "modular norm")
    return trace%modulus, y%modulus


def example():
    check(P%16 == 7 and OTHER%16 == 7 and fmpz(P).is_prime() and fmpz(OTHER).is_prime(),
          "discriminant primality")
    factors = [5,6317,10861]
    check(D == 5*6317*10861 and all(fmpz(q).is_prime() for q in factors), "d factors")
    check(class_order(P,D) == D and power_class(P,D) == UNIT, "order")
    lower = [power_class(P,D//q) for q in factors]
    second = power_class(OTHER,D)
    check(UNIT not in lower and second != UNIT, "unexpected principal ideal")

    modulus = fmpz.primorial_ui(BOUND)*8*P*OTHER
    ctx.prec = 2048
    certificates = []
    outputs = []
    for split in (False, True):
        ideals, gates = chain(P,D,split=split)
        check(ideals[D] == UNIT, "circuit output")
        validate_rows(P,ideals,gates)
        trace, v = signed_coordinates(P,D,gates,modulus)
        check(v.gcd(modulus) == 1, "small or ramified factor")
        outputs.append((trace,v))
        (x, y), _ = evaluate(P,gates,arb)[D]
        ratio = P*y*y / arb(2)**(D+2)
        check(arb("0.61696") < ratio < arb("0.61697"), "uncertified relative size")
        digits = (ratio.log()+(D+2)*arb(2).log())/arb(10).log()
        check(103266740 < digits < 103266741, "size bound")
        certificates.append(len(gates))
    check(outputs[0] == outputs[1], "addition chains")
    check(replay(P,D,modulus) == outputs[0], "independent full-size scalar replay")
    trace, v = outputs[0]
    return dict(prime=P, order=D, order_factors=factors,
                proper_classes=[list(value) for value in lower],
                other_prime=OTHER, other_class=list(second),
                gate_counts=certificates, sieve_limit=BOUND, digits=103266741,
                ratio_interval=["0.61696", "0.61697"],
                trace_mod_16=int(trace%16), signed_v_mod_prime=int(v%P),
                small_controls=controls())


if __name__ == "__main__":
    data = example()
    record = Path(__file__).with_suffix(".json")
    if sys.argv[1:] == ["--record"]:
        with record.open("x") as output:
            json.dump(data, output, indent=2)
            output.write("\n")
    check(json.loads(record.read_bytes()) == data, "record changed")
    print(data)
