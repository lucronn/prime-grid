"""Independent reproduction of the frozen 44-to-60-bit sign panel and prices."""

from decimal import Decimal as D, localcontext
from hashlib import sha256
from math import floor, gcd
from random import Random

import gmpy2
import numpy as np


def columns():
    rng = Random(20261229181)
    wheel = [r for r in range(255255) if gcd(1+(r << 24), 255255) == 1]
    assert len(wheel) == 92160
    hits = []
    for _ in range(262144):
        lo = 1 << rng.randrange(20, 36)
        turns = (lo+255254)//255255
        offset = (wheel[rng.randrange(92160)]-lo) % 255255
        k = lo+offset+rng.randrange(turns)*255255
        if k >= 2*lo or rng.randrange(k) >= 209715*turns:
            continue
        if gmpy2.is_prime(1+(k << 24)):
            hits.append(k)
    data = np.asarray(hits, dtype="<u8")
    assert sha256(data).hexdigest() == (
        "7aaeedcecbe1a86a03a4b29adbbb7e22afe74359e1a1c1153d9889c3fda28e22")
    return data


def verify_panel():
    ks = columns()
    q = (ks << 24)+1
    target = int.from_bytes(np.packbits(ks.astype(np.uint8) & 1), "big")
    biggest = [0]*247390
    for p in range(2, len(biggest)):
        if biggest[p] == 0:
            for multiple in range(p, len(biggest), p):
                biggest[multiple] = p
    signs = {2: 0}

    def axis(lo, hi):
        pool = [x for x in range(lo, hi+1) if x % 3 and x % 16 and biggest[x] < x]
        pool.sort(key=biggest.__getitem__)
        masks = []
        for x in sorted(pool[:2400]):
            mask = 0
            while x > 1:
                p = biggest[x]
                if p not in signs:
                    negative = np.array([pow(a, p//2, p) == p-1 for a in range(p)])
                    signs[p] = int.from_bytes(np.packbits(negative[q % p]), "big")
                mask ^= signs[p]
                x //= p
            masks.append(mask)
        return masks

    left = axis(237377, 247389)
    right = axis(219468, 228725)
    indices = np.random.default_rng(20261229182).integers(2400, size=(32768, 2))
    assert sha256(indices.astype("<u8")).hexdigest() == (
        "2358bc19aeb8437cc0eff5094d19f2056eb2e8804e09eedef9c9facaf532608a")
    m = len(ks)
    negative = positive = paired = 0
    for (a, b), (c, d) in indices.reshape(-1, 2, 2):
        first = left[a] ^ right[b]
        second = left[c] ^ right[d]
        paired += (m-2*(first ^ second).bit_count())**2
        for mask in (first, second):
            signed = m-2*(mask ^ target).bit_count()
            positive += max(0, signed)
            negative -= min(0, signed)
    print("Rebuilt sign panel", m, negative, positive, paired)
    assert (m, negative, positive, paired) == (22758, 1998854, 1945332, 375299028)
    return m, negative, paired


def price(m, negative, paired):
    mass, bias, second = map(D, (".585830589618723", ".004959630726750", ".001462808699649"))
    risk = D("1e-9")
    for count, observation, endpoint, upper in (
        (262144, D(m)/262144, mass*209715/(16*92160), False),
        (32768, D(negative)/(m*32768), bias, True),
        (16384, D(paired)/(m*m*16384), second, True),
    ):
        assert (endpoint > observation) == upper
        kl = observation*(observation/endpoint).ln()
        kl += (1-observation)*((1-observation)/(1-endpoint)).ln()
        assert count*kl > -risk.ln()
    h = (-bias/10+(D(".9").ln()+D(".1"))*second.sqrt())*576/290
    removal = (10*(h+risk.ln()/m).exp()-9)*(1-(-mass/2).exp())
    print("Removal from displayed endpoints", round(removal, 16))
    year = D(31557600)
    free = year-D("5491039.393882")
    charge = D("58.675")*year*(2**36-2**20)/(2**48-256)
    euler_gamma = D(".57721566490153286060651209008240243104215933593992")
    threshold = D(".504091771761")+D(".000085955")+D("5e-9")
    for scale, n, cap in ((1, 2982720, 2251233), (D(".99"), 3012848, 2273930)):
        p = scale*44*euler_gamma.exp()/333192839
        assert (1-p)**n <= 1-threshold < (1-p)**(n-1)
        lam = 10*D(10).ln()
        z = n*lam/(3*2**20)
        assert floor(n*(1-removal)+z+(z*z+D("1.034")*n*lam).sqrt()) == cap
        allowance = (free-2*charge)/cap
        matched = year-free+n*D("9.50")
        screened = year-free+2*charge+cap*D("9.50")
        print("n, cap, slow seconds, matched and screened years, percent saved",
              n, cap, *(round(v, 9) for v in (allowance, matched/year,
                                               screened/year, 100*(1-screened/matched))))
        assert allowance > D("11.06562") and screened < year < matched


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable sample checks")
    with localcontext() as context:
        context.prec = 60
        price(*verify_panel())
