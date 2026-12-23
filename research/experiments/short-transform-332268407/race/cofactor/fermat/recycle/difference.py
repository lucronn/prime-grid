"""Verify a short Fermat factor test and replay its saved Bezout certificate.

Build alongside stage.py with clang++ -O3 -std=c++17 -isystem /opt/homebrew/include
stage.cpp -L/opt/homebrew/lib -lgmpxx -lgmp -o difference.
Run nice -n 19 python3 -B difference.py --controls, --record or no option.
"""
from hashlib import sha256
import json
from math import gcd
from subprocess import run
import sys

from endpoints import HERE, FACTOR, path, check, small, verify_big

CERT = HERE/"bezout.bin"
ROWS = HERE/"difference.json"
WORD = 1 << 64
CONTROL = [(12, 16, 114689), (12, 48, 26017793), (12, 94, 114689*63766529),
           (14, 32, 1), (16, 28, 825753601)]


def sha(raw):
    return sha256(raw).hexdigest()


def test(n, cut, certificate=None):
    raw = path(n).read_bytes()
    width = 1 << (n-3)
    q = FACTOR if n == 29 else int(small(n, raw)[1]["number"].split("/")[1])
    if n == 29:
        check(verify_big(raw) == json.loads((HERE/"endpoints.json").read_bytes())["29"],
              "archive has changed")
        endpoint = raw
    else:
        endpoint = small(n, raw)[0].to_bytes(width, "little")
    check(len(endpoint) == width, "endpoint width")
    if certificate is None:
        command = "difference"
        payload = endpoint
    else:
        command = "replay"
        check(width+2 <= len(certificate) <= 2*(width+1), "certificate width")
        payload = endpoint + certificate.ljust(2*(width+1), b"\0")
    result = run([HERE/"difference", command, str(n), str(cut)], input=payload,
                 capture_output=True, timeout=420)
    check(result.returncode == 0, result.stderr.decode()[-500:])
    fields = result.stderr.decode().split()
    index, shift, low_a, low_b, length, factor_bits = map(int, fields[:6])
    check((index, shift) == (n, cut) and low_a == int.from_bytes(endpoint[:8], "little"),
          "different input")
    if certificate is None:
        check(len(result.stdout) == 2*(width+1), "incomplete output")
        certificate = result.stdout.rstrip(b"\0")
    factor = int.from_bytes(certificate[width+1:], "little")
    check(factor.bit_length() == factor_bits and pow(2, 1<<n, factor) == factor-1, "bad divisor")
    known_hit = pow(3, pow(2, 1<<n, q-1), q) == pow(3, pow(2, cut, q-1), q)
    check((factor % q == 0) == known_hit, "known factor check")
    if n < 29:
        parent = (1 << (1<<n)) + 1
        short = pow(3, 1<<cut, parent)
        delta = int.from_bytes(endpoint, "little") - short
        check(low_b == short % WORD and length == short.bit_length(), "short power")
        check(gcd(delta, parent) == factor, "Python GCD")
        check(delta*int.from_bytes(certificate[:width+1],"little") % parent == factor,
              "Python certificate")
        if n == 12:
            direct = pow(3, (1 << (1<<n)) - (1 << cut), parent)
            check(gcd(direct-1, parent) == factor, "direct exponent GCD")
    row = dict(n=n, cut=cut, low_A=f"{low_a:016X}", low_B=f"{low_b:016X}", bits_B=length,
               known_factor=q, known_hit=known_hit, gcd_bits=factor_bits, gcd_low=factor%WORD,
               endpoint=sha(endpoint), certificate=sha(certificate))
    times = dict(zip(("power","gcd_or_read","validation"), map(float,fields[6:]), strict=True))
    return row, times, certificate


def controls():
    rows = []
    for n, cut, expected in CONTROL:
        row, _, blob = test(n, cut)
        check(int.from_bytes(blob[(1 << (n-3))+1:], "little") == expected, "unexpected GCD")
        check(test(n, cut, blob)[0] == row, "control replay")
        rows.append(row)
    print("Control GCDs", [row["gcd_low"] for row in rows], flush=True)
    return rows


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--controls"], ["--record"]), "unknown option")
    cases = controls()
    if sys.argv[1:] == ["--controls"]:
        sys.exit()
    record = sys.argv[1:] == ["--record"]
    if record:
        check(not CERT.exists() and not ROWS.exists(), "already recorded")
    else:
        saved = json.loads(ROWS.read_bytes())
        check(cases == saved["controls"], "different controls")
    result, times, certificate = test(29, 32, None if record else CERT.read_bytes())
    print(result, times, flush=True)
    if record:
        with CERT.open("xb") as out:
            out.write(certificate)
        with ROWS.open("x") as out:
            json.dump(dict(controls=cases, result=result, seconds=times,
                           source=sha((HERE/"stage.cpp").read_bytes())), out, indent=2)
            out.write("\n")
    else:
        check(saved["result"] == result, "changed full-size result")
