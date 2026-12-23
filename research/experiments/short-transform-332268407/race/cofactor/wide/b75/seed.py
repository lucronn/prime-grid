"""Check the first two modular reductions for the leading P-1 job with Python 3.13."""
from hashlib import sha256
import json
import sys
from opportunities import HERE, rank, read, require
sys.path.insert(0, str(HERE.parents[4]/"prmers-handoff/vendor"))
import colab_pm1_prefix as ref


def evaluate():
    schedules = rank()["schedules"]
    choice = max(schedules,key=lambda s:s["jobs"][0]["serial_rate"])
    row = choice["jobs"][0]
    p, b1 = row["p"], choice["b1"]
    require((p,b1) == (340120457,15000), "first job changed")
    e, count = ref.exponent(p,b1)
    bits = format(int(e),"b")
    seed = row["seed"]
    start = len(bits)-seed["suffix_length"]
    require(start == 27 and int(bits[:start],2) == seed["prefix"]
            and sha256(bits[start:].encode()).hexdigest() == seed["suffix_sha256"],
            "incorrect stage-one schedule")
    values = []
    for i,h,value in ref.crosscheck(p,e,[start,start+1,start+2]):
        word = f"{int(value & (2**64-1)):016X}"
        if i == start:
            require(word == seed["seed_low64"] and value.bit_length() < p, "seed mismatch")
        values.append(dict(bits=i,prefix=h,low64=word,sha256_be=ref.digest(value,(p+7)//8,"big")))
    return dict(p=p,base=3,b1=b1,prime_count=count,exponent_bits=len(bits),
                prp_word=row["word"],bytes_per_residue=(p+7)//8,checks=values)


if __name__ == "__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: seed.py [--record]")
    result = evaluate()
    path = HERE/"seed.json"
    if sys.argv[1:]:
        with path.open("x") as output:
            json.dump(result,output,indent=2)
            output.write("\n")
    require(result == read(path),"pilot differs")
    print(result)
