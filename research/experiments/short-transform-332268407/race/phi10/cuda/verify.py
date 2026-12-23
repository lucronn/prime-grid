"""Recompute the arithmetic projections from the checked T4 output."""
from hashlib import sha256
import json
from math import isclose, isfinite
from statistics import mean, median
import sys

from assemble import HERE, PACKED, PLAN, ROOT, checked, hashes, require


def read(name):
    return json.loads((HERE/name).read_bytes())


def audit_sessions(sources):
    seconds = units = 0
    for path in ("budget.json","retry.json"):
        data = read(path)
        record, = data["history"]
        start = record["initial_meter"]
        end = record["release_meter"]
        for meter in (start,end):
            require(meter["count"]==meter["rate"]==0 and meter["endpoints"]==[],"not idle")
        require(data["active"] is None and record["gpu"]=="T4" and
                record["sources"]==sources and record["peak_rate"]<=1.32, "wrong runtime")
        elapsed = record["released"]-record["started"]
        require(isclose(data["elapsed_estimate"],elapsed*1.32/3600),"runtime estimate differs")
        seconds += elapsed
        units += data["elapsed_estimate"]
    return dict(elapsed=seconds,estimated_units=units,release_balance=end["balance"],
                release_rate=end["rate"],release_count=end["count"])


def parse(text):
    lines = iter(text.splitlines())
    states = {}
    def state(i):
        tag,step,*words = next(lines).split()
        first,last = PACKED["fields"][0][0],PACKED["fields"][-1][0]
        require(tag=="agree" and int(step)==i and len(words)==3 and
                all(0<=int(w)<p for w,p in zip(words,(first,first,last))),"missing residue comparison")
        states[str(i)] = list(map(int,words))

    def measurements(kind):
        samples = []
        for i in range(6):
            tag,mode,round_id,*timing = next(lines).split()
            require((tag,mode,int(round_id))==("timed",kind,i),"bad sample ordering")
            a,b = map(float,timing)
            require(0<a<100 and 0<b<100,"bad timing")
            samples.append([a,b])
            if kind=="mixed" and i in (0,5):
                state(28+(i+1)*64)
        return samples

    state(26)
    state(27)
    require(next(lines)=="done prefix 26 27","prefix check missing")
    state(28)
    mixed = measurements("mixed")
    state(413)
    require(next(lines)=="done dense 412 413","GMP comparison missing")
    plain = measurements("plain")
    state(797)
    require(next(lines)=="done plain 797","plain sample incomplete")
    profiles = {}
    for variant in ("normal","compressed"):
        label,method,*numbers = next(lines).split()
        times = list(map(float,numbers))
        require((label,method)==("profile",variant) and len(times)==4 and
                all(isfinite(t) and t>0 for t in times),"bad profile")
        profiles[variant] = dict(zip(("forward","middle","inverse","carry"),times))
    state(829)
    require(list(lines)==["done profile 829","PASS"],"missing terminal line")
    require(len({tuple(v) for v in states.values()})==len(states),"duplicate comparisons")
    return mixed,plain,profiles,states


def evaluate():
    sources = hashes(checked())
    result = read("result.json")
    report = result["report"]
    require(result["sources"]==report["sources"]==sources and
            report["digest"]==sha256(result["text"].encode()).hexdigest(),"incorrect sources or log")
    sessions = audit_sessions(sources)
    mixed,plain,profiles,states = parse(result["text"])
    target = json.loads((ROOT/"plans.json").read_bytes())["leading_cost"]
    counts = PLAN["mixed_prefix"],PLAN["plain_suffix"]
    require(sum(counts)==PLAN["main_squares"]==332352450,"schedule changed")
    stats = {}
    for i,name in enumerate(("normal","compressed")):
        x,y = ([sample[i] for sample in rows] for rows in (mixed,plain))
        ms = (counts[0]*mean(x)+counts[1]*mean(y))/sum(counts)
        days = ms*sum(counts)/86400000
        stats[name] = dict(mixed_ms=mean(x),plain_ms=mean(y),mixed_median=median(x),
                           plain_median=median(y),weighted_ms=ms,arithmetic_days=days,
                           estimated_units=days*24*1.32,
                           cost_ratio=ms/target["target_ms_per_square"],profile=profiles[name])
    fastest = min(stats,key=lambda n:stats[n]["weighted_ms"])
    return dict(rank=PLAN["rank"],prefix_end=413,mixed_samples=384,plain_samples=384,
                states=states,methods=stats,fastest=fastest,target=target,
                build_seconds=report["build_seconds"],run_seconds=report["seconds"],
                session=sessions)


if __name__=="__main__":
    require(sys.argv[1:] in ([],["--record"]),"usage: verify.py [--record]")
    result = evaluate()
    if sys.argv[1:]:
        with (HERE/"summary.json").open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    require(read("summary.json")==result,"projection changed")
    print(json.dumps({k:v for k,v in result.items() if k!="states"},indent=2))
