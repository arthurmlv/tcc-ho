import argparse
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--inputs", default="data/anon_inputs")
ap.add_argument("--out", default="results/window_experiment")
ap.add_argument("--test-months", type=int, default=3)
ap.add_argument("--windows", default="1,3,12,33")
ap.add_argument("--seeds", default="1,2,3")
ap.add_argument("--pop", type=int, default=30)
ap.add_argument("--iter", type=int, default=500)
ap.add_argument("--jobs", type=int, default=os.cpu_count())
ap.add_argument("--no-lp", action="store_true")
ap.add_argument("--no-ho", action="store_true")
ap.add_argument("--lp-max-months", type=int, default=12)
args = ap.parse_args()

ext = ".exe" if os.name == "nt" else ""
BIN = Path("build")
OUT = Path(args.out)
OUT.mkdir(parents=True, exist_ok=True)

ts = pd.to_datetime(pd.read_csv(Path(args.inputs) / "actual_hourly.csv").timestamp)
month = ts.dt.to_period("M")
starts = [int(i) for i in month.drop_duplicates().index]
months = list(month.drop_duplicates())
T = len(ts)
bounds = starts + [T]
test_first = len(months) - args.test_months
test = (bounds[test_first], T)
windows = {int(w): (bounds[test_first - int(w)], bounds[test_first]) for w in args.windows.split(",")}
print(f"test window: {months[test_first]}..{months[-1]} hours [{test[0]}, {test[1]})")
for w, (a, b) in windows.items():
    print(f"train {w:>2} months: {months[test_first - w]}..{months[test_first - 1]} hours [{a}, {b})")


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, cmd))} failed, see {log}")
    return log


jobs = []
for w, (a, b) in windows.items():
    if not args.no_ho:
        for s in args.seeds.split(","):
            d = OUT / f"ho_{w}m_s{s}"
            d.mkdir(exist_ok=True)
            jobs.append((f"HO {w}m seed {s}", d / "ho_portfolio.csv",
                         [BIN / f"awsfit_optimize{ext}", "--inputs", args.inputs, "--t0", a, "--t1", b,
                          "--pop", args.pop, "--iter", args.iter, "--seed", s, "--log-every", 100,
                          "--skip-baselines", "--out", d], d / "log.txt", w, f"HO s{s}"))
    if not args.no_lp and w <= args.lp_max_months:
        jobs.append((f"LP {w}m", OUT / f"lp_{w}m.csv",
                     [sys.executable, "tools/lp_bound.py", args.inputs, OUT / f"lp_{w}m.csv", "--t0", a, "--t1", b],
                     OUT / f"lp_{w}m.log", w, "LP"))
if not args.no_lp:
    jobs.append(("LP oracle on the test window", OUT / "lp_oracle.csv",
                 [sys.executable, "tools/lp_bound.py", args.inputs, OUT / "lp_oracle.csv", "--t0", test[0], "--t1", test[1]],
                 OUT / "lp_oracle.log", 0, "LP oracle"))

pending = sorted((j for j in jobs if not j[1].exists()), key=lambda j: -(j[4] or args.test_months))
print(f"{len(jobs)} runs, {len(pending)} to do, {args.jobs} at a time")
with ThreadPoolExecutor(args.jobs) as ex:
    for name, done in zip([j[0] for j in pending], ex.map(lambda j: run([str(x) for x in j[2]], j[3]), pending)):
        print(f"done: {name}", flush=True)

empty = OUT / "empty_contract.csv"
empty.write_text("id,instrument,term,payment,pool,amount,start_hour,end_hour\n")


def simulate(contract, t0, t1):
    r = subprocess.run([str(BIN / f"awsfit_simulate{ext}"), "--inputs", args.inputs, "--contract", str(contract),
                        "--t0", str(t0), "--t1", str(t1)], capture_output=True, text=True, check=True).stdout
    total = float(re.search(r"Total \(list price, before EDP\)\s+([\d.]+)", r).group(1))
    waste = float(re.search(r"Waste \(unused RI \+ SP commitment\)\s+([\d.]+)", r).group(1))
    return total, waste


od_test = simulate(empty, *test)[0]
rows = []
for name, contract, _, _, w, method in jobs:
    a, b = windows.get(w, test)
    od_train = simulate(empty, a, b)[0]
    tr_total, tr_waste = simulate(contract, a, b)
    te_total, te_waste = simulate(contract, *test)
    rows.append(dict(window_months=w, method=method,
                     train_savings_pct=100 * (1 - tr_total / od_train), train_waste_pct_of_od=100 * tr_waste / od_train,
                     test_savings_pct=100 * (1 - te_total / od_test), test_waste_pct_of_od=100 * te_waste / od_test,
                     commitments=max(0, sum(1 for _ in open(contract)) - 1)))
actual = pd.read_csv(Path(args.inputs) / "actual_hourly.csv").iloc[test[0]:test[1]]
if {"od_cost", "ri_cost", "sp_cost"} <= set(actual.columns):
    billed = (actual.od_cost + actual.ri_cost + actual.sp_cost).sum()
    rows.append(dict(window_months=0, method="real contract (billed)",
                     test_savings_pct=100 * (1 - billed / actual.od_eq.sum())))
res = pd.DataFrame(rows).sort_values(["window_months", "method"])
res.to_csv(OUT / "summary.csv", index=False, float_format="%.4f")
print(res.to_string(index=False, float_format=lambda v: f"{v:.2f}"))
