import argparse
import time

import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

ap = argparse.ArgumentParser()
ap.add_argument("inputs")
ap.add_argument("out_contract")
ap.add_argument("--payment", default="All Upfront")
ap.add_argument("--terms", default="1yr,3yr")
ap.add_argument("--t0", type=int, default=0)
ap.add_argument("--t1", type=int, default=-1)
ap.add_argument("--existing", default="")
args = ap.parse_args()

pools = pd.read_csv(f"{args.inputs}/pools.csv")
rates = pd.read_csv(f"{args.inputs}/rates.csv")
D = pd.read_csv(f"{args.inputs}/demand.csv").drop(columns="hour").to_numpy()
D = D[args.t0:(None if args.t1 < 0 else args.t1)]
active = D.max(axis=0) > 0
T, P = D.shape
od = pools.od_rate.to_numpy()
terms = args.terms.split(",")
rates = rates[(rates.payment == args.payment) & rates.term.isin(terms)]

def rate(inst, term, p):
    r = rates[(rates.instrument == inst) & (rates.term == term) & (rates.pool_id == p)].rate
    return float(r.iloc[0]) if len(r) else np.nan

plans = []
for term in terms:
    csp = {p: rate("CSP", term, p) for p in range(P)}
    plans.append((f"CSP {term}", "CSP", term, -1, {p: r for p, r in csp.items() if np.isfinite(r) and active[p]}))
    for p in np.flatnonzero(active):
        r = rate("ISP", term, p)
        if np.isfinite(r):
            plans.append((f"ISP {term} {pools.key[p]}", "ISP", term, p, {p: r}))
        r = rate("RI", term, p)
        if np.isfinite(r) and pools.ri_flexible[p]:
            plans.append((f"RI {term} {pools.key[p]}", "RI", term, p, {p: r}))

n_plans = len(plans)
cost = [T * (1.0 if kind != "RI" else next(iter(rv.values()))) for _, kind, _, _, rv in plans]
rows, cols, vals, rhs = [], [], [], []
row = 0
cov_cost = []
demand_row = {}
for t in range(T):
    for p in range(P):
        if D[t, p] > 0:
            demand_row[(p, t)] = row
            rhs.append(D[t, p])
            row += 1
col = n_plans
for j, (_, kind, _, _, rv) in enumerate(plans):
    for t in range(T):
        cap_row = row
        row += 1
        rhs.append(0.0)
        rows.append(cap_row); cols.append(j); vals.append(-1.0)
        for p, r in rv.items():
            if D[t, p] <= 0:
                continue
            rows += [demand_row[(p, t)], cap_row]
            cols += [col, col]
            vals += [1.0, r if kind != "RI" else 1.0]
            cov_cost.append(-od[p])
            col += 1
c = np.array(cost + cov_cost)
A = coo_matrix((vals, (rows, cols)), shape=(row, col)).tocsr()
print(f"LP: {col:,} variables, {row:,} constraints, {A.nnz:,} non-zeros")
t0 = time.time()
held = np.zeros(n_plans)
if args.existing:
    ex = pd.read_csv(args.existing)
    index = {(kind, term, "*" if p < 0 else pools.key[p]): j for j, (_, kind, term, p, _) in enumerate(plans)}
    for r in ex.itertuples():
        j = index.get((r.instrument, r.term, r.pool))
        if j is not None:
            held[j] += r.amount
bounds = [(h, None) for h in held] + [(0, None)] * (col - n_plans)
res = linprog(c, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method="highs")
if res.status != 0:
    raise SystemExit(res.message)
lower_bound = res.fun + float((D * od).sum())
print(f"solved in {time.time() - t0:.1f}s  ->  LP lower bound on the fitness = {lower_bound:,.2f}")

out = []
for j, (name, kind, term, p, _) in enumerate(plans):
    amount = res.x[j] - held[j]
    if amount > 1e-6:
        out.append(dict(id=name, instrument=kind, term=term, payment=args.payment,
                        pool="*" if p < 0 else pools.key[p], amount=round(amount, 6), start_hour=0, end_hour=""))
pd.DataFrame(out, columns=["id", "instrument", "term", "payment", "pool", "amount", "start_hour", "end_hour"]).to_csv(args.out_contract, index=False)
print(f"{len(out)} commitments written to {args.out_contract} (replay with awsfit_simulate --contract ...)")
