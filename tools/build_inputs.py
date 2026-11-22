import re
import sys
from pathlib import Path

import pandas as pd

positional = [a for a in sys.argv[1:] if not a.startswith("--")]
ROUND = "--no-round" not in sys.argv
PRICES, OUT = Path(positional[-2]), Path(positional[-1])
SHEETS = [f for p in map(Path, positional[:-2]) for f in (sorted(p.glob("*.parquet")) if p.is_dir() else [p])]
OUT.mkdir(parents=True, exist_ok=True)

NF_SIZE = {"nano": 0.25, "micro": 0.5, "small": 1, "medium": 2, "large": 4, "xlarge": 8}
NF_SIZE.update({f"{n}xlarge": 8 * n for n in (2, 3, 4, 6, 8, 9, 10, 12, 16, 18, 24, 32, 48, 56, 96, 112)})
NF_METAL = {"a1": 32, "m5zn": 96, "x2iezn": 96, "z1d": 96, "c5n": 144,
            **dict.fromkeys(["c6g", "c6gd", "i3", "m6g", "m6gd", "r6g", "r6gd", "x2gd"], 128),
            **dict.fromkeys(["c5", "c5d", "i3en", "m5", "m5d", "m5dn", "m5n", "r5", "r5b", "r5d", "r5dn", "r5n"], 192),
            **dict.fromkeys(["c6i", "c6id", "m6i", "m6id", "r6d", "r6id"], 256)}

RI_NOT_FLEXIBLE = {"g4ad", "g4dn", "g5", "g5g", "g6", "g6e", "g6f", "gr6", "gr6f", "hpc7a", "p5", "inf1", "inf2",
                   "u7i-6tb", "u7i-8tb"}
TERM_HOURS = {"1yr": 8760, "3yr": 26280}

def normalization_factor(itype: str) -> float:
    if "." not in itype:
        return 1.0
    family, size = itype.split(".", 1)
    if size in NF_SIZE:
        return NF_SIZE[size]
    m = re.fullmatch(r"metal-(\d+)xl", size)
    if m:
        return NF_SIZE[f"{m.group(1)}xlarge"]
    if size == "metal" and family in NF_METAL:
        return NF_METAL[family]
    raise ValueError(f"no normalization factor for {itype}")

df = pd.concat([pd.read_parquet(f) if f.suffix == ".parquet" else pd.read_csv(f) for f in SHEETS], ignore_index=True)
df = df.rename(columns={"usage_date": "usage_hour"})
for c in ["usage_hours", "normalized_hours", "ondemand_equivalent_cost", "ondemand_cost", "ri_cost", "sp_cost"]:
    df[c] = df[c].astype(float)
df["ts"] = pd.to_datetime(df.usage_hour)
if df.ts.dt.tz is not None:
    df["ts"] = df.ts.dt.tz_convert("UTC").dt.tz_localize(None)
hours = sorted(df.ts.unique())
hour_idx = {h: i for i, h in enumerate(hours)}
df["t"] = df.ts.map(hour_idx)
df["nf"] = df.instance_type.map(normalization_factor)
df["units"] = df.usage_hours * df.nf
df["pool"] = df.instance_family + "|" + df.region

pool_stats = (df.groupby("pool")
                .agg(family=("instance_family", "first"), region=("region", "first"),
                     month_units=("units", "sum"), month_od_eq=("ondemand_equivalent_cost", "sum"))
                .sort_values("month_od_eq", ascending=False))
pool_stats["pool_id"] = range(len(pool_stats))
pid = pool_stats.pool_id.to_dict()
df["pid"] = df.pool.map(pid)

demand = df.pivot_table(index="t", columns="pid", values="units", aggfunc="sum", fill_value=0.0)
demand = demand.reindex(index=range(len(hours)), columns=range(len(pool_stats)), fill_value=0.0)

rates = pd.concat([pd.read_csv(p) for p in sorted(PRICES.glob("rates_*.csv"))], ignore_index=True)
rates = rates[(rates.instrument != "RI") | (rates.offering_class == "standard")]
rates["payment"] = rates.payment.fillna("")
rates["term"] = rates.term.fillna("")
rates = rates.drop_duplicates(["region", "instance_type", "instrument", "term", "payment"])

mix = df.groupby(["pid", "region", "instance_type"]).agg(units=("units", "sum"), nf=("nf", "first")).reset_index()
mix["w"] = mix.units / mix.groupby("pid").units.transform("sum")
joined = mix.merge(rates, on=["region", "instance_type"], how="inner")
joined["rate_per_unit"] = joined.effective_hourly / joined.nf
joined["wr"] = joined.w * joined.rate_per_unit
pool_rates = (joined.groupby(["pid", "instrument", "term", "payment"])
                    .agg(rate=("wr", "sum"), coverage=("w", "sum")).reset_index())
pool_rates["rate"] = pool_rates.rate / pool_rates.coverage
pool_rates = pool_rates[pool_rates.coverage >= 0.999]
fam_of = pool_stats.set_index("pool_id").family
ri_ok = ~pool_rates.pid.map(fam_of).isin(RI_NOT_FLEXIBLE) & ~pool_rates.pid.map(fam_of).str.startswith("mac")
pool_rates = pool_rates[(pool_rates.instrument != "RI") | ri_ok]

od_public = pool_rates[pool_rates.instrument == "OD"].set_index("pid").rate
pools = pool_stats.reset_index().rename(columns={"pool": "key"})
pools["unit"] = pools.family.map(lambda f: "host-hour" if f.startswith("mac") else "NU")
pools["od_rate"] = pools.month_od_eq / pools.month_units
pools["od_rate_public"] = pools.pool_id.map(od_public)
pools["max_units"] = demand.max(axis=0).values
pools["ri_flexible"] = (~pools.family.isin(RI_NOT_FLEXIBLE) & ~pools.family.str.startswith("mac")).astype(int)
pools[["pool_id", "key", "family", "region", "unit", "od_rate", "od_rate_public", "month_units", "month_od_eq",
       "max_units", "ri_flexible"]].to_csv(OUT / "pools.csv", index=False)

out_rates = pool_rates[pool_rates.instrument != "OD"].rename(columns={"pid": "pool_id"})
gap = (pools.set_index("pool_id").od_rate - pools.set_index("pool_id").od_rate_public).clip(lower=0).fillna(0)
out_rates["rate"] = out_rates.rate + out_rates.pool_id.map(gap)
out_rates.to_csv(OUT / "rates.csv", index=False, float_format="%.8f")

demand.index.name = "hour"
demand.columns = [f"p{c}" for c in demand.columns]
demand.to_csv(OUT / "demand.csv", float_format="%.6f")

com = df[df.purchase_option != "OnDemand"].copy()
com["inst"] = com.apply(lambda r: "RI" if r.purchase_option == "RI" else
                        ("CSP" if r.commitment_offering == "ComputeSavingsPlans" else "ISP"), axis=1)
per_hour = com.groupby(["commitment_arn", "t"]).agg(sp=("sp_cost", "sum"), units=("units", "sum")).reset_index()
existing = []
for arn, g in com.groupby("commitment_arn"):
    h = per_hour[per_hour.commitment_arn == arn]
    first = g.iloc[0]
    inst = first.inst

    if ROUND:
        amount = round(h.sp.max(), 3) if inst != "RI" else float(round(h.units.max()))
    else:
        amount = round(float(h.sp.max() if inst != "RI" else h.units.max()), 6)
    pool = "*" if inst == "CSP" else first.pool
    existing.append(dict(id=arn.split("/")[-1][:8], instrument=inst, term=first.commitment_term,
                         payment=first.commitment_payment_option, pool=pool, amount=amount,
                         start_hour=int(h.t.min()), end_hour=int(h.t.max()),
                         observed_cost=round(g.sp_cost.sum() + g.ri_cost.sum(), 4)))
existing = pd.DataFrame(existing).sort_values(["instrument", "term", "id"])
existing.to_csv(OUT / "existing.csv", index=False)

actual = df.groupby("t").agg(od_eq=("ondemand_equivalent_cost", "sum"), od_cost=("ondemand_cost", "sum"),
                             ri_cost=("ri_cost", "sum"), sp_cost=("sp_cost", "sum"))
actual.insert(0, "timestamp", [str(h) for h in hours])
actual.index.name = "hour"
actual.to_csv(OUT / "actual_hourly.csv", float_format="%.6f")

key = ["region", "instance_type", "instrument", "term", "payment"]
chk = com.rename(columns={"inst": "instrument", "commitment_term": "term", "commitment_payment_option": "payment"})
chk = chk.merge(rates[key + ["effective_hourly"]], on=key, how="left")
chk["public_cost"] = chk.usage_hours * chk.effective_hourly
chk["observed_cost"] = chk.sp_cost + chk.ri_cost
rc = chk.groupby(["commitment_arn", "instrument", "term"]).agg(
    observed_cost=("observed_cost", "sum"), public_cost=("public_cost", "sum"),
    unpriced_rows=("effective_hourly", lambda s: int(s.isna().sum()))).reset_index()
rc["ratio"] = rc.observed_cost / rc.public_cost
rc["commitment_arn"] = rc.commitment_arn.str.split("/").str[-1].str[:8]
rc.to_csv(OUT / "rate_check.csv", index=False, float_format="%.6f")

print(f"hours={len(hours)} pools={len(pools)} rates={len(out_rates)} existing={len(existing)}")
print(f"OD-equivalent total = {df.ondemand_equivalent_cost.sum():,.2f}; "
      f"billed (OD+RI+SP used) = {(df.ondemand_cost + df.ri_cost + df.sp_cost).sum():,.2f}")
dev = (pools.od_rate_public / pools.od_rate - 1).abs()
print(f"pools whose public OD rate differs from the sheet by >1%: {(dev > 0.01).sum()} "
      f"(max {dev.max():.2%}); pools with no public OD price: {pools.od_rate_public.isna().sum()}")
print("rate check (observed / public) per commitment:")
print(rc.to_string(index=False))
