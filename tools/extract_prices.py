import csv, re, sys, ijson

region, ec2_csv, sp_json, out_path = sys.argv[1:5]
TERM_HOURS = {"1yr": 8760.0, "3yr": 26280.0}
USAGE_RE = re.compile(r"^(?:[A-Z0-9]+-)?(BoxUsage|HostUsage):(.+)$")
rows = []

with open(ec2_csv, newline="") as f:
    for _ in range(5):
        next(f)
    rdr = csv.reader(f)
    h = {name: i for i, name in enumerate(next(rdr))}
    ri = {}
    for r in rdr:
        if r[h["Operating System"]] != "Linux" or r[h["operation"]] != "RunInstances":
            continue
        if r[h["Pre Installed S/W"]] not in ("NA", "") or r[h["CapacityStatus"]] not in ("Used", ""):
            continue
        m = USAGE_RE.match(r[h["usageType"]])
        if not m:
            continue
        tenancy = r[h["Tenancy"]]
        if not ((m.group(1) == "BoxUsage" and tenancy == "Shared") or (m.group(1) == "HostUsage" and tenancy == "Host")):
            continue
        itype = m.group(2)
        price = float(r[h["PricePerUnit"]] or 0)
        if r[h["TermType"]] == "OnDemand" and r[h["Unit"]] in ("Hrs", "Hours"):
            rows.append([region, itype, "OD", "", "", "", 0.0, price, price])
        elif r[h["TermType"]] == "Reserved":
            key = (itype, r[h["LeaseContractLength"]], r[h["PurchaseOption"]], r[h["OfferingClass"]])
            slot = ri.setdefault(key, [0.0, 0.0])
            if r[h["Unit"]] == "Quantity":
                slot[0] += price
            else:
                slot[1] += price
    for (itype, term, pay, cls), (up, hr) in ri.items():
        if term in TERM_HOURS:
            rows.append([region, itype, "RI", term, pay, cls, up, hr, hr + up / TERM_HOURS[term]])

plans = {}
with open(sp_json, "rb") as f:
    for p in ijson.items(f, "products.item"):
        a = p["attributes"]
        fam = p["productFamily"]
        inst = {"ComputeSavingsPlans": "CSP", "EC2InstanceSavingsPlans": "ISP"}.get(fam)
        if inst:
            plans[p["sku"]] = (inst, a.get("purchaseTerm"), a.get("purchaseOption"), a.get("instanceType", ""))
with open(sp_json, "rb") as f:
    for t in ijson.items(f, "terms.savingsPlan.item"):
        plan = plans.get(t["sku"])
        if not plan:
            continue
        inst, term, pay, isp_family = plan
        for rate in t["rates"]:
            if rate.get("discountedOperation") != "RunInstances":
                continue
            m = USAGE_RE.match(rate.get("discountedUsageType", ""))
            if not m:
                continue
            itype = m.group(2)
            if inst == "ISP" and itype.split(".")[0] != isp_family:
                continue
            price = float(rate["discountedRate"]["price"])
            rows.append([region, itype, inst, term, pay, "", 0.0, price, price])

with open(out_path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["region", "instance_type", "instrument", "term", "payment", "offering_class", "upfront", "hourly", "effective_hourly"])
    w.writerows(rows)
print(region, len(rows), file=sys.stderr)
