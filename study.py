"""GSE85034 validation, retaining only the frozen two-probe observations."""
from collections import Counter, defaultdict
import gzip
import hashlib
import itertools
import json
import math
import re
import statistics

from scipy.stats import t

PROBES = ("ILMN_1745788", "ILMN_2088437")
VISITS = {"LS": "0", "WK1": "1", "WK16": "16"}

def require(ok, message):
    if not ok:
        raise ValueError(message)


def fingerprint(rows, expected):
    payload = json.dumps(sorted(rows), separators=(",", ":")).encode()
    require(hashlib.sha256(payload).hexdigest() == expected,
            "Reconstructed records differ from the frozen study")


def annotations(path):
    with gzip.open(path, "rt", encoding="utf8", errors="replace") as f:
        header = next(line for line in f if line.startswith("ID\t")).rstrip().split("\t")
        indices = [header.index(k) for k in ("Gene symbol", "Gene ID", "GenBank Accession")]
        found = []
        for line in f:
            if line.partition("\t")[0] in PROBES:
                fields = line.rstrip("\n").split("\t")
                require([fields[j] for j in indices] == ["CX3CR1", "1524", "NM_001337"],
                        "Probe annotation changed")
                found.append(fields[0])
    require(sorted(found) == list(PROBES), "Missing or duplicate probe")


def identity(fields):
    title, = fields["!Sample_title"]
    match = re.fullmatch(r"Subject\s+(\d+)\s+(.+)", title)
    require(match and fields["!Sample_platform_id"] == ["GPL10558"]
            and fields["!Sample_source_name_ch1"] == ["Skin Tissue Biopsy"]
            and fields["#VALUE"] == ["quantile normalized"]
            and fields["!Sample_series_id"] == ["GSE85034"], "Wrong platform, tissue, study or scale")
    donor, timepoint = match.groups()
    attrs = [x.split(": ", 1) for x in fields["!Sample_characteristics_ch1"]]
    data = dict(attrs)
    require(len(attrs) == len(data) and data["tissue"] == "Skin Tissue"
            and data["treatment"] in {"ADA", "MTX"}
            and timepoint.replace(" ", "") == data["timepoint"].replace(" ", ""),
            "Inconsistent treatment, tissue or visit metadata")
    return donor, data["treatment"], timepoint.replace(" ", "")


def measurements(f, selected):
    head = next(f).rstrip().split("\t")
    require(head[:2] == ["ID_REF", "VALUE"], "Wrong sample table")
    j, = [i for i, k in enumerate(head) if k.startswith("Detect.Pval")]
    found = {}
    for line in f:
        if line.startswith("!sample_table_end"):
            require(not selected or set(found) == set(PROBES), "Missing probe")
            return found
        if selected and line.startswith(PROBES):
            fields = line.rstrip().split("\t")
            probe, value, detect = fields[0], float(fields[1]), float(fields[j])
            require(probe in PROBES and probe not in found and math.isfinite(value) and 0 <= detect <= 1,
                    "Invalid or repeated probe value")
            found[probe] = (value, detect)
    raise ValueError("Truncated sample table")


def read_family(path, progress):
    seen, roster, data, rows, treatment = set(), Counter(), defaultdict(dict), [], {}
    with gzip.open(path, "rt", encoding="utf8", errors="replace") as f:
        for line in f:
            if not line.startswith("^SAMPLE = "):
                continue
            gsm = line.split(" = ")[1].strip()
            require(gsm not in seen, "Repeated sample")
            seen.add(gsm)
            fields = defaultdict(list)
            for header in f:
                if header.startswith("!sample_table_begin"):
                    break
                key, _, value = header.partition(" = ")
                fields[key].append(value.strip())
            donor, drug, visit = identity(fields)
            require(treatment.setdefault(donor, drug) == drug, "Treatment mismatch within donor")
            roster[drug, visit] += 1
            eligible = drug == "ADA" and visit in VISITS
            values = measurements(f, eligible)
            if eligible:
                week = VISITS[visit]
                require(week not in data[donor], "Repeated donor visit")
                data[donor][week] = values
                rows.extend([gsm, donor, week, p, *v] for p, v in values.items())
            if len(seen) % 20 == 0:
                progress(.1+.7*len(seen)/179, f"Checked {len(seen)} of 179 sample tables")
    require(len(seen) == 179 and len(data) == 15 and all({"0", "1"} <= set(x) for x in data.values()),
            "Primary roster changed")
    fingerprint(rows, "63520a797b402ecd8a4ec88fb05736a47bb2584a4a83ab7b023954acc25567b6")
    ada = sum(count for (drug, _), count in roster.items() if drug == "ADA")
    summary = dict(all_arrays=len(seen), other_treatment=len(seen)-ada, adalimumab_arrays=ada,
                   excluded_nonlesional_baseline=roster["ADA", "NL"],
                   excluded_week_2_or_4=roster["ADA", "WK2"]+roster["ADA", "WK4"],
                   selected_arrays=len(rows)//2, pairs=len(data), triplets=roster["ADA", "WK16"],
                   week_12_arrays=roster["ADA", "WK12"]+roster["MTX", "WK12"])
    return data, summary


def paired(values):
    n = len(values)
    point, sd = statistics.mean(values), statistics.stdev(values)
    se = sd/math.sqrt(n)
    require(se > 0, "Constant changes")
    radius = float(t.ppf(.975, n-1))*se
    extreme = sum(abs(math.fsum(x*s for x, s in zip(values, signs))) >= abs(math.fsum(values))-1e-12
                  for signs in itertools.product((-1, 1), repeat=n))
    return dict(n=n, mean=point, sd=sd, ci95=[point-radius, point+radius],
                p_increase=float(t.sf(point/se, n-1)), p_two_sided=float(2*t.sf(abs(point/se), n-1)),
                positive=sum(x > 0 for x in values), zero=values.count(0),
                sign_flip_p_two_sided=extreme/(2**n))


def decision(usable, primary):
    if not usable:
        return "blocked for target detectability", "uninterpretable"
    lo, hi = primary["score"]["ci95"]
    consistent = all(primary["per_probe"][p]["mean"] > 0 for p in usable)
    direction = "rose" if lo > 0 and consistent else "decreased" if hi < 0 else "uncertain"
    if hi < .35:
        return "weakened", direction
    if lo > 0 and primary["score"]["mean"] >= .35 and consistent:
        return "supported", direction
    return "inconclusive", direction


def run(files, progress):
    annotations(files["GPL10558.annot.gz"])
    progress(.1, "Verified both GPL10558 target annotations")
    data, roster = read_family(files["GSE85034_family.soft.gz"], progress)
    detected = {p: {v: sum(d[v][p][1] < .05 for d in data.values() if v in d)
                    for v in VISITS.values()} for p in PROBES}
    usable = [p for p in PROBES if min(detected[p]["0"], detected[p]["1"]) >= 8]
    chosen = usable or PROBES
    estimates = {}
    for i, (left, right) in enumerate([("1", "0"), ("16", "1"), ("16", "0")], 1):
        group = [d for d in data.values() if left in d and right in d]
        changes = {p: [d[left][p][0]-d[right][p][0] for d in group] for p in PROBES}
        score = [statistics.mean(pair) for pair in zip(*(changes[p] for p in chosen), strict=True)]
        per_probe = {p: paired(x) for p, x in changes.items()}
        key = f"w{left}_minus_w{right}"
        estimates[key] = dict(score=paired(score), per_probe=per_probe)
        if i == 1:
            pairs = list(zip(*changes.values(), strict=True))
            diff = paired([y-x for x, y in pairs])
            extra = dict(both_up=sum(min(x, y) > 0 for x, y in pairs),
                         composite_up=estimates[key]["score"]["positive"],
                         probe_means=[per_probe[p]["mean"] for p in PROBES],
                         mean_probe_difference=diff["mean"], exploratory_95CI=diff["ci95"])
        progress(.79+.07*i, f"Calculated donor contrasts for week {left} minus week {right}")
    verdict, direction = decision(usable, estimates["w1_minus_w0"])
    return dict(scale="deposited quantile-normalized array intensity units", roster=roster,
                detectability_p_lt_0_05=detected, eligible_probes=usable,
                primary_verdict=verdict, primary_direction=direction, estimates=estimates,
                late_detectability_pass=bool(usable) and all(detected[p]["16"] >= 7 for p in usable),
                week_16_status="exploratory", exploratory_probe_difference=extra)
