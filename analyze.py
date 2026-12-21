"""Recompute the Green Bank comparisons from derived measurements."""
import csv
import json
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median


def load(table):
    path = Path(__file__).resolve().parent / "data" / (table + ".csv")
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def census(rows):
    counts = Counter()
    groups = defaultdict(Counter)
    sessions = defaultdict(Counter)
    for r in rows:
        n = int(r["scans"])
        sign = r["star_sign"]
        block = sessions[r["session"]]
        block[sign] += n
        block[sign + "_offset"] += n * int(r["offset"])
        counts["scans"] += n
        counts["matched"] += n * (r["offset_in_pair"] != "unmatched")
        counts["separated"] += n * int(r["pair_separated"])
        counts["both_offset_close_pair"] += n * (
            r["offset_in_pair"] == "both" and not int(r["pair_separated"]))
        for key in (sign, sign + "_" + r["band"]):
            groups[key]["total"] += n
            groups[key]["offset"] += n * int(r["offset"])
        if sign == "negative" and int(r["offset"]):
            counts[r["class30"]] += n
    rates = {k: v["offset"] / v["total"] for k, v in groups.items()}
    difference = 100 * (rates["negative"] - rates["nonnegative"])
    omitted = []
    for block in sessions.values():
        fractions = []
        for sign in ("negative", "nonnegative"):
            remaining = groups[sign]["total"] - block[sign]
            displaced = groups[sign]["offset"] - block[sign + "_offset"]
            fractions.append(displaced / remaining)
        omitted.append(100 * (fractions[0] - fractions[1]))
    return dict(counts, groups=groups, difference_percentage_points=difference,
                sessions=len(sessions),
                leave_one_session_out_range=[min(omitted), max(omitted)])


def residual_mas(row):
    # For -D-f/3600 with D>=1 and nonzero seconds, packing produces
    # -D+(f-2440)/3600 degrees. Positive inputs are copied directly.
    expected = 0.0
    if row["native_sign"] == "negative":
        f = float(row["tail_arcsec"])
        if not (0 < f < 3600 and f % 60 != 0):
            raise ValueError("outside the nonzero-seconds case")
        expected = 2 * f - 2440
    return 1000 * (float(row["dec_change_arcsec"]) - expected)


def products(rows):
    summary = {}
    for sign in ("negative", "positive"):
        part = [r for r in rows if r["native_sign"] == sign]
        residuals = [abs(residual_mas(r)) for r in part]
        correction = [abs(float(r["correction_hz_GHz"])) for r in part]
        summary[sign] = dict(
            files=len(part), hips=len({r["hip"] for r in part}),
            within_1_mas=sum(x <= 1 for x in residuals),
            max_abs_mas=max(residuals),
            separated=sum(float(r["sep_arcsec"]) > 600 for r in part),
            median_abs_hz_per_GHz=median(correction),
            max_abs_hz_per_GHz=max(correction),
            max_change_300s=max(abs(float(r["change_300s_hz_GHz"])) for r in part))
    return summary


def contrast(row):
    # Subtract at the decimal precision of the table before testing 0.10.
    return float(Decimal(str(row["r_H"])) - Decimal(str(row["r_S"])))


def classify(row):
    if (float(row["kept_fraction"]) < 0.8 or int(row["channels"]) < 120
            or int(row["spikes"]) > 10):
        return "excluded"
    delta = contrast(row)
    if (float(row["similarity"]) < 0.90
            and max(float(row["r_H"]), float(row["r_S"])) >= 0.80
            and abs(delta) >= 0.10
            and int(row["thirds"]) >= 2 and row["stable"] == "1"
            and abs(int(row["lag"])) <= 3):
        return "H" if delta > 0 else "S"
    return "inconclusive"


def spectra(rows):
    decisions = Counter(classify(r) for r in rows)
    usable = [r for r in rows if classify(r) != "excluded"]
    result = {k: decisions[k] for k in ("excluded", "H", "S", "inconclusive")}
    result.update(selected=len(rows), usable=len(usable))
    if usable:
        deltas = [contrast(r) for r in usable]
        result.update(
            hips=len({r["hip"] for r in usable}),
            sessions=len({r["session"] for r in usable}),
            prefer_H=sum(d > 0 for d in deltas),
            prefer_S=sum(d < 0 for d in deltas),
            median_H=median(float(r["r_H"]) for r in usable),
            median_S=median(float(r["r_S"]) for r in usable),
            median_delta=median(deltas), minimum_delta=min(deltas),
            free_prefer_H=sum(float(r["free_H"]) > float(r["free_S"]) for r in usable),
            free_prefer_S=sum(float(r["free_S"]) > float(r["free_H"]) for r in usable),
            fixed_H_above_S_bound=sum(
                float(r["fixed_H"]) > float(r["bound_S"]) for r in usable),
            free_H_above_S_bound=sum(
                float(r["free_H"]) > float(r["bound_S"]) for r in usable))
    return result


def travel(row, model, az_speed):
    return max(float(row[model + "_az"]) / az_speed,
               float(row[model + "_el"]) / (az_speed / 2))


def timing(rows, az_speed=0.6, overhead=None):
    ref = [r for r in rows if r["group"] == "reference"]
    if overhead is None:
        overhead = median(float(r["excess_s"]) - travel(r, "star", az_speed)
                          for r in ref)
    errors = defaultdict(list)
    for row in rows:
        if row["group"] == "reference":
            continue
        observed = float(row["excess_s"]) - overhead
        star, mixed = (travel(row, m, az_speed) for m in ("star", "mixed"))
        error = abs(observed - mixed), abs(observed - star)
        errors["all"].append(error)
        if abs(mixed - star) >= 30:
            errors["separated"].append(error)
        if row["group"] == "both":
            errors["both"].append(error)
    result = dict(reference=len(ref), overhead_s=overhead)
    for group, pairs in errors.items():
        result[group] = dict(
            moves=len(pairs), mixed_wins=sum(m < s for m, s in pairs),
            mixed_median_abs_s=median(m for m, s in pairs),
            star_median_abs_s=median(s for m, s in pairs))
    return result


def report():
    groups = defaultdict(list)
    for row in load("spectra"):
        groups[row["cohort"]].append(row)
    return dict(census=census(load("census")), products=products(load("products")),
                spectra={name: spectra(sample) for name, sample in groups.items()},
                timing=timing(load("timing")))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, sort_keys=True, allow_nan=False))
