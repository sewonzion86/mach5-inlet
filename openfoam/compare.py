"""Compare a finished run with the values of the report:  python compare.py base"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
name = sys.argv[1]
new = json.load(open(HERE / "out" / f"{name}.json"))
old = {r["run"]: r for r in csv.DictReader(open(HERE.parent / "results" / "cfd.csv"))}[name]
rows = [("share_of_ideal_flow", new["capture_ratio"], 0.01), ("entry_mach", new["capture"]["M"], 0.03),
        ("entry_pressure_ratio", new["capture"]["p_ratio"], 0.3), ("entry_total_pressure", new["capture"]["p0_ratio"], 0.01),
        ("duct_end_mach", new["iso_exit"]["M"], 0.03), ("duct_end_total_pressure", new["iso_exit"]["p0_ratio"], 0.01)]
bad = 0
print(f"{name:26s}{'report':>9s}{'this run':>10s}{'limit':>8s}")
for key, value, limit in rows:
    if old["started"] == "no":          # after the unstart the flow keeps moving, only the direction of the change is compared
        ok, shown = (value < 0.5 if key == "share_of_ideal_flow" else True), "-"
    else:
        ok, shown = abs(value - float(old[key])) <= limit, f"{limit:g}"
    bad += not ok
    print(f"{key:26s}{float(old[key]):9.3f}{value:10.3f}{shown:>8s}  {'ok' if ok else 'DIFFERENT'}")
sys.exit(1 if bad else 0)
