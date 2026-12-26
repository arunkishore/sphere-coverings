"""Certify every row of coverings.csv, and check that each radius is refused when lowered by 0.0000001 degrees.
usage: python3 check_all.py"""
import csv
import os
import sys
from decimal import Decimal

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "code"))
import certify
import verify2

bad = 0
for row in csv.DictReader(open(os.path.join(here, "coverings.csv"))):
    path, bound = os.path.join(here, row["file"]), row["radius_deg"]
    accepted = certify.certify(path, bound)[0]
    refused = not certify.certify(path, str(Decimal(bound) - Decimal("0.0000001")))[0]
    second = verify2.radius(verify2.read(path))[0]          # no triangles, shares no code
    agrees = 0 <= float(bound) - second < 1.01e-7
    good = accepted and refused and agrees
    bad += not good
    print(f"N={row['N']:>3} {bound} {'ok' if good else 'FAILED'}  second program: {second:.10f}")
print("all rows pass" if not bad else f"{bad} rows FAILED")
sys.exit(bool(bad))
