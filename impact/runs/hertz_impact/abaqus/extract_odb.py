"""Extract the contact-force and energy histories from an Abaqus/Explicit .odb to CSV.

Run on the Windows VM, in the folder with the .odb:
    abaqus python extract_odb.py exp_<job>.odb

Writes exp_<job>_history.csv with columns
    time, contact_force, ALLKE, ALLIE, ALLAE, ALLWK, ETOTAL
The contact force is the normal force of the ball-on-glass contact pair (CFN
magnitude). For axisymmetric models Abaqus reports it for the full 360 degrees.
Written for the Python 3 interpreter shipped with Abaqus 2024 and later.
"""
import csv
import math
import sys

from odbAccess import openOdb

ENERGIES = ["ALLKE", "ALLIE", "ALLAE", "ALLWK", "ETOTAL"]


def main(path):
    odb = openOdb(path, readOnly=True)
    step = odb.steps[list(odb.steps.keys())[-1]]
    series = {}
    print("History regions and outputs found:")
    for rname, region in step.historyRegions.items():
        for key, out in region.historyOutputs.items():
            print("  %-40s %s" % (rname[:40], key))
            series[key] = out.data
    # contact force: prefer the magnitude CFNM, else combine the components
    cfn_keys = [k for k in series if k.startswith("CFN")]
    mag = [k for k in cfn_keys if k.startswith("CFNM")]
    if mag:
        t = [p[0] for p in series[mag[0]]]
        F = [p[1] for p in series[mag[0]]]
    elif cfn_keys:
        comps = [k for k in cfn_keys if k[3:4] in ("1", "2", "3")]
        t = [p[0] for p in series[comps[0]]]
        F = [math.sqrt(sum(series[k][i][1] ** 2 for k in comps)) for i in range(len(t))]
    else:
        sys.exit("no CFN history output in %s" % path)
    energy = {}
    for name in ENERGIES:
        k = [key for key in series if key.split()[0] == name]
        energy[name] = dict(series[k[0]]) if k else {}
    out = path.replace(".odb", "_history.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time", "contact_force"] + ENERGIES)
        for ti, Fi in zip(t, F):
            w.writerow([repr(ti), repr(Fi)] + [repr(energy[n].get(ti, float("nan"))) for n in ENERGIES])
    print("Wrote %s (%d points, peak contact force %.4g)" % (out, len(t), max(F)))
    odb.close()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: abaqus python extract_odb.py <job>.odb")
    main(sys.argv[1])
