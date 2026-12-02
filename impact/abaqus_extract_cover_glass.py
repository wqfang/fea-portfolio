"""Extract the cover-glass drop results from an Abaqus/Explicit .odb to two CSV files.

Run on the Windows VM, in the folder with the .odb:
    abaqus python extract_cover_glass.py <job>.odb

Writes
    <job>_history.csv   time, contact force (CFN magnitude, quarter model), ball U3 and
                        V3, glass back-centre U3, ALLKE, ALLIE, ALLAE, ALLVD, ALLWK, ETOTAL
    <job>_stress.csv    frame time, maximum principal stress over the glass at the
                        bottom (back face) section point, and in the element at the centre
Written for the Python 3 interpreter shipped with Abaqus 2024 and later.
"""
import csv
import math
import sys

from abaqusConstants import MAX_PRINCIPAL
from odbAccess import openOdb

ENERGIES = ["ALLKE", "ALLIE", "ALLAE", "ALLVD", "ALLWK", "ETOTAL"]


def histories(step):
    series = {}
    print("History outputs found:")
    for rname, region in step.historyRegions.items():
        for key, out in region.historyOutputs.items():
            print("  %-45s %s" % (rname[:45], key))
            series[(rname, key)] = out.data
    return series


def pick(series, key, region_hint=""):
    for (rname, k), data in series.items():
        if k.split()[0] == key and region_hint.upper() in rname.upper():
            return dict(data)
    return {}


def main(path):
    odb = openOdb(path, readOnly=True)
    step = odb.steps[list(odb.steps.keys())[-1]]
    series = histories(step)
    cfn = [(k, d) for (r, k), d in series.items() if k.startswith("CFN")]
    mag = [d for k, d in cfn if k.startswith("CFNM")]
    if mag:
        force = dict(mag[0])
    else:
        comps = [dict(d) for k, d in cfn if k[3:4] in ("1", "2", "3")]
        force = {t: math.sqrt(sum(c[t] ** 2 for c in comps)) for t in comps[0]}
    # node history regions are named "Node PART-1-1.<label>"; the ball's reference node is
    # the one with V3, the glass back centre the other one with U3
    node_regions = [r for r in step.historyRegions.keys() if r.startswith("Node")]
    u3 = {r: dict(step.historyRegions[r].historyOutputs["U3"].data) for r in node_regions
          if "U3" in step.historyRegions[r].historyOutputs.keys()}
    v3 = {r: dict(step.historyRegions[r].historyOutputs["V3"].data) for r in node_regions
          if "V3" in step.historyRegions[r].historyOutputs.keys()}
    ball_region = list(v3)[0] if v3 else None
    back_region = [r for r in u3 if r != ball_region]
    energy = {n: pick(series, n) for n in ENERGIES}
    times = sorted(force)
    out = path.replace(".odb", "_history.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time", "contact_force_quarter", "ball_U3", "ball_V3", "back_centre_U3"] + ENERGIES)
        for t in times:
            w.writerow([repr(t), repr(force[t]),
                        repr(u3[ball_region].get(t, float("nan"))) if ball_region else "nan",
                        repr(v3[ball_region].get(t, float("nan"))) if ball_region else "nan",
                        repr(u3[back_region[0]].get(t, float("nan"))) if back_region else "nan"]
                       + [repr(energy[n].get(t, float("nan"))) for n in ENERGIES])
    print("Wrote %s (%d points, peak quarter contact force %.4g)" % (out, len(times), max(force.values())))

    # back-face maximum principal stress per frame
    inst = odb.rootAssembly.instances[list(odb.rootAssembly.instances.keys())[0]]
    glass = inst.elementSets["EGLASS"] if "EGLASS" in inst.elementSets.keys() else odb.rootAssembly.elementSets["EGLASS"]
    rows = []
    for fr in step.frames:
        if "S" not in fr.fieldOutputs.keys():
            continue
        S = fr.fieldOutputs["S"].getSubset(region=glass)
        sps = [sp for sp in S.locations[0].sectionPoints] if S.locations else []
        bottom = min(sps, key=lambda sp: sp.number) if sps else None   # section point 1 = SNEG face
        Sb = S.getSubset(sectionPoint=bottom) if bottom is not None else S
        vals = Sb.getScalarField(invariant=MAX_PRINCIPAL).values
        if not vals:
            continue
        smax = max(v.data for v in vals)
        centre = min(vals, key=lambda v: v.elementLabel)   # lowest glass label = element at the centre
        rows.append((fr.frameValue, smax, centre.elementLabel, centre.data))
    out = path.replace(".odb", "_stress.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time", "max_principal_back_max", "centre_element", "max_principal_back_centre_element"])
        for r in rows:
            w.writerow([repr(r[0]), repr(r[1]), r[2], repr(r[3])])
    print("Wrote %s (%d frames, peak back-face max principal %.4g)"
          % (out, len(rows), max(r[1] for r in rows) if rows else float("nan")))
    odb.close()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: abaqus python extract_cover_glass.py <job>.odb")
    main(sys.argv[1])
