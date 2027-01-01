"""Report the Python quick start or compare it with a fresh MATLAB reference.

Run make_readme_figures in the MATLAB code folder to create
output/quickstart_matlab_reference.mat. From the python folder, run
python docs/validation/quickstart_vs_matlab.py --output FOLDER --matlab-reference PATH_TO_MAT.
Use --parallel to match a parallel Python fit. --save-python writes that table as CSV.
"""

import argparse
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import subepipredict as sp
from subepipredict.io import scalar
from subepipredict.search import unique_rows_stable
from subepipredict.make_readme_figures import quickstart_fit

COLUMNS = ("rank", "components", "onset_threshold", "AICc", "component", "r", "p", "a", "K", "alpha")
PYTHON_REFERENCE = HERE / "quickstart_python_m5.csv"


def component_table(screen, ranks):
    """Unpack the screen's per-model vector in MATLAB order."""
    ranking, keep = unique_rows_stable(screen.RMSES)
    if len(ranking) < ranks:
        raise ValueError("The comparison requires every requested rank.")
    rows = []
    for idx in range(ranks):
        count, threshold, aicc = ranking[idx, :3]
        count = int(count)
        params = screen.PS[keep[idx]]
        for j in range(count):
            rows.append([idx + 1, count, threshold, aicc, j + 1, params[j], params[count + j],
                         params[2 * count + j], params[3 * count + j], params[4 * count]])
    return np.asarray(rows, dtype=float)


def compare(python, matlab):
    ok = True
    print("Rank  Components (Py / MATLAB)   Threshold (Py / MATLAB)       AICc (Py / MATLAB)    Delta AICc (Py - MATLAB)")
    for rank in np.union1d(python[:, 0], matlab[:, 0]):
        py = python[python[:, 0] == rank]
        ma = matlab[matlab[:, 0] == rank]
        if not len(py) or not len(ma):
            print(f"Rank {rank:.0f} present in only one fit")
            ok = False
            continue
        a, b = py[0], ma[0]
        print(f"{rank:4.0f}        {a[1]:.0f} / {b[1]:.0f}                {a[2]:.4f} / {b[2]:.4f}"
              f"          {a[3]:.6f} / {b[3]:.6f}      {a[3]-b[3]:+.6f}")
        same_model = len(py) == len(ma) and a[1] == b[1] and abs(a[2] - b[2]) <= 1e-4
        if not same_model:
            print("      Different component count or onset threshold at this rank.")
            ok = False
            continue
        if abs(a[3] - b[3]) > 0.001:
            ok = False
        if rank == 1:
            for j, (prow, mrow) in enumerate(zip(py, ma), start=1):
                for col, label in enumerate(COLUMNS[5:], start=5):
                    if label == "alpha" and j > 1:
                        continue
                    estimate_agrees = np.isclose(prow[col], mrow[col], atol=1e-8, rtol=0.002)
                    status = "" if estimate_agrees else "  outside tolerance"
                    print(f"      {label}[{j}] Python {prow[col]:.8g}, MATLAB {mrow[col]:.8g}{status}")
                    ok = ok and bool(estimate_agrees)
    print("Within comparison tolerances." if ok else "One or more differences exceed the comparison tolerances.")
    return ok


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="use a Python fit in this folder, fitting if needed")
    parser.add_argument("--parallel", action="store_true", help="use a parallel Python fit with --output")
    parser.add_argument("--save-python", type=Path, help="write the Python reference table to this path")
    parser.add_argument("--matlab-reference", type=Path, help="quickstart_matlab_reference.mat from MATLAB")
    args = parser.parse_args()
    opts = sp.options()
    signature = sp.subepidemicFitSignature()
    if args.output:
        names = quickstart_fit(args.output, args.parallel)
        python = component_table(sp.load_mat(names.abc_mat()), opts.topmodelsx)
    else:
        if signature.fitRevision != "m5":
            parser.error("The bundled table is revision m5. Supply --output to use a current Python fit.")
        python = np.loadtxt(PYTHON_REFERENCE, delimiter=",", skiprows=1, ndmin=2)
    if args.save_python:
        np.savetxt(args.save_python, python, delimiter=",", header=",".join(COLUMNS), comments="", fmt="%.17g")
    if not args.matlab_reference:
        for row in python[python[:, 4] == 1]:
            print(f"Python rank {row[0]:.0f}: components {row[1]:.0f}, threshold {row[2]:.4f}, AICc {row[3]:.6f}")
        print("Supply --matlab-reference to compare the MATLAB run.")
        return 0
    matlab = sp.load_mat(str(args.matlab_reference))
    expected = {"rngSeed": 1, "area": 52, "B": opts.B, "starts": opts.numstartpoints, "flag": opts.flag1}
    if (matlab.get("fitRevision") != signature.fitRevision or matlab.get("origin") != "05-11-2020"
            or any(k not in matlab or scalar(matlab[k]) != value for k, value in expected.items())):
        parser.error("MATLAB reference revision or quick-start settings differ. Run make_readme_figures.")
    if matlab.RMSES.shape[0] != opts.topmodelsx:
        parser.error("MATLAB reference contains a different number of ranks.")
    return 0 if compare(python, component_table(matlab, opts.topmodelsx)) else 1


if __name__ == "__main__":
    sys.exit(main())
