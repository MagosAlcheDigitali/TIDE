"""Steady full-pipe Manning reference with observed fixed-head boundaries.

Research fixtures only. The analytical calculation shares Manning friction
with SWMM; agreement is not independent physical validation or calibration.
"""
import argparse
import csv
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
from common import ROOT, NATIVE, scratch
from drain import LOCK, library

HORIZON = 1980
TAIL = 60
DIAMETER, LENGTH, ROUGHNESS = 0.3, 10.0, 0.013
DOWN_HEAD = 1.8
DELTAS = (-0.4, -0.1, 0.0, 0.1, 0.4)
HEAD_TOLERANCE = 1e-9
FLOW_STABILITY_TOLERANCE = 1e-8
FLOW_RELATIVE_TOLERANCE = 0.001
CONTINUITY_PERCENT = 0.1
# EPA SWMM 5.2.4 public swmm5.h property identifiers.
SYSTEM_FLOW_UNITS, CMS = 8, 3
NODE_HEAD, LINK_FLOW, LINK_DEPTH = 304, 410, 411


def manning_flow(head_difference, diameter=DIAMETER, length=LENGTH, roughness=ROUGHNESS):
    values = (head_difference, diameter, length, roughness)
    if not all(map(math.isfinite, values)) or min(diameter, length, roughness) <= 0:
        raise ValueError("Use finite head difference and positive pipe dimensions/roughness")
    area = math.pi * diameter ** 2 / 4
    conductance = area * (diameter / 4) ** (2 / 3) / roughness
    return math.copysign(conductance * math.sqrt(abs(head_difference) / length), head_difference)


def validate_control(up, down, step):
    if (not all(map(math.isfinite, (up, down))) or step not in (0.5, 0.25, 0.125)
            or min(up, down) <= 1.0 + DIAMETER or max(up, down) >= 4.0):
        raise ValueError("Fixed heads must submerge both pipes and stay below the junction rim")


def deck(up, down, step, initialization="analytic"):
    validate_control(up, down, step)
    if initialization not in ("analytic", "at-rest"):
        raise ValueError("Unsupported initialization")
    q = manning_flow(up - down) if initialization == "analytic" else 0.0
    initial_depth = (up + down) / 2 - 1.0
    return f"""[TITLE]
TIDE synthetic fixed-head full-pipe Manning reference
[OPTIONS]
FLOW_UNITS CMS
FLOW_ROUTING DYNWAVE
LINK_OFFSETS DEPTH
START_DATE 01/01/2025
START_TIME 00:00:00
END_DATE 01/01/2025
END_TIME 00:34:00
REPORT_STEP 00:01:00
ROUTING_STEP {step}
VARIABLE_STEP 0
MIN_SURFAREA 1.35
MIN_SLOPE 0
MAX_TRIALS 28
HEAD_TOLERANCE 0.00005
ALLOW_PONDING NO
[REPORT]
INPUT NO
CONTROLS NO
NODES NONE
LINKS NONE
[JUNCTIONS]
C 1 3 {initial_depth:.17g} 0 0
[OUTFALLS]
U 0.9 FIXED {up:.17g} NO
D 0.9 FIXED {down:.17g} NO
[CONDUITS]
PU C U {LENGTH / 2:.17g} {ROUGHNESS:.17g} 0 0 {-q:.17g} 0
PD C D {LENGTH / 2:.17g} {ROUGHNESS:.17g} 0 0 {q:.17g} 0
[XSECTIONS]
PU CIRCULAR {DIAMETER:.17g} 0 0 0 1
PD CIRCULAR {DIAMETER:.17g} 0 0 0 1
"""


def run(code, up, down, step):
    validate_control(up, down, step)
    expected = manning_flow(up - down)
    with LOCK, scratch() as folder:
        folder = Path(folder)
        inp, rpt, out = (folder / name for name in ("reference.inp", "reference.rpt", "reference.out"))
        inp.write_text(code, encoding="ascii")
        dll = library()
        if dll.swmm_getVersion() != 52004:
            raise RuntimeError("Use the released SWMM 5.2.4 engine")
        opened = running = False
        rows = []
        maximum_boundary_error = 0.0

        def check(rc):
            if rc:
                msg = ct.create_string_buffer(512)
                dll.swmm_getError(msg, 512)
                raise RuntimeError("SWMM " + str(rc) + " " + msg.value.decode(errors="replace"))

        try:
            opened = True
            check(dll.swmm_open(*(os.fsencode(os.path.relpath(p)) for p in (inp, rpt, out))))
            check(dll.swmm_start(0))
            running = True
            nodes = [dll.swmm_getIndex(2, name) for name in (b"U", b"C", b"D")]
            links = [dll.swmm_getIndex(3, name) for name in (b"PU", b"PD")]
            if min(nodes + links) < 0:
                raise RuntimeError("Missing reference nodes or pipes")
            time = ct.c_double()
            get = dll.swmm_getValue
            if get(SYSTEM_FLOW_UNITS, 0) != CMS:
                raise ValueError("Reference requires observed CMS/SI units")
            initial = dict(nodeHeadsM=[get(NODE_HEAD, i) for i in nodes],
                           pipeDepthsM=[get(LINK_DEPTH, i) for i in links],
                           pipeFlowsCms=[get(LINK_FLOW, i) for i in links])
            if not all(math.isfinite(value) for values in initial.values() for value in values):
                raise RuntimeError("Nonfinite reference initial state")
            maximum_boundary_error = max(abs(initial["nodeHeadsM"][0] - up),
                                         abs(initial["nodeHeadsM"][2] - down))
            if maximum_boundary_error > HEAD_TOLERANCE:
                raise ValueError("Observed SWMM boundary heads differ from requested controls")
            for k in range(1, round(HORIZON / step) + 1):
                check(dll.swmm_step(ct.byref(time)))
                seconds = time.value * 86400
                row = [seconds, *(get(NODE_HEAD, i) for i in nodes),
                       *(get(LINK_FLOW, i) for i in links), *(get(LINK_DEPTH, i) for i in links)]
                if not all(map(math.isfinite, [seconds, *row])) or abs(seconds - k * step) > 1e-7:
                    raise RuntimeError("Nonfinite reference trace or unexpected clock")
                error = max(abs(row[1] - up), abs(row[3] - down))
                maximum_boundary_error = max(maximum_boundary_error, error)
                if error > HEAD_TOLERANCE:
                    raise ValueError("Observed SWMM boundary heads differ from requested controls")
                rows.append(row)
            warnings = dll.swmm_getWarnings()
            check(dll.swmm_end())
            running = False
            rain, water, quality = ct.c_float(), ct.c_float(), ct.c_float()
            check(dll.swmm_getMassBalErr(ct.byref(rain), ct.byref(water), ct.byref(quality)))
            if not math.isfinite(water.value):
                raise RuntimeError("Nonfinite reference continuity error")
        finally:
            try:
                if running:
                    dll.swmm_end()
            finally:
                if opened:
                    dll.swmm_close()
        text = rpt.read_text(errors="replace")
    tail = [row for row in rows if row[0] > HORIZON - TAIL]
    observed = math.fsum(row[5] for row in tail) / len(tail)
    spread = max(row[5] for row in tail) - min(row[5] for row in tail)
    junction_gap = max(abs(row[4] + row[5]) for row in tail)
    depth_error = max(abs(v - DIAMETER) for row in tail for v in row[6:8])
    flow_error = observed - expected
    relative = abs(flow_error / expected) if expected else None
    agreement = relative <= FLOW_RELATIVE_TOLERANCE if expected else abs(flow_error) <= FLOW_STABILITY_TOLERANCE
    stable = spread <= FLOW_STABILITY_TOLERANCE and junction_gap <= FLOW_STABILITY_TOLERANCE
    full = depth_error <= HEAD_TOLERANCE
    full_initially = max(abs(depth - DIAMETER) for depth in initial["pipeDepthsM"]) <= HEAD_TOLERANCE
    continuity = abs(water.value) < CONTINUITY_PERCENT
    result = dict(upHeadM=up, downHeadM=down, headDifferenceM=up-down, stepSeconds=step,
                  requestedEndSeconds=HORIZON, observedEndSeconds=rows[-1][0],
                  analyticalFlowCms=expected, observedTailMeanFlowCms=observed,
                  relativeFlowErrorPercent=relative * 100 if relative is not None else None,
                  absoluteFlowErrorCms=abs(flow_error), maximumBoundaryHeadErrorM=maximum_boundary_error,
                  tailFlowRangeCms=spread, tailJunctionImbalanceCms=junction_gap,
                  tailPipeDepthErrorM=depth_error, continuityErrorPercent=float(water.value),
                  initialState=initial,
                  warnings=warnings, analyticalAgreement=bool(agreement), steady=stable,
                  fullyPressurized=full, initiallyFull=full_initially, passedContinuity=continuity,
                  referenceChecksPassed=bool(agreement and stable and full and full_initially and continuity and warnings == 0))
    return result, rows, text


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".work/head-reference")
    parser.add_argument("--initialization", choices=("analytic", "at-rest", "both"), default="both")
    opt = parser.parse_args()
    output = opt.output.resolve()
    if output == (ROOT / ".work").resolve() or not output.is_relative_to((ROOT / ".work").resolve()):
        parser.error("output must be a new directory under hong-kong/v6/.work")
    output.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__).resolve(), ROOT / "app/drain.py", NATIVE / "swmm5.dll", ROOT / "reports/city/wave-check.json"]
    report = dict(scope="Steady full-pipe Manning limiting cases; no independent field or transient validation",
                  horizonSeconds=HORIZON, tailSeconds=TAIL, geometry=dict(diameterM=DIAMETER, totalLengthM=LENGTH, roughness=ROUGHNESS),
                  criteria=dict(boundaryHeadM=HEAD_TOLERANCE, steadyFlowCms=FLOW_STABILITY_TOLERANCE,
                                relativeFlow=FLOW_RELATIVE_TOLERANCE, continuityPercent=CONTINUITY_PERCENT),
                  sources={p.relative_to(ROOT).as_posix(): digest(p) for p in sources}, runs=[])
    modes = ("analytic", "at-rest") if opt.initialization == "both" else (opt.initialization,)
    for mode, i, difference, step in ((mode, i, difference, step) for mode in modes
                                    for i, difference in enumerate(DELTAS) for step in (0.5, 0.25, 0.125)):
        up, down = DOWN_HEAD + difference, DOWN_HEAD
        code = deck(up, down, step, mode)
        result, rows, text = run(code, up, down, step)
        result["initialization"] = mode
        report["runs"].append(result)
        tag = f"{mode}-head-{i}-step-{step:g}"
        (output / (tag + ".inp")).write_text(code, encoding="ascii")
        (output / (tag + ".rpt")).write_text(text, encoding="utf8")
        with (output / (tag + ".csv")).open("w", newline="", encoding="utf8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["seconds", "upHeadM", "junctionHeadM", "downHeadM", "upPipeFlowCms", "downPipeFlowCms", "upPipeDepthM", "downPipeDepthM"])
            writer.writerows(rows)
    if any(digest(p) != report["sources"][p.relative_to(ROOT).as_posix()] for p in sources):
        raise RuntimeError("Source or frozen evidence changed during reference study")
    report["sourcesUnchanged"] = True
    (output / "result.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps(dict(runs=len(report["runs"]), referenceChecksPassed=sum(r["referenceChecksPassed"] for r in report["runs"]),
                          maximumRelativeFlowErrorPercent=max(r["relativeFlowErrorPercent"] or 0 for r in report["runs"]),
                          output=str(output), sourcesUnchanged=True)))


if __name__ == "__main__":
    main()
