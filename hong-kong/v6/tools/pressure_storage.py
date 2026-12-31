"""Isolated full-pipe, quasi-steady Manning model with explicit node storage.

Research only: no pipe inertia, changing pipe volume, surface water or city
integration. Backward Euler conserves the declared lumped storage equation.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

from common import ROOT
# The portable runtime's isolated mode omits the script directory from sys.path.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from head_reference import (DELTAS, DIAMETER, DOWN_HEAD,
                            HORIZON, LENGTH, ROUGHNESS, digest, manning_flow)

STORAGE_AREA = 1.35
REFERENCE_HEAD = 1.0
STEP_BALANCE_TOLERANCE = 1e-10
TOTAL_BALANCE_TOLERANCE = 1e-8
EQUILIBRIUM_HEAD_TOLERANCE = 1e-9
EQUILIBRIUM_FLOW_TOLERANCE = 1e-8


def advance(head, left, right, dt, area=STORAGE_AREA):
    """Return a new head and signed boundary flows; never repair the ledger."""
    if (not all(map(math.isfinite, (head, left, right, dt, area)))
            or min(head, left, right) <= REFERENCE_HEAD + DIAMETER
            or min(dt, area) <= 0):
        raise ValueError("Use finite submerged heads, positive step and storage area")

    def flows(value):
        return (manning_flow(left - value, length=LENGTH / 2),
                manning_flow(value - right, length=LENGTH / 2))

    def residual(value):
        incoming, outgoing = flows(value)
        answer = area * (value - head) - dt * (incoming - outgoing)
        if not math.isfinite(answer):
            raise ValueError("Nonfinite storage residual")
        return answer

    equilibrium = left / 2 + right / 2
    low, high = sorted((head, equilibrium))
    for _ in range(128):
        middle = low / 2 + high / 2
        value = residual(middle)
        if value == 0:
            low = high = middle
            break
        if middle == low or middle == high:
            break
        if value < 0:
            low = middle
        else:
            high = middle
    new_head = min((low, high), key=lambda value: abs(residual(value)))
    incoming, outgoing = flows(new_head)
    balance = area * (new_head - head) - dt * (incoming - outgoing)
    if abs(balance) > STEP_BALANCE_TOLERANCE:
        raise RuntimeError("Storage solve failed its declared step balance")
    return dict(headM=new_head, leftFlowCms=incoming, rightFlowCms=outgoing,
                storageM3=area * (new_head - REFERENCE_HEAD), balanceErrorM3=balance)


def simulate(left, right, dt, initial=1.5, horizon=HORIZON, area=STORAGE_AREA):
    if not math.isfinite(horizon) or horizon <= 0 or not math.isfinite(dt) or dt <= 0:
        raise ValueError("Use a positive finite horizon and step")
    count = round(horizon / dt)
    if count < 1 or not math.isclose(count * dt, horizon, rel_tol=0, abs_tol=1e-9):
        raise ValueError("The step must divide the horizon")
    head = initial
    rows = []
    for index in range(count):
        row = advance(head, left, right, dt, area)
        row["seconds"] = (index + 1) * dt
        rows.append(row)
        head = row["headM"]
    inflow = math.fsum(row["leftFlowCms"] * dt for row in rows)
    outflow = math.fsum(row["rightFlowCms"] * dt for row in rows)
    storage_change = area * (head - initial)
    net_transfer = math.fsum(dt * (row["leftFlowCms"] - row["rightFlowCms"]) for row in rows)
    balance = storage_change - net_transfer
    maximum_step_error = max(abs(row["balanceErrorM3"]) for row in rows)
    equilibrium_head = left / 2 + right / 2
    expected_flow = manning_flow(left - right)
    head_error = abs(head - equilibrium_head)
    flow_error = max(abs(rows[-1][key] - expected_flow) for key in ("leftFlowCms", "rightFlowCms"))
    checks = dict(stepBalance=maximum_step_error <= STEP_BALANCE_TOLERANCE,
                  totalBalance=abs(balance) <= TOTAL_BALANCE_TOLERANCE,
                  equilibriumHead=head_error <= EQUILIBRIUM_HEAD_TOLERANCE,
                  equilibriumFlow=flow_error <= EQUILIBRIUM_FLOW_TOLERANCE)
    result = dict(leftHeadM=left, rightHeadM=right, stepSeconds=dt,
                  horizonSeconds=horizon, initialHeadM=initial, finalHeadM=head,
                  expectedHeadM=equilibrium_head, analyticalFlowCms=expected_flow,
                  finalLeftFlowCms=rows[-1]["leftFlowCms"], finalRightFlowCms=rows[-1]["rightFlowCms"],
                  signedLeftTransferM3=inflow, signedRightTransferM3=outflow,
                  signedNetTransferM3=net_transfer,
                  storageChangeM3=storage_change, totalBalanceErrorM3=balance,
                  maximumStepBalanceErrorM3=maximum_step_error,
                  equilibriumHeadErrorM=head_error, equilibriumFlowErrorCms=flow_error,
                  checks=checks, allChecksPassed=all(checks.values()))
    return result, rows


def equal_head_exact(initial, boundary, seconds, area=STORAGE_AREA):
    """Closed form of this lumped equation when both boundaries are equal."""
    if (not all(map(math.isfinite, (initial, boundary, seconds, area)))
            or min(initial, boundary) <= REFERENCE_HEAD + DIAMETER
            or seconds < 0 or area <= 0):
        raise ValueError("Use submerged finite heads, nonnegative time and positive area")
    conductance = manning_flow(1, length=LENGTH / 2)
    distance = max(math.sqrt(abs(initial - boundary)) - conductance * seconds / area, 0) ** 2
    return boundary + math.copysign(distance, initial - boundary)


def transient_refinement():
    """Keep transient truncation error distinct from conservation residuals."""
    results = []
    for initial in (1.5, 2.1):
        exact = equal_head_exact(initial, 1.8, 0.5)
        previous = None
        for dt in (0.5, 0.25, 0.125, 0.0625):
            result, _ = simulate(1.8, 1.8, dt, initial=initial, horizon=0.5)
            error = abs(result["finalHeadM"] - exact)
            results.append(dict(initialHeadM=initial, stepSeconds=dt, observationSeconds=0.5,
                                exactHeadM=exact, computedHeadM=result["finalHeadM"],
                                absoluteHeadErrorM=error,
                                errorRatio=previous / error if previous is not None and error else None,
                                finerErrorDecreased=previous is None or error < previous))
            previous = error
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".work/pressure-storage")
    opt = parser.parse_args()
    output = opt.output.resolve()
    work = (ROOT / ".work").resolve()
    if output == work or not output.is_relative_to(work):
        parser.error("Use a new output directory under hong-kong/v6/.work")
    output.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__).resolve(), Path(__file__).with_name("head_reference.py"),
               ROOT / "app/city_rain.py", ROOT / "reports/city/wave-check.json"]
    report = dict(scope="Conservation of a declared lumped model; no physical or transient SWMM validation",
                  storageAreaM2=STORAGE_AREA, referenceHeadM=REFERENCE_HEAD,
                  pipeGeometry=dict(diameterM=DIAMETER, totalLengthM=LENGTH, roughness=ROUGHNESS),
                  criteria=dict(stepBalanceM3=STEP_BALANCE_TOLERANCE, totalBalanceM3=TOTAL_BALANCE_TOLERANCE,
                                equilibriumHeadM=EQUILIBRIUM_HEAD_TOLERANCE,
                                equilibriumFlowCms=EQUILIBRIUM_FLOW_TOLERANCE),
                  sources={path.relative_to(ROOT).as_posix(): digest(path) for path in sources}, runs=[])
    for index, delta in enumerate(DELTAS):
        for dt in (2.0, 1.0, 0.5):
            result, rows = simulate(DOWN_HEAD + delta, DOWN_HEAD, dt)
            report["runs"].append(result)
            with (output / f"head-{index}-step-{dt:g}.csv").open("w", newline="", encoding="utf8") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    report["transientRefinement"] = transient_refinement()
    if any(digest(path) != report["sources"][path.relative_to(ROOT).as_posix()] for path in sources):
        raise RuntimeError("Research source or production evidence changed during the study")
    report["sourcesUnchanged"] = True
    (output / "result.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print(json.dumps(dict(runs=len(report["runs"]), passed=sum(run["allChecksPassed"] for run in report["runs"]),
                          maximumTotalBalanceErrorM3=max(abs(run["totalBalanceErrorM3"]) for run in report["runs"]),
                          maximumEquilibriumFlowErrorCms=max(run["equilibriumFlowErrorCms"] for run in report["runs"]),
                          transientRefinementPassed=all(row["finerErrorDecreased"] for row in report["transientRefinement"]),
                          output=str(output), sourcesUnchanged=True)))


if __name__ == "__main__":
    main()
