# Research protocol: pressure flow with explicit junction storage

This is a separate numerical experiment following the
[fixed-head reference](HEAD-REFERENCE.md). It is not wired into the city model,
observer, forecasts or scoring. It retains the fixed-capacity production
baseline and does not fit parameters to failed SWMM comparisons.

## Declared model and checks

Use two identical full circular pipes, with total length 10 m, diameter 0.3 m
and Manning roughness 0.013. The middle junction has constant storage area
1.35 m². Each pipe has half the total length. A reference level of 1 m defines
junction volume as `V = area * (head - reference)`. All heads must remain
strictly above the pipe crown at 1.3 m. Pipe volume is fixed and omitted from
the changing-storage ledger. Pipe inertia, surface flooding, flow restrictions,
partly filled transitions, rainfall and realistic junction geometry are absent.

For signed flows `qU` from the left boundary to the junction and `qD` from the
junction to the right boundary:

```text
qU = Manning(leftHead - junctionHead, length/2)
qD = Manning(junctionHead - rightHead, length/2)
area * (newHead - oldHead) = dt * (qU(newHead) - qD(newHead))
```

The last line uses backward Euler, with both flows evaluated at the new head.
Solve this monotone scalar residual by bisection, bounded by the old head and
the boundary heads. For constant boundaries this should move toward their
midpoint without crossing it. Boundary transfers and storage change use the
same flows; conservation is not repaired by changing the ledger afterward.

Before running the study, declare absolute tolerances of 10⁻¹⁰ m³ for each
step's storage balance, 10⁻⁸ m³ for the total balance, 10⁻⁹ m for final
equilibrium head and 10⁻⁸ m³/s for final analytical flow. Use the fixed-head
study's stages and horizon, steps 2, 1 and 0.5 s, and initial head 1.5 m.
Retain every case and report each criterion separately. These tolerances are
numerical research checks, not field accuracy requirements.

## What this can establish

The analytic equilibrium is the mean boundary head. Its steady flow equals
the full-pipe Manning calculation across the complete length. Unit checks
should cover that equilibrium, reverse and zero flow, storage accounting,
large-step boundedness, approach without overshoot and invalid inputs.

A passing scalar balance establishes consistency of this declared lumped
model. It does not validate its storage geometry, transient pressure physics,
city predictions or independent agreement with SWMM. Compare only the steady
limit with the fixed-head study; its transient pipe and node storage differ.
No decision to replace the production law follows from this experiment alone.

## Reproduce and observed results

From `hong-kong/v6`, using the bundled runtime:

```powershell
.\runtime\python\python.exe -I -B -X utf8 -u -m unittest discover -s tests -p test_pressure_storage.py -v
.\runtime\python\python.exe -I -B -X utf8 -u tools\pressure_storage.py --output .work/pressure-storage-local
```

The output directory must be new and under `.work`. The tool saves every step
in CSV, each run's signed boundary transfers and storage change, declared
tolerances, and source hashes. It checks that the recorded research source and
selected production/reference files remain unchanged during the study.

The first complete run passed all declared checks in all 15 cases. Maximum
absolute total-storage residual was 5.176431505660162 × 10⁻¹¹ m³; maximum final
flow error against the analytical equilibrium was 2.220446049250313 × 10⁻¹⁶
m³/s. These are numerical residuals for this synthetic lumped model. They do
not measure real-world forecast error or agreement of transient states with
SWMM. The focused suite initially passed six tests, including reverse/zero flow,
large-step boundedness, storage-area sensitivity and rejection of a step
that cannot hit the horizon.

Step size changes the transient response. A passing endpoint and conservation
ledger do not establish transient accuracy; a separate time-refinement check
and reference are needed before making that claim.

## Declared transient refinement check

For equal fixed boundary heads `H`, let `z = abs(head-H)` and let `K` be the
Manning flow through one half-length pipe under a unit head difference. The
same declared storage equation simplifies to:

```text
dz/dt = -(2*K/area) * sqrt(z)
z(t) = max(sqrt(z(0)) - K*t/area, 0)^2
head(t) = H + sign(head(0)-H) * z(t)
```

This gives a closed-form transient reference for the lumped equation. It is
not a transient SWMM or physical reference. Before evaluating it, declare
equal boundary heads of 1.8 m, initial heads of 1.5 m and 2.1 m, and an
observation time of 0.5 s. Use steps 0.5, 0.25, 0.125 and 0.0625 s. Report
every endpoint error and the error ratio between successive steps; require
the endpoint error to decrease at every refinement. Do not infer accuracy at
other times, through partly filled transitions or in a city network.

The refinement run met that criterion for both initial heads. For the initial
head below the boundary, the measured errors were:

| Step (s) | Absolute head error at 0.5 s (m) | Previous error / current error |
| --- | --- | --- |
| 0.5 | 0.018306197210542052 | Not applicable |
| 0.25 | 0.009884407606526535 | 1.8520277531305698 |
| 0.125 | 0.005147105898039017 | 1.9203816284977486 |
| 0.0625 | 0.002627778298865957 | 1.9587291288082789 |

The error ratios approach the expected first-order trend. Both starting
directions are saved in the tool's `transientRefinement` results. The focused
suite now passes eight tests, including the exact solution's initial state,
half-arrival state, settled state and monotonic error reduction. The study's
balance residuals and these transient errors are separate quantities.
