# Fixed-head Manning reference / 固定水頭參照

This research fixture checks the steady, fully filled circular-pipe limit using
an analytical calculation and the released SWMM engine. It supplies a pressure
reference after the [constant-inflow controls](CONSTANT-CONTROLS.md) exposed a
throughput-law difference. It does not change production routing.

這是已知穩態條件下的數值參照，不是獨立實地驗證，也不是已校準的新城市模型。

## Reproduce / 重現

From `hong-kong/v6` with the bundled runtime:

```powershell
.\runtime\python\python.exe -I -B -X utf8 -u tools\head_reference.py --output .work/head-reference-local
```

The default `--initialization both` retains both analytic-flow and at-rest
initializations. Either can be selected separately. Every output directory must
be new and inside `.work`. The tool saves input decks, full reports, initial
states, actual routing-step CSV timestamps, criteria, source/DLL hashes and
per-run results. The API's observed flow units must be CMS, and actual heads
are checked at initialization and every routing step. Requested and observed
end times are recorded separately.
Completion of the process does not imply that every reference check passed.

## Analytical limit / 解析極限

For the shared Manning friction law in SI units:

```text
Q = sign(ΔH) * (A/n) * R^(2/3) * sqrt(abs(ΔH)/L)
A = pi * D^2 / 4; R = D/4
```

Here `ΔH` is the boundary head difference, `L` the total pipe length, `D` the
diameter and `n` the roughness. Assumptions are steady full-pipe flow, uniform
cross-section and roughness, and no additional minor losses. The
[EPA manual](https://www.epa.gov/sites/default/files/2019-02/documents/epaswmm5_1_manual_master_8-2-15.pdf)
describes the distinction between conduit slope and friction/head-loss slope.
This analytical computation is independent of SWMM's time-stepping code but
shares its friction law. Agreement is not independent physical validation.

## Observed boundaries / 實際邊界核對

```mermaid
flowchart LR
  U["Fixed stage U"] <-->|"5 m pipe"| C["Junction C"]
  C <-->|"5 m pipe"| D["Fixed stage D"]
```

Both 0.3 m pipes use roughness 0.013. Their total length is 10 m. The junction
invert is 1 m; both outfall inverts are 0.9 m. This is an artificial topology,
not surveyed infrastructure. Each outfall has one connection, at the downstream
end of its declared conduit. Actual water flow can reverse.

The downstream stage is 1.8 m. Five head differences are −0.4, −0.1, 0, 0.1 and
0.4 m. Every stage is above the pipe crowns. Positive analytical flow means
water travelling from U through C to D. Accordingly, the declared C-to-U pipe
has negative flow while the C-to-D pipe has positive flow in that direction.
The middle node starts at the average head of the two boundaries.

A discarded direct outfall-to-outfall probe did not retain its requested
upstream head. Its result was excluded. The retained topology checks the heads
returned by the API at every step, rather than assuming that input-file settings
were realized.

## Criteria and observed results / 條件及觀察

Each initialization runs all head differences at steps 0.5, 0.25 and 0.125 s,
for a 1,980 s horizon. The final 60 s defines the steady comparison window.
Checks require boundary-head error at most 10⁻⁹ m, initially full and finally
full pipes, tail flow range and junction imbalance at most 10⁻⁸ m³/s, no warnings,
and strict absolute SWMM continuity error below 0.1%. Nonzero analytical-flow
agreement uses a separate relative tolerance of 0.1%; zero flow uses an absolute
10⁻⁸ m³/s tolerance, with no invented relative percentage.

| Initialization / 初始條件 | Runs | All configured checks passed | Observation |
| --- | --- | --- | --- |
| Analytic initial flow | 15 | 9 | The ±0.1 m cases begin partly full and fail continuity at every step. |
| Full pipes at rest | 15 | 15 | All checked steady states meet the listed numerical conditions. |

These are repeated limiting cases, not independent field samples or a new
diagnostic benchmark. The maximum nonzero steady-flow disagreement was
0.01685011961606817%. Maximum observed boundary-head error was
2.220446049250313 × 10⁻¹⁶ m. All runs reported zero warnings.

The analytic-flow initialization at ±0.1 m returned initial pipe depths
0.18624529395123438 m despite submerged node heads and a 0.3 m diameter. At
0.5 s its continuity error was −0.12807771563529968%, outside the unchanged
threshold. Its final flow still agreed closely with the analytical calculation.

After observing that mismatch, an explicit at-rest control was added: the same
heads, geometry and numerical settings, but zero initial pipe velocity. SWMM
then initialized full pipes and reached the same steady flow with a passing
continuity check. Both initialization modes remain in the default study; the
original failures are not removed. This was an exploratory startup comparison,
not a blind evaluation or a parameter fit to field data.

The V6-path rerun preserved this split. Its saved CSVs contain 277,200 routing
steps across both initializations; recomputing the tail means and flow ranges
from those traces exactly reproduced the corresponding JSON fields. The
maximum observed end-time discrepancy was 2.2737367544323206 × 10⁻¹³ s. The
focused test suite also rejects a non-SI input deck, checks engine reuse after
rejection, and verifies that partial initial depth plus failed continuity
cannot be reported as a passing reference merely because final flow agrees.

The tagged SWMM source explains the initial-depth difference:
[`conduit_initState`](https://github.com/USEPA/Stormwater-Management-Model/blob/v5.2.4/src/solver/link.c#L1201)
starts a conduit at the normal depth associated with its assigned initial flow.
[`initLinkDepths`](https://github.com/USEPA/Stormwater-Management-Model/blob/v5.2.4/src/solver/flowrout.c#L359)
skips that conduit when its assigned flow is nonzero. With zero assigned flow,
it instead averages the capped endpoint depths; submerged endpoints therefore
produce a full initial pipe in this fixture. This accounts for the observed
initial-state difference. It does not establish the cause of the continuity
error or justify reclassifying the failed runs.

## Scope and next use / 適用範圍及下一步

The at-rest controls provide a small passing numerical reference for forward,
reverse and zero-gradient steady pressure flow. They can support a separate
research study of head-dependent throughput. They do not validate transient
pressure waves, partly filled/full transitions, realistic junction storage,
branched networks, failures or city flood depths.

Startup sensitivity in this synthetic fixture is not a fix for the historical
city SWMM continuity failures or the blocked constant-inflow control. The
production city exporter already uses zero initial conduit flow; no production
initialization was changed. A new routing model must retain the existing
baseline and pass additional conservation and independent-reference checks.

A separate [pressure/storage experiment](PRESSURE-STORAGE.md) now applies
explicit junction storage to a quasi-steady full-pipe law. It checks the
analytical steady limit, signed boundary transfers and a closed-form transient
limit. Its transient and storage assumptions differ from SWMM and remain
research only; it is not a replacement for the production city model.
