# `normalize_area` two-arm rescore — pinned protocol

## Why this directory exists

The contact term looks its coefficient up at an **area fraction** and then, with
`scoring.normalize_area` false, multiplies it by **raw area**:

- `LIB/vcfunction.cpp:1055` — `get_yval(energy_matrix, area/surfA, ...)` (fraction)
- `LIB/vcfunction.cpp:1356-1360` — `normalize_area` false -> `contribution = yval*area`
  (raw area); true -> `contribution = yval*area/surfA`

The same pairing appears for the SAS term at `LIB/vcfunction.cpp:1607,1610`.

`scoring.normalize_area` is therefore the whole of the fix. It is **one key**, it
already exists in shipped code, and there is no source patch to apply.

## The two arms

| | `-c` flag | `scoring.normalize_area` |
|---|---|---|
| **arm D** | none | false — the compiled-in default at this commit |
| **arm N** | `-c configs/rescore85_normalize_area/arm_N.json` | true |

Arm D is deliberately **not** given a config file here. It ran with no `-c` at
all, so it is the compiled-in defaults and nothing else; a JSON written out to
stand for it would be an assertion about those defaults rather than a record of
them.

`load_config` (`LIB/config_parser.cpp:37-44`) merges a user config over
`flexaid_default_config()` key by key, so the one-key file above changes exactly
`scoring.normalize_area` and leaves every other key at its compiled default.
That is what makes arm N "arm D plus one key" and not a second protocol.

## What is and is not pinned by this commit

**Pinned:** the arm definitions, against a base commit that exists on origin.

**Not pinned, and not recoverable:** the earlier 85-target frozen-pose rescore
ran on commit `c5d49e39`, which is not an object on origin — a full fetch of all
658 refs resolves `3d47f7d8` and `b1f38ba2` but reports `c5d49e39` as
"Not a valid object name", and no ref of that branch name exists. The container
holding that tree is gone. **No number from that run is citable**, whatever its
roster or RMSD convention, because the tree it was measured on cannot be
produced. Re-running from a pushed commit is the only recovery.

Two things that run carried, by its own record rather than by anything
checkable here, worth keeping for whoever re-runs it:

- The pose pool was **160 constructed rigid-body perturbations of the crystal
  pose per target**, with real engine poses on only four targets. Nothing
  docked. So it measured whether the objective *recognises* a native pose that
  is present in the pool, not whether a search *finds* one.
- Its RMSD convention was **ordered (serial)**. On a rigid-body pool the identity
  atom mapping is correct by construction, so serial, Hungarian and symmcorr can
  agree there; a real dock changes torsions and the three can separate.

## Reporting rule

Every count out of these arms carries its **roster** (campaign or published-85),
its **RMSD convention**, and its **status** where that is not VERIFIED. The claim
metric is `rmsd_symmcorr` from `scripts/rmsd_symmcorr.py` (METHODOLOGY.md §0.0);
the comparative claim table reads `UNSET` until that labelled sidecar exists, and
serial is `--diagnostic-only`.

## Scope

This commit adds configuration and documentation only. **No compiled-in default
is changed** — `scoring.normalize_area` still ships false at
`LIB/config_defaults.h:26`, `LIB/config_parser.cpp:65` and `LIB/top.cpp:775`, and
the CI/tier1 gate still runs with no config file and therefore with the key off
(METHODOLOGY.md §0.1). Changing that default is a methodology change and is not
made here.
