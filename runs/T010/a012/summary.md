# T010 a012 summary: Layer-2 gate evaluation (FAILED attempt, kept)

Pre-registration sha256 0a97c1f0112ab860ae0b210f1e89f79ec8a90d475b8f80b336f33082e1c28489.
Script src/analyze_gates.py sha256 fca1625169a8622089552a5f44876d2c9b3ad97595228b2c4b9a05db9e21e8bc.
Run: EXIT 1, no result table written (only data/code_hashes.json existed before the
run). Failure: KeyError 'Q1_sym_contraction' at the first A1/A2 state lookup,
because engine summary_core.json stores the descriptive case_id while the
script indexed params["cases"] by the short key (Q1). Harness mapping defect
only; solver and a011 outputs untouched.

Before sealing, a read-only in-memory dry run of the invariance helpers (no
files written) additionally exposed a second harness defect: for the mirror
transform the script applied the axial (det-scaled) mapping also to the polar
force F, producing a false relative error of 2.0 on both the static and the
single-step mirror check (continuous invariance checks 20/20 passed; static and
single-step permutation/translate/rotate checks passed; maximum static value
when excluding mirror 3e-15). Both defects are in the evaluation script only.

Consequence: a012 is sealed as FAILED and preserved; no gate verdict is taken
from it. New attempt a013 repeats the same frozen evaluation with (i) case_id
to params-key mapping and (ii) polar/axial separation for mirror/rotation
transforms of F, w and T.
