# T008 Sealed Attempt Index and Manifest Record

All attempts below are read-only after sealing. Every `SHA256SUMS.txt` was
verified at seal time both in memory (exact file set + per-file sha256) and
with `sha256sum -c` (all lines OK). Hash values are sha256 of the
`SHA256SUMS.txt` file itself.

| Attempt | Status | Files in manifest | SHA256SUMS.txt sha256 |
|---|---:|---:|---|
| a001 | sealed, errata appendix | 2 | 9b4e6c35a4e4d22bd9b5ba9d2876d4f46209cf294da61d4ec5bdd42e510cb8a1 |
| a002 | sealed, FAILED (Layer 1 JSON IO crash) | 22 | ddd4dc4e0d4c7e2a1ee811dcc49f955a975c44d5ff9b98a8bb93b4524d5f28d2 |
| a003 | sealed, Layer 1 PASS | 25 | da199c7aba80504201181c91925f1d5b4b895646b228f0c7c652de31418c33c2 |
| a004 | sealed, Layer 2 engine validation PASS | 27 | 37cc77fed23f3ba9806f51a8ef04ecfa425f3eacee7679748a689fcc26116740 |
| a005 | sealed, formal runs COMPLETED; acceptance attempt FAILED due analyzer defects plus genuine exp5 convergence failure | 377 | 9b5800546a20dadfc03d5d950626fa29c23fb11b17bf1a1f2e7344c27d129f73 |
| a006 | sealed, FAILED at analyzer startup (run_index path) | 23 | 4fad4cf5f4d2d4e80835fb3c3f3ff2b48ff283cf8414bbe7d55e8e15677f5a55 |
| a007 | sealed, FAILED at analyzer startup (run_index path) | 22 | 76d7585ece2cf8bd040a36a9438aed33ea712a56b17cfbb1052b0410e95ffe0b |
| a008 | sealed, corrected analysis + post-hoc exp5 grid4 diagnostic | 44 | a16e0e084c28bcea8fcf7cfaa544fa035f7cc12f65dfa175a13309e3c1623bfa |
| a009 | this final handoff attempt; manifest generated after handoff.md and this file are written | to be recorded in ledger after sealing | see ledger OBS after sealing |

Key code/parameter hashes:
- T008 a003 code_hashes.json: 2bdb4da8bad5a96b9c76aa6eb85a805eb311acadce13e1ca28ee15e4ef225ab1
- T008 a004 code_hashes.json: 62edfc6d48317d4e74b64d4cd705cf50fe5ffe9b6dc4d29dd0e218ff01f0dcb5
- T008 a005 code_hashes.json: 93ce6fb30caf183c1dbf86bfec1915dfc5dea8b370b4beaa1f1e32c530ee91c1
- T008 a008 code_hashes.json: 7600c18423f57ef031cbc753e1261e53266ce4c6d9de535284bb8eea486e73dc
- experiment_params.json (a004 through a008 identical): 0d4f6c2d1d1957906b216f5734573902da1ffaa6db086f84db37abb7edda337d
- gates_layer2.json (identical a005 through a008): 0d3c1ac4a57c51447f50248699b88c5c92bfe9990c1ee076ccc6e895557ce909
- physics3.py (identical a002 through a008): 3565b92a2b5009dd7b97152c5f3ccfb82d64ba1a75a3c9b9c502855ed9e80a34
- common_t008.py (fixed version, identical a004 through a008): f03314de0fa34606430a14f4ca215ddb6cbbaa3b7d2fe6369d682f29de3a110a
- engine3_c.py: 50196235c12dd002b09eb54fec35bb15af4a71e246eb3c37bf99620c09054a0d
- experiment_defs.py: 291b6d871fe6d84987b8d16dacd3be2b7cfcc92d75710d70302e0f312038ca6b
- analyze_layer2.py a005 frozen (with defects): cae6e68be382d43d19d82ebf50c6f0050d4735bf62ee7702af8537c26aac8b2d
- analyze_layer2.py a008 corrected: efc2a1b733f4c48cd1038196b881458d9b0107751d55a94b2193fb19b6fba5a6

T006/T007 reference inputs (read-only, untouched):
- T006 a005 dg_solver.py sha256: f0da37883fb7089908ff7533a138d7247751d9bc24adaf88307d1e4e46afd34f
- T007 a004 runs used as two-particle reference under runs/T007/a004/data/runs/
- T007 review event: E000232 (GPT, 2026-12-24)

Ledger events for T008: E000233 through E000276 before this final attempt;
a009 freeze and seal OBS and READY_FOR_REVIEW append after this file is written.
