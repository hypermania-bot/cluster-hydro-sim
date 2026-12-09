# Campaign handoff

2026-12-09: packaged the December reproduction on `hydrosim_20261209`.
Baseline simulation commit: `d5ac757`; final baseline analysis: `1d47a06`.
Problem: report paths and campaign instructions depended on a private project
layout, making a fresh checkout insufficient for another researcher.
Resolution: portable report source, README entry, complete parameter/run/
analysis guide, and explicit dependencies on the shared November helpers.
Prevention: keep generated files in `output/`, record revisions and effective
parameters, and compile the report from the repository root before handoff.
No numerical changes were made by the packaging step.

Follow-up to packaging commit `84b5755`: added a single annotated vector-PDF
atlas in task order 1a--4d, including all variants and comparison plots.
The earlier atlas placed gamma controls at the end and omitted comparisons;
explicit inventory/order tests prevent that omission recurring.
The requested upstream destination is `hypermania:hydrosim_20261209`, not main.
The bot has pull-only access upstream, so branch creation was denied; PR #21
is draft pending creation of that upstream branch and subsequent retargeting.
