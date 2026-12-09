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
