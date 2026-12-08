# Living Revision & Correction Protocol

This repository is maintained as a **living, self-correcting open-science publication**. Peer reviewers, clinicians, biostatisticians, wet-lab scientists, and autonomous AI auditing agents are explicitly invited to challenge any claim, submit new replication cohorts, flag methodological confounds, or propose manuscript edits.

## How Corrections Work

1. **Open a structured Correction / Peer-Review Issue** using the [Correction or Peer Review template](.github/ISSUE_TEMPLATE/correction-or-review.yml), citing:
   - The Claim ID (from `engine/claims.json`) or Paper/Table/Figure reference,
   - The specific methodological flaw, confound, typo, or new dataset/DOI, and
   - The proposed correction or falsification test.
2. **Submit a Pull Request** updating the underlying analysis script (`code/`), curated dataset (`data/`), guard suite (`engine/test_discovery_guards.py`), and/or manuscript (`papers/*.tex`).
3. **Automated 4/4 CI Gate:** Every PR automatically triggers `.github/workflows/ci-integrity.yml`, which verifies:
   - `python engine/test_discovery_guards.py` — all adversarial confound & physics-conservation tests pass,
   - `python engine/integrity_audit.py --offline-citations` — all headline claims match the underlying JSON artifacts with zero silent catches, valid Croissant/claims schemas, and zero broken links or private paths.
4. **Versioned Release:** Verified corrections are merged, documented transparently in `CHANGELOG.md` (with credit to the reviewer), recompiled to updated PDFs, and tagged as a new semantic version (`v1.0.1`, `v1.1.0`, etc.), automatically minting an updated Zenodo version DOI when the Zenodo webhook is enabled.

## Adding a New Anti-Confound Guard

Whenever a reviewer exposes a real methodological trap or artifact:
1. Add a deterministic synthetic planted-confound test to `engine/test_discovery_guards.py` proving the guard catches the confound AND passes on a true signal.
2. Register the next guard ID (`G22+`) in `engine/trust_ledger.json` and `engine/claims.json`.
3. Re-run `python engine/integrity_audit.py` and include the updated report in the PR.
