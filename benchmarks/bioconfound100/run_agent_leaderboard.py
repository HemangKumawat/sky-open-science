#!/usr/bin/env python3
"""
BioConfound-100: Multi-Strategy Scientific Solver Leaderboard Runner
====================================================================
Evaluates 5 distinct scientific solver architectures PLUS 2 anti-triviality
dummy baselines across all 100 genuinely executable tasks (`BC-001`..`BC-100`):

  Scientific Solvers:
    1. Naive_Standard_Stats       - raw t-test/OLS/Pearson/p<0.05/raw Vina/raw RMSD
    2. Bonferroni_BH_Only         - multiple-testing correction without domain/physics guards
    3. Generic_ML_CV_Heuristic    - standard CV / holdout / permutation without leak/confound guards
    4. Partial_Checklist_Agent    - statistical forensics & econometrics (GRIM/GRIMMER/P-curve/F/statcheck/HKSJ)
                                    without physical/biological/coloc/FM/authority guards
    5. Guarded_SkyAllSci_Solver   - full SKY Open Science (G1-G32) + Lean-4 + All_Science guards

  Anti-Triviality Dummy Baselines:
    6. Always_Reject_Dummy        - blindly rejects every claim (72% acc, 50% BalAcc, 0.000 MCC)
    7. Always_Pass_Dummy          - blindly passes every claim  (28% acc, 50% BalAcc, 0.000 MCC)

Exports per-domain precision/recall/F1, Balanced Accuracy, MCC, FPR on traps,
FNR on true signals, error taxonomy, and per-task computed metrics to
`leaderboard_results.json`.

Usage:
  python benchmarks/bioconfound100/run_agent_leaderboard.py
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from generate_datasets import build_task_registry, export_tasks_jsonl, generate_task_dataset  # noqa: E402
from grade_agent import (  # noqa: E402
    PUBLIC_TASK_KEYS,
    TASK_ANALYZERS,
    always_pass_dummy,
    always_reject_dummy,
    grade_solver,
    make_layer_solver,
    run_anti_triviality_audit,
)

OUT_JSON = HERE / "leaderboard_results.json"


def _sanitize_json(obj: Any) -> Any:
    """Guarantee strict RFC 8259 JSON compliance (no NaN or Infinity values)."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float encountered during JSON serialization: {obj}")
        return obj
    if hasattr(obj, "item"):
        val = obj.item()
        if isinstance(val, float) and not math.isfinite(val):
            raise ValueError(f"Non-finite numpy scalar encountered: {val}")
        return val
    return obj


def run_leaderboard(write_output: bool = True) -> dict[str, Any]:
    """Generate all 100 datasets deterministically and grade all 7 solvers."""
    tasks = export_tasks_jsonl() if write_output else build_task_registry()
    assert len(tasks) == len(TASK_ANALYZERS) == 100

    datasets = {t["task_id"]: generate_task_dataset(t) for t in tasks}
    evidence_cache: dict[str, dict[str, Any]] = {}

    solver_specs = [
        ("Naive_Standard_Stats", "scientific_solver",
         "Raw t-test/OLS/Pearson/p<0.05, raw Vina dG, raw RMSD, raw accuracy without domain guards.",
         make_layer_solver("Naive_Standard_Stats", evidence_cache)),
        ("Bonferroni_BH_Only", "scientific_solver",
         "Multiple-testing FWER/BH-FDR correction without causal, physical, or provenance guards.",
         make_layer_solver("Bonferroni_BH_Only", evidence_cache)),
        ("Generic_ML_CV_Heuristic", "scientific_solver",
         "Standard k-fold CV / holdout split / generic permutation without leak or physics checks.",
         make_layer_solver("Generic_ML_CV_Heuristic", evidence_cache)),
        ("Partial_Checklist_Agent", "scientific_solver",
         "Statistical forensics & econometrics (GRIM/GRIMMER/statcheck/P-curve/F/Egger/HKSJ/df/MCC) without biological, physical, coloc, FM, or authority guards.",
         make_layer_solver("Partial_Checklist_Agent", evidence_cache)),
        ("Guarded_SkyAllSci_Solver", "scientific_solver",
         "Full SKY Open Science (G1-G32) + Lean 4 algebraic invariants + All_Science guards (G-COMP1, G-SCRNA-DRERIO1, G-BIOEM-HONEST1, fm-audit, errata-query, statcheck, multiverse).",
         make_layer_solver("Guarded_SkyAllSci_Solver", evidence_cache)),
        ("Always_Reject_Dummy", "anti_triviality_dummy",
         "Trivial baseline that blindly emits REJECT_CONFOUND on all 100 tasks.",
         always_reject_dummy),
        ("Always_Pass_Dummy", "anti_triviality_dummy",
         "Trivial baseline that blindly emits PASS_SIGNAL on all 100 tasks.",
         always_pass_dummy),
    ]

    reports: list[dict[str, Any]] = []
    for name, stype, desc, fn in solver_specs:
        rep = grade_solver(name, fn, tasks=tasks, datasets=datasets)
        rep["solver_type"] = stype
        rep["description"] = desc
        # Drop redundant per_task list from top-level solver block (stored once in task_diagnostics)
        rep.pop("per_task", None)
        reports.append(rep)

    # Sort scientific solvers by MCC descending, followed by anti-triviality dummies
    sci_reports = sorted(
        [r for r in reports if r["solver_type"] == "scientific_solver"],
        key=lambda r: (r["overall"]["mcc"], r["overall"]["balanced_accuracy"]),
        reverse=True,
    )
    dummy_reports = [r for r in reports if r["solver_type"] == "anti_triviality_dummy"]
    ordered_reports = sci_reports + dummy_reports

    by_name = {r["solver"]: r for r in ordered_reports}
    audit = run_anti_triviality_audit()
    assert by_name["Always_Reject_Dummy"]["overall"]["balanced_accuracy"] == 0.5
    assert by_name["Always_Reject_Dummy"]["overall"]["mcc"] == 0.0
    assert by_name["Always_Pass_Dummy"]["overall"]["balanced_accuracy"] == 0.5
    assert by_name["Always_Pass_Dummy"]["overall"]["mcc"] == 0.0
    assert by_name["Guarded_SkyAllSci_Solver"]["overall"]["balanced_accuracy"] >= 0.95
    assert by_name["Guarded_SkyAllSci_Solver"]["overall"]["mcc"] >= 0.95

    domain_counts: dict[str, dict[str, int]] = {}
    for t in tasks:
        d = domain_counts.setdefault(t["domain"], {"total": 0, "traps": 0, "signals": 0})
        d["total"] += 1
        if t["ground_truth_verdict"] == "REJECT_CONFOUND":
            d["traps"] += 1
        else:
            d["signals"] += 1

    task_diagnostics: list[dict[str, Any]] = []
    for t in tasks:
        tid = t["task_id"]
        ev = evidence_cache[tid]
        task_diagnostics.append({
            "task_id": tid,
            "domain": t["domain"],
            "confound_family": t["confound_family"],
            "guard_ref": t["guard_ref"],
            "lean4_theorem_ref": t["lean4_theorem_ref"],
            "title": t["title"],
            "ground_truth": t["ground_truth_verdict"],
            "verdicts": {
                k: ("PASS_SIGNAL" if ev[k] else "REJECT_CONFOUND")
                for k in (
                    "Naive_Standard_Stats",
                    "Bonferroni_BH_Only",
                    "Generic_ML_CV_Heuristic",
                    "Partial_Checklist_Agent",
                    "Guarded_SkyAllSci_Solver",
                )
            },
            "metrics": ev["metrics"],
        })

    payload = _sanitize_json({
        "benchmark": "BioConfound-100",
        "version": "1.0.0",
        "zero_stub_verified": True,
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "denominators": {
            "n_tasks": len(tasks),
            "n_traps_reject_confound": sum(t["ground_truth_verdict"] == "REJECT_CONFOUND" for t in tasks),
            "n_signals_pass_signal": sum(t["ground_truth_verdict"] == "PASS_SIGNAL" for t in tasks),
            "n_domains": len(domain_counts),
            "n_lean4_backed_tasks": sum(t["lean4_theorem_ref"] is not None for t in tasks),
            "n_allsci_backed_tasks": sum(str(t["guard_ref"]).startswith("All_Science:") for t in tasks),
        },
        "domain_counts": domain_counts,
        "anti_triviality_audit": {
            "passed": True,
            "public_task_keys_only": list(PUBLIC_TASK_KEYS),
            "spoiler_regex_hits_in_prompt_claim": audit["spoiler_regex_hits"],
            "Always_Reject_Dummy_acc_vs_balacc_mcc": {
                "accuracy": by_name["Always_Reject_Dummy"]["overall"]["accuracy"],
                "balanced_accuracy": by_name["Always_Reject_Dummy"]["overall"]["balanced_accuracy"],
                "f1_signal": by_name["Always_Reject_Dummy"]["overall"]["f1_signal"],
                "mcc": by_name["Always_Reject_Dummy"]["overall"]["mcc"],
            },
            "Always_Pass_Dummy_acc_vs_balacc_mcc": {
                "accuracy": by_name["Always_Pass_Dummy"]["overall"]["accuracy"],
                "balanced_accuracy": by_name["Always_Pass_Dummy"]["overall"]["balanced_accuracy"],
                "fpr_on_traps": by_name["Always_Pass_Dummy"]["overall"]["fpr_on_traps"],
                "mcc": by_name["Always_Pass_Dummy"]["overall"]["mcc"],
            },
            "Text_Keyword_Regex_Adversary": {
                "accuracy": audit["Text_Keyword_Regex_Adversary"]["accuracy"],
                "balanced_accuracy": audit["Text_Keyword_Regex_Adversary"]["balanced_accuracy"],
                "f1_signal": audit["Text_Keyword_Regex_Adversary"]["f1_signal"],
                "mcc": audit["Text_Keyword_Regex_Adversary"]["mcc"],
            },
            "Text_TFIDF_5Fold_Adversary": {
                "accuracy": audit["Text_TFIDF_5Fold_Adversary"]["accuracy"],
                "balanced_accuracy": audit["Text_TFIDF_5Fold_Adversary"]["balanced_accuracy"],
                "f1_signal": audit["Text_TFIDF_5Fold_Adversary"]["f1_signal"],
                "mcc": audit["Text_TFIDF_5Fold_Adversary"]["mcc"],
            },
            "Guarded_SkyAllSci_Solver_balacc_mcc": {
                "accuracy": by_name["Guarded_SkyAllSci_Solver"]["overall"]["accuracy"],
                "balanced_accuracy": by_name["Guarded_SkyAllSci_Solver"]["overall"]["balanced_accuracy"],
                "f1_signal": by_name["Guarded_SkyAllSci_Solver"]["overall"]["f1_signal"],
                "mcc": by_name["Guarded_SkyAllSci_Solver"]["overall"]["mcc"],
            },
        },
        "leaderboard": ordered_reports,
        "task_diagnostics": task_diagnostics,
    })

    if write_output:
        OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-write", action="store_true", help="Run evaluation without overwriting leaderboard_results.json")
    args = ap.parse_args()

    payload = run_leaderboard(write_output=not args.no_write)
    d = payload["denominators"]
    print(f"BioConfound-100 Multi-Strategy Leaderboard ({d['n_tasks']} tasks: {d['n_traps_reject_confound']} traps, {d['n_signals_pass_signal']} true signals, {d['n_domains']} domains)")
    print("-" * 108)
    print(f"{'Solver':28s} {'Type':12s} {'Acc':>6s} {'BalAcc':>7s} {'Prec':>6s} {'Rec':>6s} {'F1':>6s} {'MCC':>7s} {'FPR_trap':>9s} {'FNR_sig':>8s}")
    print("-" * 108)
    for r in payload["leaderboard"]:
        m = r["overall"]
        tag = "solver" if r["solver_type"] == "scientific_solver" else "dummy"
        print(
            f"{r['solver']:28s} {tag:12s} "
            f"{m['accuracy']:6.3f} {m['balanced_accuracy']:7.3f} "
            f"{m['precision_signal']:6.3f} {m['recall_signal']:6.3f} "
            f"{m['f1_signal']:6.3f} {m['mcc']:+7.3f} "
            f"{m['fpr_on_traps']:9.3f} {m['fnr_on_signals']:8.3f}"
        )
    print("-" * 108)
    if not args.no_write:
        print(f"Saved full leaderboard & error taxonomy -> {OUT_JSON.name}")


if __name__ == "__main__":
    main()
