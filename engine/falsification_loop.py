#!/usr/bin/env python3
"""
Sealed Falsification & Adjudication Loop Engine (v2.0.0)
========================================================
Synthesizes four battle-tested open-science discovery patterns into a single,
auditable, zero-bloat engine tailored to multi-scale contemplative & biomedical
research:

  1. Immutable Pre-Registration (inspired by tomzhu0225/simjecture, Apache-2.0):
     Every frontier hypothesis is registered BEFORE execution with:
       - exact target population / physical unit & falsifiable quantitative claim,
       - explicit null hypothesis and sharpest disconfirmer / negative control,
       - deterministic SHA-256 contract hash preventing post-hoc goalpost moving.

  2. Sealed Held-Out Grader Separation (inspired by Human-Agent-Society/CORAL,
     Apache-2.0):
     Evolutionary search / model fitting only sees the training/discovery split.
     The held-out cross-lab cohort or orthogonal validation dataset is evaluated
     strictly ONCE through a sealed GraderInterface without parameter peeking.

  3. Evolutionary Model Search Under Physical Invariants (inspired by
     SakanaAI/ShinkaEvolve, Apache-2.0):
     Candidate dynamical / statistical models evolve across generations scored
     strictly on training-lab fit + physical constraint penalties, then face
     one-shot sealed out-of-sample falsification.

  4. Evidence-Graded Adjudication (inspired by K-Dense Scientific Critical
     Thinking, MIT):
     Verdicts are strictly constrained to:
       SUPPORTED | PARTIALLY_SUPPORTED | CONFOUNDED | NULL | FALSIFIED
     with mandatory effect size, uncertainty, negative control, and scope note.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Protocol, runtime_checkable

ROOT = Path(__file__).resolve().parents[1]
LEDGER_PATH = ROOT / "engine" / "frontier_v2_falsification_ledger.json"

VALID_VERDICTS = frozenset({
    "PREREGISTERED",
    "SUPPORTED",
    "PARTIALLY_SUPPORTED",
    "CONFOUNDED",
    "NULL",
    "FALSIFIED",
})


@dataclass(frozen=True)
class HypothesisContract:
    """Immutable pre-registered scientific contract (Simjecture-style)."""
    hypothesis_id: str
    title: str
    domain: str
    sampling_unit: str
    primary_claim: str
    null_hypothesis: str
    sharpest_disconfirmer: str
    success_threshold: str
    falsification_threshold: str
    sealed_holdout: str
    grade_scope: str

    def contract_sha256(self) -> str:
        canonical = json.dumps(asdict(self), sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


@dataclass
class AdjudicationRecord:
    """Independent outcome record locked against a HypothesisContract hash."""
    hypothesis_id: str
    contract_sha256: str
    verdict: str
    adjudicated_utc: str
    primary_metric: dict[str, Any]
    disconfirmer_result: dict[str, Any]
    sealed_holdout_result: dict[str, Any]
    artifact_path: str
    honest_scope_limit: str
    guards_triggered: list[str] = field(default_factory=list)


@runtime_checkable
class SealedGrader(Protocol):
    """CORAL-style sealed grader interface: receives ONLY frozen candidate params."""
    def grade_sealed(self, candidate_params: dict[str, Any]) -> dict[str, Any]: ...


def evolutionary_discover_then_seal(
    seed_population: list[dict[str, Any]],
    mutate_fn: Callable[[dict[str, Any], int], dict[str, Any]],
    train_score_fn: Callable[[dict[str, Any]], float],
    sealed_grader: SealedGrader,
    n_generations: int = 12,
    elite_k: int = 4,
    children_per_elite: int = 4,
) -> dict[str, Any]:
    """
    ShinkaEvolve-style population evolution on the discovery split ONLY,
    followed by a single, non-interactive CORAL-style sealed holdout evaluation.
    """
    if not seed_population:
        raise ValueError("seed_population must be non-empty")

    pop = []
    for idx, cand in enumerate(seed_population):
        score = float(train_score_fn(cand))
        pop.append({"params": cand, "train_score": score, "gen": 0, "id": idx})

    history = []
    next_id = len(pop)
    for gen in range(1, n_generations + 1):
        pop.sort(key=lambda x: x["train_score"], reverse=True)
        elites = pop[:elite_k]
        history.append({
            "generation": gen - 1,
            "best_train_score": round(elites[0]["train_score"], 6),
            "median_elite_score": round(elites[len(elites) // 2]["train_score"], 6),
            "best_params": elites[0]["params"],
        })
        children = []
        for e in elites:
            for c_idx in range(children_per_elite):
                mut = mutate_fn(dict(e["params"]), gen * 1000 + next_id + c_idx)
                sc = float(train_score_fn(mut))
                children.append({"params": mut, "train_score": sc, "gen": gen, "id": next_id})
                next_id += 1
        pop = elites + children

    pop.sort(key=lambda x: x["train_score"], reverse=True)
    champion = pop[0]
    history.append({
        "generation": n_generations,
        "best_train_score": round(champion["train_score"], 6),
        "median_elite_score": round(pop[min(elite_k - 1, len(pop) - 1)]["train_score"], 6),
        "best_params": champion["params"],
    })

    # ONE-SHOT SEALED HOLDOUT EVALUATION (never fed back into evolution!)
    sealed_eval = sealed_grader.grade_sealed(dict(champion["params"]))
    return {
        "n_generations": n_generations,
        "n_candidates_evaluated_train": next_id,
        "champion_train": champion,
        "sealed_holdout_evaluation": sealed_eval,
        "sealed_eval_count": 1,
        "evolution_trajectory": history,
    }


def load_ledger(path: Path = LEDGER_PATH) -> dict[str, Any]:
    if path.exists():
        return json.loads(path.read_text())
    return {
        "schema_version": "2.0.0",
        "architecture_sources": [
            "tomzhu0225/simjecture (Apache-2.0): immutable pre-registration & falsification-first adjudication",
            "Human-Agent-Society/CORAL (Apache-2.0): sealed held-out grader separation",
            "SakanaAI/ShinkaEvolve (Apache-2.0): population evolutionary discovery over physical models",
            "K-Dense-AI/scientific-agent-skills (MIT): GRADE/RoB evidence appraisal & domain QC",
        ],
        "contracts": {},
        "adjudications": {},
    }


def preregister_contracts(contracts: list[HypothesisContract], path: Path = LEDGER_PATH) -> dict[str, Any]:
    """Register contracts idempotently; refuse silent mutation of an existing contract."""
    ledger = load_ledger(path)
    for c in contracts:
        sha = c.contract_sha256()
        existing = ledger["contracts"].get(c.hypothesis_id)
        if existing is not None:
            if existing["contract_sha256"] != sha:
                raise ValueError(
                    f"Immutable pre-registration violation on {c.hypothesis_id}: "
                    f"existing sha={existing['contract_sha256'][:12]} != new sha={sha[:12]}"
                )
            continue
        ledger["contracts"][c.hypothesis_id] = {
            **asdict(c),
            "contract_sha256": sha,
            "registered_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        }
    path.write_text(json.dumps(ledger, indent=2) + "\n")
    return ledger


def record_adjudication(record: AdjudicationRecord, path: Path = LEDGER_PATH) -> dict[str, Any]:
    """Verify contract hash matches pre-registration and record independent verdict."""
    if record.verdict not in VALID_VERDICTS or record.verdict == "PREREGISTERED":
        raise ValueError(f"Invalid final verdict: {record.verdict}")
    ledger = load_ledger(path)
    contract = ledger["contracts"].get(record.hypothesis_id)
    if contract is None:
        raise ValueError(f"Cannot adjudicate unregistered hypothesis: {record.hypothesis_id}")
    if contract["contract_sha256"] != record.contract_sha256:
        raise ValueError(f"Contract hash mismatch for {record.hypothesis_id}")
    ledger["adjudications"][record.hypothesis_id] = asdict(record)
    path.write_text(json.dumps(ledger, indent=2) + "\n")
    return ledger


V2_FRONTIER_CONTRACTS: list[HypothesisContract] = [
    HypothesisContract(
        hypothesis_id="F1_BLOOD_DECONVOLUTION",
        title="Intrinsic Intracellular Transcription vs Leukocyte Demargination (N=709)",
        domain="Blood Genomics",
        sampling_unit="Human peripheral blood sample across 6 independent GEO cohorts (N=709)",
        primary_claim=(
            "After explicit NNLS immune-cell deconvolution (Neutrophil, Monocyte, CD4/CD8 T, NK, B, Erythroid) "
            "and per-sample cell-fraction covariate adjustment on raw expression matrices, core SKY/retreat hubs "
            "(Type-I IFN, PARP10, SMYD5, chronic GSE348248 NF-kB brakes) retain significant intracellular effects."
        ),
        null_hypothesis=(
            "Observed bulk blood DEGs are explained purely by stress/vagal leukocyte proportion shifts "
            "(neutrophil/lymphocyte/monocyte demargination) with zero residual intracellular signal (p > 0.05 after adjustment)."
        ),
        sharpest_disconfirmer=(
            "Compare raw vs cell-fraction-adjusted t-statistics per cohort, test whether leukocyte fractions themselves "
            "shift significantly across intervention/group, and run planted synthetic cell-shift Guard G25."
        ),
        success_threshold="Core intracellular signal survives cell-fraction adjustment (|Z_adj| >= 2.0, p_adj < 0.05) AND direction concordance >= 75%",
        falsification_threshold="Signal collapses (>60% attenuation and p_adj >= 0.05) once leukocyte fractions are regressed out",
        sealed_holdout="GSE348248 (chronic 15.8y SSM+SKY N=60) + GSE44777 (Oslo acute SKY crossover N=78) evaluated independently of retreat discovery",
        grade_scope="Bulk peripheral blood deconvolution (LM22/Monaco canonical markers); single-cell RNA-seq remains ultimate wet-lab gold standard.",
    ),
    HypothesisContract(
        hypothesis_id="F2_HUMAN_GENETIC_CAUSALITY",
        title="Human Genetic Causal Validation & Constraint of SKY Blood Hubs (Open Targets / GTEx / gnomAD)",
        domain="Human Genetics & Translational Medicine",
        sampling_unit="Gene-level human GWAS/L2G associations, 54-tissue GTEx expression/eQTLs, and gnomAD v4 LoF constraint",
        primary_claim=(
            "SKY-modulated blood hubs (PARP10, SMYD5, TLR2, APOBEC3A, IFI44L, IFIT1, OAS1, TNFAIP3, NFKBIA, IFI6) "
            "carry verifiable human genetic links to immune/neuropsychiatric/GI/vascular traits, active blood/brain cis-eQTLs, "
            "and quantifiable druggability/LoF safety constraints."
        ),
        null_hypothesis=(
            "SKY blood hubs are genetically inert bystander transcripts with zero fine-mapped human disease associations "
            "or clinical target tractability compared to random blood-expressed genes."
        ),
        sharpest_disconfirmer=(
            "Query live Open Targets L2G/associations, GTEx v8/v10 Whole Blood & Brain eQTLs/TPM, and gnomAD v4 pLI/LOEUF; "
            "explicitly separate hard human genetic evidence from text-mining/literature-only associations (Guard G26)."
        ),
        success_threshold=">=50% of core hubs carry genetic/eQTL/tractability anchors with verified gnomAD safety constraints",
        falsification_threshold="Zero genetic (GWAS/L2G) associations across all 10 SKY hubs once literature text-mining is stripped",
        sealed_holdout="Strict separation of Open Targets genetic_association score vs literature score (Guard G26)",
        grade_scope="Observational human genetic prioritization (Open Targets/GTEx/gnomAD); formal two-sample IVW MR on full GWAS summary stats is the next clinical step.",
    ),
    HypothesisContract(
        hypothesis_id="F3_COVALENT_AND_OPENMM_MD",
        title="Covalent Michael-Acceptor Geometry, pH 7.4 Strain & Explicit-Solvent OpenMM MD Stability",
        domain="Structural Pharmacology",
        sampling_unit="Protein-ligand 3D complex across SARS-CoV-2 Mpro (7VH8/Cys145), IKKbeta/TLR2, and KEAP1 (Cys151)",
        primary_claim=(
            "Electrophilic alpha,beta-unsaturated lactones in Kabasura/NAOQ19 (Withaferin A, Costunolide, Andrographolide) "
            "exhibit distinct covalent Michael-acceptor attack geometry toward regulatory cysteines, while Apigenin maintains "
            "stable non-covalent binding under physiological pH 7.4 protonation and explicit-solvent OpenMM molecular dynamics."
        ),
        null_hypothesis=(
            "Rigid Vina top poses dissociate under thermal motion (OpenMM MD ligand RMSD > 4.0 A), suffer high bound strain "
            "(>10 kcal/mol), or fail reactive C_beta-S_gamma proximity (< 5.0 A) for covalent Michael addition."
        ),
        sharpest_disconfirmer=(
            "Protonate at pH 7.4, compute ETKDGv3 conformer strain, measure nucleophilic Cys-S_gamma to electrophilic C_beta "
            "distance + Burgi-Dunitz angle, and run explicit-solvent OpenMM MD vs non-selective negative control Echitamine."
        ),
        success_threshold="Lead complex stays bound in OpenMM MD (mean RMSD < 3.0 A, contact persistence >= 60%) & outperforms negative control",
        falsification_threshold="Lead dissociates (RMSD > 4.5 A) or negative control Echitamine matches/beats lead stability",
        sealed_holdout="Explicit-solvent OpenMM thermal stability & 3D PLIF evaluated blind after Vina pose generation (never optimized on MD)",
        grade_scope="Classical OpenFF/AMBER MD + covalent attack geometry (QM/MM transition-state barrier calculations remain next tier).",
    ),
    HypothesisContract(
        hypothesis_id="F4_COUPLED_BREATH_CORTEX_PDE",
        title="Mechanistic Breath-to-Cortex Coupling: 0.08 Hz Vagal Drive -> 2D Spherical Kuramoto Vortex Annihilation",
        domain="Biophysics & Computational Neuroscience",
        sampling_unit="64-channel geodesic spherical cortical mesh coupled to respiratory/baroreflex drive + dual-lab EEG (N=122) + Lean 4",
        primary_claim=(
            "A first-principles coupled breath-vagal -> 2D cortical Kuramoto-Sakaguchi neural-field PDE reproduces "
            "Cartan-DEC phase-vortex suppression (observed 0.62-0.78x across India N=98 and Toulouse N=24), with maximal "
            "vortex annihilation around 0.08-0.10 Hz respiratory/baroreflex resonance and exact Lean 4 stability bounds."
        ),
        null_hypothesis=(
            "Slow respiratory/vagal rhythmic coupling produces no frequency-selective suppression of topological phase "
            "defects on a 2D spherical cortical lattice compared to uncoupled or frequency-mismatched drive."
        ),
        sharpest_disconfirmer=(
            "Evolve PDE coupling parameters ONLY on India ds003969 (N=98) via ShinkaEvolve loop, then grade ONCE on "
            "CORAL-sealed Toulouse ds001787 (N=24) + check channel-shuffled null + frequency-sweep falsification + Lean 4 proofs."
        ),
        success_threshold="Sealed Toulouse N=24 vortex suppression ratio predicted within <= 0.10 error & frequency sweep confirms resonance selectivity",
        falsification_threshold="Model fails sealed Toulouse prediction (error > 0.20) or fails to beat constant-coupling null",
        sealed_holdout="Toulouse ds001787 (N=24) strictly sealed during evolutionary parameter discovery on India ds003969 (N=98)",
        grade_scope="Mesoscopic phase-oscillator cortical field + 2-lab EEG validation (invasive laminar / concurrent resp-EEG remains wet-lab test).",
    ),
]


if __name__ == "__main__":
    ledger = preregister_contracts(V2_FRONTIER_CONTRACTS)
    print(f"Pre-registered {len(ledger['contracts'])} immutable v2.0.0 frontier contracts -> {LEDGER_PATH.relative_to(ROOT)}")
    for hid, c in ledger["contracts"].items():
        print(f"  [{hid}] sha256={c['contract_sha256'][:16]}  sealed={c['sealed_holdout'][:70]}")
