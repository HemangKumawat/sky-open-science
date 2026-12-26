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
    HypothesisContract(
        hypothesis_id="F5_TWOSAMPLE_CIS_MR",
        title="Two-Sample cis-eQTL Mendelian Randomization & Bayesian Colocalization (PP.H4) on SKY Blood Hubs",
        domain="Causal Human Genetics",
        sampling_unit="Fine-mapped SuSiE blood/immune cis-eQTL instruments paired with harmonized GWAS outcomes via Open Targets v4",
        primary_claim=(
            "Using strong fine-mapped blood/immune cis-eQTL instruments (F-stat > 10) for SKY-modulated blood hubs "
            "(PARP10, TLR2, ISG15, MX1, OAS1, APOBEC3A, TNFAIP3, NFKBIA, HERC5, SMYD5), two-sample MR (Wald/IVW) "
            "coupled with Bayesian colocalization (PP.H4 >= 0.75 vs PP.H3) identifies causally supported gene->disease axes "
            "while rejecting LD-confounded (high PP.H3) or weak-instrument (F < 10) associations."
        ),
        null_hypothesis=(
            "Zero SKY blood hub cis-eQTLs show both statistically significant causal MR effects (FDR < 0.05) AND "
            "high posterior colocalization (PP.H4 >= 0.75) with human immune, cardiometabolic, GI, or neuropsychiatric GWAS."
        ),
        sharpest_disconfirmer=(
            "Enforce Guard G28: require F = (beta_exp/se_exp)^2 >= 10, exact allele harmonization, Steiger variance-explained "
            "directionality (R2_exp > R2_out), and explicit PP.H4 >= 0.75 vs PP.H3 LD-confound rejection."
        ),
        success_threshold=">=3 distinct SKY blood hubs exhibit Steiger-passed MR (p < 0.01) AND colocalized shared causal variant (PP.H4 >= 0.75)",
        falsification_threshold="All candidate MR hits collapse under PP.H4 < 0.50 (LD confounding) or Steiger reversal",
        sealed_holdout="Strict separation of colocalized (PP.H4 >= 0.75) vs LD-confounded (PP.H3 > 0.25) loci + MR-Egger pleiotropy check where k >= 3",
        grade_scope="Fine-mapped cis-eQTL MR + coloc (Open Targets v4 Gentropy); multi-tissue trans-pQTL MR and clinical trials remain gold standard.",
    ),
    HypothesisContract(
        hypothesis_id="F6_EXPLICIT_TIP3P_AND_COVALENT_MD",
        title="Multi-ns Explicit-Water TIP3P MD (Apigenin Mpro/IKKbeta) & Covalent Costunolide-KEAP1 Cys151 Adduct",
        domain="Explicit-Solvent Structural Biophysics",
        sampling_unit="Full solvated protein-ligand complex in explicit TIP3P water box + 0.15 M NaCl (PME, 300 K, 2.0 ns OpenMM GPU)",
        primary_claim=(
            "Under 2.0 ns explicit-water TIP3P + 0.15 M NaCl PME dynamics at 300 K, Apigenin maintains stable non-covalent "
            "binding in SARS-CoV-2 Mpro (7VH8) and human IKKbeta (4KIK) outperforming negative control Echitamine, while "
            "the covalent Michael-adduct Costunolide-Cys151 in human KEAP1 BTB (4CXI) remains sterically accommodated "
            "with stable thioether groove geometry."
        ),
        null_hypothesis=(
            "Competitive explicit TIP3P water molecules displace Apigenin from Mpro/IKKbeta (equilibrated RMSD > 4.0 A) "
            "or force steric clash/unfolding around covalently bound Costunolide-Cys151 in KEAP1."
        ),
        sharpest_disconfirmer=(
            "Compare 2.0 ns explicit TIP3P water MD equilibrated ligand RMSD, protein-ligand vs water-bridged H-bond "
            "persistence, and pocket contact survival of Apigenin (Mpro & IKKbeta) directly against negative control Echitamine."
        ),
        success_threshold="Apigenin stays bound (eq_RMSD < 3.5 A, pocket contact >= 80%) in Mpro/IKKbeta AND Costunolide-KEAP1 covalent adduct stays stable (< 3.5 A)",
        falsification_threshold="Explicit water strips Apigenin out of both pockets (eq_RMSD > 4.5 A) or Echitamine beats Apigenin",
        sealed_holdout="Explicit TIP3P + 0.15 M NaCl PME MD evaluated blind after rigid docking (never tuned on solvated dynamics)",
        grade_scope="2.0 ns classical explicit TIP3P PME MD (AMBER14 + OpenFF Sage 2.2.0); microsecond enhanced sampling & wet-lab IC50/SPR remain next step.",
    ),
    HypothesisContract(
        hypothesis_id="F7_MULTILAB_RESP_EEG_LOCKING",
        title="3rd-Continent Public Slow-Breathing EEG RCT (OpenNeuro ds006466) & Simultaneous Breath-Vortex Coupling",
        domain="Multi-Lab Experimental Neurophysics",
        sampling_unit="Independent 3rd-continent EEG cohort (OpenNeuro ds006466 HeartBEAM, USA) + India ds003969 simultaneous Resp-EEG (N=98)",
        primary_claim=(
            "Cartan-DEC cortical phase-vortex suppression (< 1.0x vs channel-shuffled null, p < 1e-6) replicates in a "
            "3rd independent continent/hardware system (OpenNeuro ds006466 HeartBEAM slow-breathing RCT, USA), and real "
            "human breathing cadence / pre-post slow-breathing training is evaluated without peeking against Frontier F4's "
            "vortex-suppression prediction."
        ),
        null_hypothesis=(
            "Cartan-DEC vortex suppression fails to generalize to OpenNeuro ds006466 (ratio >= 0.90 vs channel-shuffled null), "
            "or respiratory-rate variation shows zero empirical association with cortical phase vorticity."
        ),
        sharpest_disconfirmer=(
            "Run exact BioSemi/10-20 Delaunay Cartan-DEC + spatial-shuffle null + 60-90 Hz EMG control (Guard G11/G21) "
            "blind on OpenNeuro ds006466 pre/post EEG AND test India ds003969 simultaneous respiratory centroid vs vortex density."
        ),
        success_threshold="3rd-continent ds006466 alpha vortex suppression < 0.50x (p < 1e-6 vs channel-shuffled null) across subjects",
        falsification_threshold="ds006466 fails spatial-shuffle topology replication (vortex suppression >= 0.85 or p >= 0.05)",
        sealed_holdout="OpenNeuro ds006466 (USC HeartBEAM, USA) completely unseen during v1.0-v2.0 development",
        grade_scope="Public multi-lab resting/paced-breathing scalp EEG; continuous simultaneous capnography + high-density EEG during SKY remains wet-lab Trial 3.",
    ),
    HypothesisContract(
        hypothesis_id="F8_THERMODYNAMIC_FREE_ENERGY_MD",
        title="Multi-Replica Explicit TIP3P PME MD + OpenMM MM-GBSA Thermodynamic Binding Free Energy (Mpro & TLR2)",
        domain="Thermodynamic Structural Biophysics",
        sampling_unit="2 independent explicit-TIP3P + 0.15 M NaCl NPT replicas (2x1.0 ns = 2.0 ns/complex, 80+ snapshots) + MM-GBSA OBC2 free energy",
        primary_claim=(
            "Evaluating thermodynamic MM-GBSA binding free energy (dG_bind = <E_complex - E_receptor - E_ligand>) and "
            "free-energy ligand efficiency (LE_GBSA = -dG_bind / N_heavy) across multi-replica explicit TIP3P MD trajectories "
            "separates FDA inhibitor Nirmatrelvir and selective flavonoid Apigenin (Mpro 7VH8 & host TLR2 2Z7X) from "
            "non-selective negative control Echitamine, resolving Frontier F6's kinetic-trapping limit (Guard G29)."
        ),
        null_hypothesis=(
            "Apigenin shows unfavorable or indistinguishable MM-GBSA free energy / ligand efficiency compared to negative "
            "control Echitamine across independent explicit-solvent replicas (Welch p >= 0.05 or dG_bind > -10 kcal/mol)."
        ),
        sharpest_disconfirmer=(
            "Compare multi-replica MM-GBSA dG_bind, LE_GBSA, and polar/nonpolar decomposition of Apigenin (Mpro & TLR2) "
            "directly against FDA positive control Nirmatrelvir and negative control Echitamine under identical forcefield & salt."
        ),
        success_threshold="Nirmatrelvir & Apigenin achieve dG_bind < -15 kcal/mol with Apigenin LE_GBSA strictly exceeding Echitamine across replicas",
        falsification_threshold="Apigenin dG_bind > -10 kcal/mol in both Mpro and TLR2 OR Echitamine outperforms Apigenin on both dG_bind and LE_GBSA",
        sealed_holdout="Independent random velocity seeds (42, 137) evaluated blind with single-trajectory MM-GBSA without post-hoc dielectric tuning",
        grade_scope="End-point MM-GBSA (AMBER14 + OpenFF Sage 2.2.0 + OBC2, no explicit conformational entropy); alchemical ABFE & wet-lab SPR/IC50 remain Trial 4.",
    ),
    HypothesisContract(
        hypothesis_id="F9_SINGLE_CELL_IMMUNE_EQTL_MR",
        title="Cell-Type-Resolved Single-Cell & Purified-Lineage Immune eQTL MR Across All 10 SKY Blood Hubs",
        domain="Single-Cell Functional Human Genetics",
        sampling_unit="Open Targets v4 sceqtl (OneK1K N=982, 14 immune lineages) + purified leukocyte eQTLs (DICE/Blueprint/Fairfax/Schmiedel) across 10 SKY hubs",
        primary_claim=(
            "Decomposing bulk whole-blood cis-eQTLs into specific human immune lineages (CD14+ monocytes, neutrophils, "
            "CD4+/CD8+ T cells, NK cells, B cells) reveals lineage-specific causal MR + colocalized (PP.H4 >= 0.75) "
            "disease pathways across SKY hubs, distinguishing innate myeloid vs adaptive lymphoid genetic causality."
        ),
        null_hypothesis=(
            "Cell-type-resolved sceqtl / purified-leukocyte eQTLs yield zero Steiger-passed colocalized (PP.H4 >= 0.75) "
            "disease links across the 10 SKY blood hubs or fail to separate myeloid vs lymphoid mechanisms."
        ),
        sharpest_disconfirmer=(
            "Enforce Guard G28 (F >= 10, Steiger R2_exp > R2_out, PP.H4 >= 0.75 vs PP.H3 LD rejection) strictly per "
            "immune lineage and report honest cell-type nulls (including TLR2 myeloid vs lymphoid coverage)."
        ),
        success_threshold=">=5 SKY hubs show lineage-resolved Steiger-passed colocalized causal traits (PP.H4 >= 0.75) mapping cleanly to myeloid vs lymphoid compartments",
        falsification_threshold="Fewer than 2 SKY hubs carry lineage-resolved colocalized (PP.H4 >= 0.75) causal traits under Guard G28",
        sealed_holdout="Cell-type-specific biosample credible sets (sceqtl & purified leukocyte studies) excluded from bulk Whole Blood summary counts",
        grade_scope="Fine-mapped human immune cis-eQTL/sceqtl MR (Open Targets v4); prospective single-cell SKY PBMC RNA-seq remains Trial 2.",
    ),
    HypothesisContract(
        hypothesis_id="F10_SLEEP_RESP_CARTAN_DEC_EEG",
        title="4th-Lab Human Polysomnography (OpenNeuro ds005555 BOAS): Sleep-Stage Cartan-DEC Waves & Breath Coupling",
        domain="Clinical Sleep & Autonomic Neurophysics",
        sampling_unit="OpenNeuro ds005555 (BOAS, Zaragoza Spain, CC0): N>=16 full nights (~120 h) 6-ch scalp EEG + thoracic/abdominal belts + chin EMG + expert staging",
        primary_claim=(
            "Across full-night human polysomnography (4th independent lab & Micromed clinical PSG hardware), Cartan-DEC "
            "cortical traveling-wave coherence and vortex suppression track physiological sleep depth (N3 Slow-Wave Sleep "
            "vs Wake/REM, controlling for chin EMG Guard G11) and couple within-night with respiratory rhythm."
        ),
        null_hypothesis=(
            "Cartan-DEC wave coherence and vortex suppression show zero difference between N3 Slow-Wave Sleep and Wake/REM "
            "(paired p >= 0.05) once chin EMG is controlled, or respiratory rate shows zero within-night association."
        ),
        sharpest_disconfirmer=(
            "Test within-subject paired N3 vs Wake and N3 vs REM across all N nights on both real and channel-shuffled "
            "spatial nulls while partialing simultaneous chin EMG (PSG_EMG) and checking respiratory-belt coherence."
        ),
        success_threshold="N3 Slow-Wave Sleep differs from Wake/REM in delta/alpha Cartan-DEC topology at paired p < 1e-3 surviving chin-EMG control across >=16 nights",
        falsification_threshold="N3 vs Wake/REM Cartan-DEC differences vanish (p >= 0.05) after chin-EMG adjustment or fail spatial-shuffle null",
        sealed_holdout="OpenNeuro ds005555 (Bitbrain BOAS, Spain, CC0) completely unseen across v1.0-v2.1 development",
        grade_scope="6-channel clinical 10-20 PSG montage (4 oriented scalp triangles); high-density 64-ch overnight post-SKY polysomnography remains prospective clinical study.",
    ),
]


if __name__ == "__main__":
    ledger = preregister_contracts(V2_FRONTIER_CONTRACTS)
    print(f"Pre-registered {len(ledger['contracts'])} immutable v2.0.0 frontier contracts -> {LEDGER_PATH.relative_to(ROOT)}")
    for hid, c in ledger["contracts"].items():
        print(f"  [{hid}] sha256={c['contract_sha256'][:16]}  sealed={c['sealed_holdout'][:70]}")
