#!/usr/bin/env python3
"""
Live Multi-Cell Statistical Replication + Kabasura Kudineer Head-to-Head + K562 Hematopoietic Virtual CRISPR
using Google DeepMind CellGemma (google/cellgemma-e4b, Q6_K on ROG RTX 5070 Ti CUDA 13)
===========================================================================================================
Uses 100% DeepMind-exact prompt templates & ExpressionDecoders (zero prompt drift!):
  - Arm A ('tahoe', 6 distinct real control cells: idx 0, 16, 32, 48, 64, 80 -> paired t-tests vs D-Glucose!):
      * NAOQ19 top hits: Echitamine, Andrographolide, Glycyrrhizic acid, Withaferin A, Curcumin, Ursolic acid, Piperine (5.0 uM)
      * Kabasura Kudineer Siddha RCT bioactives: Vasicine, Costunolide, Eugenol, 6-Gingerol, Apigenin (5.0 uM)
      * Reference controls: Panobinostat (0.5 uM pos ctrl), D-Glucose (0.5 uM neg ctrl)
  - Arm B ('k562' human hematopoietic cells, 3 distinct control cells: idx 0, 33, 66):
      * Exact DeepMind kg_sentences.json CRISPRi knockdowns of our 5-cohort genome-wide REML blood hubs:
        STAT1, RELA, PARP10, SMYD5, TLR2, XAF1, ISG15, IFITM3!
"""
import json
import os
import sys
import time
import urllib.request
import numpy as np
from scipy import stats
import safetensors.torch
import torch
from torch import nn

WORK_DIR = sys.argv[1]
NAOQ_PANEL = sys.argv[2]
KABA_PANEL = sys.argv[3]
OUT_PATH = sys.argv[4]
SERVER_URL = sys.argv[5] if len(sys.argv) > 5 else "http://127.0.0.1:18499/completion"

PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)

BIO_MODULES = {
    "ctra_type1_ifn": ["IFI44", "IFI44L", "IFIT1", "IFIT2", "IFIT3", "MX1", "MX2", "OAS1", "OAS2", "OAS3", "ISG15", "STAT1", "IRF7", "RSAD2", "IFI6", "HERC5", "XAF1", "IFITM3", "ISG20", "IFI35"],
    "ctra_proinflammatory": ["IL1B", "IL6", "TNF", "PTGS2", "NFKB1", "NFKB2", "RELA", "RELB", "FOS", "FOSB", "JUN", "JUNB", "EGR1", "CXCL8", "CCL3", "CCL4", "IL1A", "TNFAIP3", "TLR2"],
    "antioxidant_nrf2": ["NFE2L2", "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "GSR", "GCLC", "GCLM", "TXN", "TXNRD1", "HMOX1", "NQO1", "PRDX1", "PRDX2", "KEAP1"],
    "reml_gold13_blood": ["XAF1", "ISG15", "IFITM3", "PARP10", "ISG20", "IFI35", "C1orf115", "S100A9", "TMSB10", "SMYD5", "RPL41", "CMTR1", "CCDC97"],
}


class ExpressionDecoder(nn.Module):
    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def load_decoder(name):
    d = os.path.join(WORK_DIR, "decoders", name)
    cfg = json.load(open(os.path.join(d, "config.json")))
    dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    dec.load_state_dict(safetensors.torch.load_file(os.path.join(d, "model.safetensors")))
    mean_deltas = json.load(open(os.path.join(d, "mean_delta_global.json")))
    return dec.eval(), mean_deltas


def top_genes(v, genes, k=1000):
    ranked = [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0]
    return " ".join(ranked[:k])


def build_prompt(pert_text, genes, ctrl_expr, baseline):
    core = (
        f"{PREAMBLE}\n\n{pert_text}\n\n"
        f"Source: {top_genes(ctrl_expr, genes)}\n\n"
        f"Mean Global prediction: {top_genes(baseline, genes)}\n"
        "Target: "
    )
    return f"<|turn>user\n{core}<turn|>\n<|turn>model\n"


def llama_complete(prompt, max_tokens=768, temperature=0.45, seed=20261207):
    payload = json.dumps({
        "prompt": prompt,
        "n_predict": max_tokens,
        "temperature": temperature,
        "seed": seed,
        "stop": ["<turn|>", "<eos>"],
        "cache_prompt": True,
    }).encode("utf-8")
    req = urllib.request.Request(SERVER_URL, data=payload, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=180) as r:
        res = json.loads(r.read().decode("utf-8"))
    return res.get("content", "").strip()


def parse_genes(text, g2i):
    up, down, seen_u, seen_d = [], [], set(), set()
    for t in text.split():
        if t.startswith("+"):
            g = t[1:].upper()
            if g in g2i and g not in seen_u:
                up.append(g); seen_u.add(g)
        elif t.startswith("-"):
            g = t[1:].upper()
            if g in g2i and g not in seen_d:
                down.append(g); seen_d.add(g)
    return up, down


def reconstruct(text, genes, ctrl_expr, baseline, decoder):
    g2i = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, g2i)
    residual_vec = np.zeros_like(baseline)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats, ctrl_vals, idxs = [], [], []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = g2i[g]
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                ctrl_vals.append(baseline[idx])
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(torch.tensor(feats, dtype=torch.float32), torch.tensor(ctrl_vals, dtype=torch.float32))
        residual_vec[idxs] = deltas.cpu().numpy().flatten()
    return up, down, residual_vec


def score_vec(genes, vec):
    g2i = {g: i for i, g in enumerate(genes)}
    sd = float(np.std(vec))
    z = (vec - float(np.mean(vec))) / sd if sd > 1e-8 else np.zeros_like(vec)
    out = {}
    for mname, mgenes in BIO_MODULES.items():
        idxs = [g2i[g] for g in mgenes if g in g2i]
        out[mname] = float(np.mean(z[idxs])) if idxs else 0.0
    out["dual_ifn_minus_nfkb"] = out["ctra_type1_ifn"] - out["ctra_proinflammatory"]
    return out


def main():
    t0 = time.time()
    print("Loading DeepMind controls_sample.json, kg_sentences.json & decoders (tahoe, k562)...", flush=True)
    controls_db = json.load(open(os.path.join(WORK_DIR, "controls_sample.json")))
    kg = json.load(open(os.path.join(WORK_DIR, "kg_sentences.json")))

    naoq_all = json.load(open(NAOQ_PANEL))
    kaba_all = json.load(open(KABA_PANEL))
    keep_naoq = {"Echitamine", "Andrographolide", "Glycyrrhizic acid", "Withaferin A", "Curcumin", "Ursolic acid", "Piperine"}
    keep_kaba = {"Vasicine", "Costunolide", "Eugenol", "6-Gingerol", "Apigenin", "D-Glucose", "Panobinostat"}

    panel = []
    seen = set()
    for item in kaba_all:
        if item["name"] in ("Panobinostat", "D-Glucose"):
            panel.append({"name": item["name"], "group": "Control", "conc": "0.5 uM", "smiles": item["smiles"]})
            seen.add(item["name"])
    for item in naoq_all:
        nm = item.get("compound") or item.get("name")
        if nm in keep_naoq and nm not in seen:
            panel.append({"name": nm, "group": "NAOQ19", "conc": "5.0 uM", "smiles": item["smiles"]})
            seen.add(nm)
    for item in kaba_all:
        nm = item["name"]
        if nm in keep_kaba and nm not in seen:
            panel.append({"name": nm, "group": "Kabasura_Kudineer", "conc": "5.0 uM", "smiles": item["smiles"]})
            seen.add(nm)
    print(f"Panel ready: {len(panel)} molecules -> {[p['name'] for p in panel]}", flush=True)

    # ===== ARM A: 6 Distinct Tahoe Control Cells (idx 0, 16, 32, 48, 64, 80) =====
    dec_t, md_t = load_decoder("tahoe")
    t_obj = controls_db["tahoe"]
    genes_t = [g.upper() for g in t_obj["genes"]]
    md_tu = {k.upper(): float(v) for k, v in md_t.items()}
    mean_vec_t = np.array([md_tu.get(g, 0.0) for g in genes_t], dtype=np.float32)

    cell_indices_t = [0, 16, 32, 48, 64, 80]
    cells_t = [(f"A549_cell_{i}", np.array(t_obj["cells"][i]["expression"], dtype=np.float32)) for i in cell_indices_t]
    print(f"Running Arm A on {len(panel)} molecules x {len(cells_t)} distinct Tahoe control cells = {len(panel)*len(cells_t)} live inferences...", flush=True)

    arm_a = {}
    for item in panel:
        nm = item["name"]
        pert = f"Drug name: {nm}\nDrug SMILES: {item['smiles']}\nConcentration: {item['conc']}"
        cell_scores = []
        up_counts, dn_counts = {}, {}
        for ci, (cname, ctrl_expr) in enumerate(cells_t):
            baseline = np.maximum(0.0, ctrl_expr + mean_vec_t)
            prompt = build_prompt(pert, genes_t, ctrl_expr, baseline)
            txt = llama_complete(prompt, max_tokens=768, temperature=0.45, seed=20261207 + ci * 31)
            up, down, res_vec = reconstruct(txt, genes_t, ctrl_expr, baseline, dec_t)
            sc = score_vec(genes_t, res_vec)
            sc["cell"] = cname
            sc["n_up"] = len(up)
            sc["n_down"] = len(down)
            cell_scores.append(sc)
            for g in up[:20]: up_counts[g] = up_counts.get(g, 0) + 1
            for g in down[:20]: dn_counts[g] = dn_counts.get(g, 0) + 1

        ifns = np.array([c["ctra_type1_ifn"] for c in cell_scores])
        nfkbs = np.array([c["ctra_proinflammatory"] for c in cell_scores])
        nrf2s = np.array([c["antioxidant_nrf2"] for c in cell_scores])
        duals = np.array([c["dual_ifn_minus_nfkb"] for c in cell_scores])
        remls = np.array([c["reml_gold13_blood"] for c in cell_scores])
        arm_a[nm] = {
            "name": nm, "group": item["group"], "conc": item["conc"], "smiles": item["smiles"],
            "n_cells": len(cells_t),
            "mean_ifn_z": round(float(ifns.mean()), 4), "sem_ifn_z": round(float(ifns.std(ddof=1) / np.sqrt(len(ifns))), 4),
            "mean_nfkb_z": round(float(nfkbs.mean()), 4), "sem_nfkb_z": round(float(nfkbs.std(ddof=1) / np.sqrt(len(nfkbs))), 4),
            "mean_nrf2_z": round(float(nrf2s.mean()), 4), "sem_nrf2_z": round(float(nrf2s.std(ddof=1) / np.sqrt(len(nrf2s))), 4),
            "mean_dual_score": round(float(duals.mean()), 4), "sem_dual_score": round(float(duals.std(ddof=1) / np.sqrt(len(duals))), 4),
            "mean_reml13_z": round(float(remls.mean()), 4),
            "mean_n_up": round(float(np.mean([c["n_up"] for c in cell_scores])), 1),
            "consistent_top_up": sorted(up_counts.items(), key=lambda kv: -kv[1])[:10],
            "consistent_top_down": sorted(dn_counts.items(), key=lambda kv: -kv[1])[:10],
            "per_cell_scores": cell_scores,
        }
        print(f"  [Arm A] {nm:18s} ({item['group']:17s}) | IFN={arm_a[nm]['mean_ifn_z']:+.3f}±{arm_a[nm]['sem_ifn_z']:.3f} | NFkB={arm_a[nm]['mean_nfkb_z']:+.3f} | Dual={arm_a[nm]['mean_dual_score']:+.3f} | NRF2={arm_a[nm]['mean_nrf2_z']:+.3f} | top+={[g for g,_ in arm_a[nm]['consistent_top_up'][:4]]} ({time.time()-t0:.0f}s)", flush=True)

    # Paired t-tests vs D-Glucose negative control across the EXACT same 6 single cells!
    gluc = arm_a["D-Glucose"]["per_cell_scores"]
    print("\n=== PAIRED 6-CELL STATISTICAL TESTS vs D-GLUCOSE NEGATIVE CONTROL ===")
    for nm, rec in arm_a.items():
        if nm == "D-Glucose":
            continue
        for mk, label in [("ctra_type1_ifn", "ifn"), ("ctra_proinflammatory", "nfkb"), ("antioxidant_nrf2", "nrf2"), ("dual_ifn_minus_nfkb", "dual"), ("reml_gold13_blood", "reml13")]:
            a = np.array([c[mk] for c in rec["per_cell_scores"]])
            b = np.array([c[mk] for c in gluc])
            t_val, p_val = stats.ttest_rel(a, b)
            rec[f"vs_glucose_{label}_t"] = round(float(t_val), 3) if np.isfinite(t_val) else 0.0
            rec[f"vs_glucose_{label}_p"] = float(f"{p_val:.4g}") if np.isfinite(p_val) else 1.0
        print(f"  {nm:18s} | Dual t={rec['vs_glucose_dual_t']:+6.2f} (p={rec['vs_glucose_dual_p']:.4g}) | IFN t={rec['vs_glucose_ifn_t']:+6.2f} (p={rec['vs_glucose_ifn_p']:.4g}) | NFkB t={rec['vs_glucose_nfkb_t']:+6.2f} (p={rec['vs_glucose_nfkb_p']:.4g}) | NRF2 t={rec['vs_glucose_nrf2_t']:+6.2f} (p={rec['vs_glucose_nrf2_p']:.4g})", flush=True)

    # ===== ARM B: Human Hematopoietic K562 Virtual CRISPRi Knockdowns (3 distinct K562 cells) =====
    dec_k, md_k = load_decoder("k562")
    k_obj = controls_db["k562"]
    genes_k = [g.upper() for g in k_obj["genes"]]
    md_ku = {k.upper(): float(v) for k, v in md_k.items()}
    mean_vec_k = np.array([md_ku.get(g, 0.0) for g in genes_k], dtype=np.float32)
    cells_k = [(f"K562_cell_{i}", np.array(k_obj["cells"][i]["expression"], dtype=np.float32)) for i in (0, 33, 66)]

    crispr_targets = ["MYC", "STAT1", "RELA", "PARP10", "SMYD5", "TLR2", "XAF1", "ISG15", "IFITM3"]
    print(f"\n[Arm B] Running exact DeepMind kg_sentences K562 CRISPRi knockdowns ({len(crispr_targets)} genes x 3 cells = {len(crispr_targets)*3} live inferences)...", flush=True)
    arm_b = {}
    for tgt in crispr_targets:
        pert = f"Gene knockdown: {kg[tgt].strip()}"
        c_scores = []
        up_c, dn_c = {}, {}
        for ci, (cname, ctrl_expr) in enumerate(cells_k):
            baseline = np.maximum(0.0, ctrl_expr + mean_vec_k)
            prompt = build_prompt(pert, genes_k, ctrl_expr, baseline)
            txt = llama_complete(prompt, max_tokens=768, temperature=0.45, seed=20261400 + ci * 29)
            up, down, res_vec = reconstruct(txt, genes_k, ctrl_expr, baseline, dec_k)
            sc = score_vec(genes_k, res_vec)
            sc["cell"] = cname; sc["n_up"] = len(up); sc["n_down"] = len(down)
            sc["self_target_down_rank"] = (down.index(tgt) + 1) if tgt in down else None
            c_scores.append(sc)
            for g in up[:15]: up_c[g] = up_c.get(g, 0) + 1
            for g in down[:15]: dn_c[g] = dn_c.get(g, 0) + 1
        arm_b[tgt] = {
            "target": tgt, "dataset": "k562", "n_cells": len(cells_k),
            "mean_ifn_z": round(float(np.mean([c["ctra_type1_ifn"] for c in c_scores])), 4),
            "mean_nfkb_z": round(float(np.mean([c["ctra_proinflammatory"] for c in c_scores])), 4),
            "mean_nrf2_z": round(float(np.mean([c["antioxidant_nrf2"] for c in c_scores])), 4),
            "mean_reml13_z": round(float(np.mean([c["reml_gold13_blood"] for c in c_scores])), 4),
            "self_target_down_ranks": [c["self_target_down_rank"] for c in c_scores],
            "consistent_top_up": sorted(up_c.items(), key=lambda kv: -kv[1])[:8],
            "consistent_top_down": sorted(dn_c.items(), key=lambda kv: -kv[1])[:8],
        }
        print(f"  [K562 KD] {tgt:8s} | self_dn_rank={arm_b[tgt]['self_target_down_ranks']} | IFN={arm_b[tgt]['mean_ifn_z']:+.3f} | NFkB={arm_b[tgt]['mean_nfkb_z']:+.3f} | REML13={arm_b[tgt]['mean_reml13_z']:+.3f} | top-={[g for g,_ in arm_b[tgt]['consistent_top_down'][:4]]}", flush=True)

    out = {
        "model": "google/cellgemma-e4b (Q6_K GGUF, CUDA 13 RTX 5070 Ti, DeepMind-exact prompt templates)",
        "elapsed_s": round(time.time() - t0, 1),
        "arm_a_multicell_6cell_replication_tahoe": arm_a,
        "arm_b_k562_crispr_verified_blood_hubs": arm_b,
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL DONE in {round(time.time()-t0, 1)}s -> Saved: {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
