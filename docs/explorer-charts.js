/* SKY Open Science v3.0.0 — Five Data-Driven Interactive OWID-Style Explorers (MIT) */
(() => {
  'use strict';
  const SKY = window.SKY;
  const esc = SKY.esc;

  const COL = {
    navy: '#002147',
    navyMid: '#1d3d63',
    steel: '#426591',
    teal: '#186a65',
    tealLt: '#2a9d8f',
    cobalt: '#1d4ed8',
    amber: '#b45309',
    crimson: '#ce261e',
    purple: '#6d28d9',
    grid: '#e2eaf3',
    muted: '#4a627a',
  };

  async function loadJSON(path) {
    const r = await fetch(path);
    if (!r.ok) throw new Error(`HTTP ${r.status} for ${path}`);
    return r.json();
  }

  /* =========================================================================
     EXPLORER 1: 11,045-GENE HUMAN BLOOD TRANSCRIPTOMICS (LIVE GZIP STREAM!)
     ========================================================================= */
  async function initBloodExplorer() {
    const badge = document.getElementById('blood-load-badge');
    const svg = document.getElementById('svg-blood');
    const searchInput = document.getElementById('gene-search-input');
    const datalist = document.getElementById('gene-datalist');
    let allGenes = [];
    const bySym = new Map();

    // Load summary + Wave A1 SSIAR audit + Frontier F1 deconvolution + Frontier F2 human genetics + Frontier F5 MR + Frontier F9 Single-Cell MR
    const [summary, ssiarMod, f1Deconv, f2Gen, f5Mr, f9ScMr] = await Promise.all([
      loadJSON('assets/data/gene_level_5cohort_REML_summary.json'),
      loadJSON('assets/data/ssiar_molecular_modules_audit_N709.json'),
      loadJSON('assets/data/f1_blood_deconvolution_N709.json'),
      loadJSON('assets/data/f2_human_genetics_causality.json'),
      loadJSON('assets/data/f5_twosample_cis_mr.json'),
      loadJSON('assets/data/f9_single_cell_immune_eqtl_mr.json'),
    ]);
    const hubSyms = ['XAF1', 'ISG15', 'IFITM3', 'IFI44L', 'OAS2', 'PARP10', 'SMYD5', 'TLR2', 'STS', 'GLDC'];
    let curView = 'hubs';
    let selectedSym = 'XAF1';

    function indexRows(rows) {
      allGenes = rows;
      bySym.clear();
      rows.forEach(r => bySym.set(r.symbol.toUpperCase(), r));
    }

    // Seed immediately from summary so first paint is instant
    indexRows(summary.top25_strict_gold_genes.concat(summary.top20_overall_reml || []));

    function currentList() {
      if (curView === 'strict') return summary.top25_strict_gold_genes.slice(0, 13);
      if (curView === 'down') {
        return allGenes.filter(r => r.hedges_g_RE < 0).sort((a, b) => a.Z_RE - b.Z_RE).slice(0, 10);
      }
      const list = hubSyms.map(s => bySym.get(s)).filter(Boolean);
      return list.length ? list : summary.top25_strict_gold_genes.slice(0, 10);
    }

    function renderBloodChart() {
      if (curView === 'ssiar') {
        const mods = [
          ['positive_control_type1_ifn', 'Type-I IFN (Positive Ctrl)'],
          ['pparg_nfkb_brakes_incl_PARP10_SMYD5', 'NF-κB Brakes (+PARP10/SMYD5, G22!)'],
          ['pparg_nfkb_brakes_strict_out_of_sample', 'NF-κB Brakes (Strict Out-of-Sample)'],
          ['gut_brain_mucosal_VAM2021_FD2025', 'Gut-Brain Mucosal (VAM/FD)'],
          ['proinflammatory_nfkb_tlr_Bhaskar2023_Ramamoorthy2020', 'Pro-Inflam NF-κB/TLR (Bhaskar 23)'],
          ['telomere_shelterin_Mony2024', 'Telomere / Shelterin (Mony 24)'],
          ['cytoskeletal_reorg_Mony2025_Day30', 'Cytoskeletal Day-30 (Mony 25)'],
          ['antioxidant_sod_nrf2_Bhaskar2023_Sharma2008', 'Antioxidant/SOD/NRF2 (Bhaskar 23)'],
        ];
        const W = 980, H = 340, padL = 260, padR = 175, padT = 24, padB = 38;
        const zMin = -1.2, zMax = 3.0;
        const sx = v => padL + ((v - zMin) / (zMax - zMin)) * (W - padL - padR);
        const rowH = (H - padT - padB) / mods.length;
        let out = '';
        [-1, 0, 1, 2, 3].forEach(t => {
          const x = sx(t).toFixed(1);
          out += `<line x1="${x}" y1="${padT}" x2="${x}" y2="${H - padB}" stroke="${t === 0 ? COL.navy : COL.grid}" stroke-width="${t === 0 ? 1.3 : 1}"/>`;
          out += `<text x="${x}" y="${H - padB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${t > 0 ? '+' : ''}${t.toFixed(1)}</text>`;
        });
        mods.forEach(([mk, lbl], i) => {
          const m = ssiarMod.modules[mk];
          const ym = padT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.62);
          const x0 = sx(0), x1 = sx(m.mean_REML_Z);
          const col = mk === 'positive_control_type1_ifn' ? COL.cobalt : (mk.includes('incl_PARP10') ? COL.amber : (m.perm_p_two_sided_10k < 0.05 ? COL.teal : COL.steel));
          const tip = `${m.source_claim}\nk = ${m.n_genes_measured_in_11045} genes in 11,045 universe\n5-cohort mean Z = ${m.mean_REML_Z > 0 ? '+' : ''}${m.mean_REML_Z.toFixed(3)} (10k perm p = ${m.perm_p_two_sided_10k.toFixed(4)})\nGSE66824 IBS/IBD mean t = ${m.cohort_GSE66824_IBS_mean_t > 0 ? '+' : ''}${m.cohort_GSE66824_IBS_mean_t.toFixed(2)} (p = ${m.cohort_GSE66824_IBS_perm_p.toFixed(4)})\nGSE348248 chronic SKY mean t = ${m.cohort_GSE348248_chronic_SKY_mean_t} (p = ${m.cohort_GSE348248_chronic_SKY_perm_p})`;
          out += `<g data-tip-title="${esc(lbl)}" data-tip="${esc(tip)}">`;
          out += `<text x="${padL - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          out += `<rect x="${Math.min(x0, x1).toFixed(1)}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(3, Math.abs(x1 - x0)).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          const tag = mk.includes('incl_PARP10') ? 'G22 circularity trap!' : (m.cohort_GSE66824_IBS_perm_p < 0.03 ? `IBS p=${m.cohort_GSE66824_IBS_perm_p.toFixed(4)}` : (m.cohort_GSE348248_chronic_SKY_perm_p < 0.05 ? `Chr p=${m.cohort_GSE348248_chronic_SKY_perm_p.toFixed(3)}` : `p=${m.perm_p_two_sided_10k.toFixed(3)} (${m.verdict === 'NULL_IN_N709_BLOOD' ? 'NULL' : 'UP'})`));
          out += `<text x="${W - padR + 8}" y="${(ym + 4).toFixed(1)}" font-size="10" font-family="JetBrains Mono,monospace" fill="${mk.includes('incl_PARP10') ? COL.crimson : COL.muted}">${esc(tag)}</text>`;
          out += `</g>`;
        });
        out += `<text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">Mean 5-Cohort REML Z across 11,045 Blood Genes (10,000-Draw Matched-Size Permutation, Guard G22)</text>`;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        svg.innerHTML = out;
        SKY.bindTooltips(svg);
        const headers = ['SSIAR Claim Module', 'Genes (k)', 'Mean REML Z', '10k Perm p', 'GSE66824 IBS t (p)', 'GSE348248 Chronic t (p)', 'Verdict'];
        const rows = mods.map(([mk, lbl]) => {
          const m = ssiarMod.modules[mk];
          return [lbl, m.n_genes_measured_in_11045, m.mean_REML_Z.toFixed(3), m.perm_p_two_sided_10k.toFixed(4), `${m.cohort_GSE66824_IBS_mean_t.toFixed(2)} (${m.cohort_GSE66824_IBS_perm_p.toFixed(4)})`, `${m.cohort_GSE348248_chronic_SKY_mean_t} (${m.cohort_GSE348248_chronic_SKY_perm_p})`, m.verdict];
        });
        SKY.setTable('tbl-blood', headers, rows);
        SKY.csvBuilders.blood = () => ({ filename: 'sky-ssiar-molecular-audit-N709.csv', headers, rows });
        return;
      }

      if (curView === 'deconv') {
        const hubs = f1Deconv.core_hubs_raw_vs_cell_adjusted;
        const W = 980, H = 370, padL = 105, padR = 165, padT = 28, padB = 42;
        const zMin = -5.2, zMax = 5.4;
        const sx = v => padL + ((v - zMin) / (zMax - zMin)) * (W - padL - padR);
        const x0 = sx(0);
        const rowH = (H - padT - padB) / hubs.length;
        let out = '';
        [-5, -4, -2, 0, 2, 4].forEach(t => {
          const x = sx(t).toFixed(1);
          out += `<line x1="${x}" y1="${padT}" x2="${x}" y2="${H - padB}" stroke="${t === 0 ? COL.navy : COL.grid}" stroke-width="${t === 0 ? 1.3 : 1}"/>`;
          out += `<text x="${x}" y="${H - padB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${t > 0 ? '+' : ''}${t}</text>`;
        });
        [-1.96, 1.96].forEach(t => { out += `<line x1="${sx(t).toFixed(1)}" y1="${padT}" x2="${sx(t).toFixed(1)}" y2="${H - padB}" stroke="${COL.steel}" stroke-dasharray="4,3"/>`; });
        hubs.forEach((h, i) => {
          const ym = padT + (i + 0.5) * rowH;
          const zr = h.Z_REML_raw, za = h.Z_REML_cell_adj;
          const tip = `${h.gene} (N=711 6-lineage NNLS deconvolution, Guard G25)\nRAW 5-cohort REML Z = ${zr > 0 ? '+' : ''}${zr.toFixed(2)} (p=${h.p_REML_raw})\nCELL-ADJUSTED REML Z = ${za > 0 ? '+' : ''}${za.toFixed(2)} (p=${h.p_REML_cell_adj})\nAttenuation = ${h.attenuation_pct}% (negative = sharpened after removing neutrophil noise!)\nChronic SKY GSE348248 raw->adj: ${h.t_G348_chronic_raw_vs_adj ? h.t_G348_chronic_raw_vs_adj.join(' -> ') : 'n/a'}`;
          out += `<g data-tip-title="${esc(h.gene)} (F1 Deconvolution)" data-tip="${esc(tip)}">`;
          out += `<text x="${padL - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navyMid}">${esc(h.gene)}</text>`;
          out += `<rect x="${Math.min(x0, sx(zr)).toFixed(1)}" y="${(ym - 7.5).toFixed(1)}" width="${Math.max(2, Math.abs(sx(zr) - x0)).toFixed(1)}" height="6.5" fill="${COL.steel}" opacity="0.6" rx="1.5"/>`;
          out += `<rect x="${Math.min(x0, sx(za)).toFixed(1)}" y="${(ym + 0.5).toFixed(1)}" width="${Math.max(2, Math.abs(sx(za) - x0)).toFixed(1)}" height="7.5" fill="${h.survives_cell_adj_p05 ? (za < 0 ? COL.crimson : COL.teal) : COL.amber}" rx="1.5"/>`;
          const note = h.survives_cell_adj_p05 ? `${za > 0 ? '+' : ''}${za.toFixed(2)} (INTRACELLULAR)` : `${za > 0 ? '+' : ''}${za.toFixed(2)} (attenuated)`;
          out += `<text x="${W - padR + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${h.survives_cell_adj_p05 ? COL.navy : COL.muted}">${esc(note)}</text>`;
          out += `</g>`;
        });
        out += `<text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">F1 Guard G25 (r=${f1Deconv.gse174083_our_nnls_adj_vs_authors_cibersortx_r} vs CIBERSORTx): Gray = RAW Z · Solid = Cell-Adjusted Intracellular Z</text>`;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        svg.innerHTML = out;
        SKY.bindTooltips(svg);
        const headers = ['Gene', 'Z_REML Raw', 'Z_REML Cell-Adj', 'p Cell-Adj', 'Attenuation (%)', 'Survives p<0.05', 'Chronic SKY t (Raw->Adj)'];
        const rows = hubs.map(h => [h.gene, h.Z_REML_raw, h.Z_REML_cell_adj, h.p_REML_cell_adj, h.attenuation_pct, h.survives_cell_adj_p05 ? 'YES' : 'NO', h.t_G348_chronic_raw_vs_adj ? h.t_G348_chronic_raw_vs_adj.join(' -> ') : '—']);
        SKY.setTable('tbl-blood', headers, rows);
        SKY.csvBuilders.blood = () => ({ filename: 'sky-f1-blood-deconvolution-N711.csv', headers, rows });
        return;
      }

      if (curView === 'genetics') {
        const gs = f2Gen.genes;
        const W = 980, H = 370, padL = 105, padR = 230, padT = 28, padB = 42;
        const xMax = 2.7;
        const sx = v => padL + (Math.min(xMax, Math.max(0, v)) / xMax) * (W - padL - padR);
        const rowH = (H - padT - padB) / gs.length;
        let out = '';
        [0, 0.35, 0.6, 1.0, 1.5, 2.0, 2.5].forEach(t => {
          const x = sx(t).toFixed(1);
          const isHaz = t === 0.35;
          out += `<line x1="${x}" y1="${padT}" x2="${x}" y2="${H - padB}" stroke="${isHaz ? COL.crimson : COL.grid}" ${isHaz ? 'stroke-dasharray="5,3" stroke-width="1.4"' : ''}/>`;
          out += `<text x="${x}" y="${H - padB + 16}" text-anchor="middle" font-size="10.5" fill="${isHaz ? COL.crimson : COL.muted}" font-family="JetBrains Mono,monospace">${t.toFixed(t === 0.35 ? 2 : 1)}</text>`;
        });
        gs.forEach((g, i) => {
          const ym = padT + (i + 0.5) * rowH, bh = Math.min(16, rowH * 0.62);
          const loeuf = g.gnomad_constraint.LOEUF_oe_lof_upper ?? 0;
          const col = loeuf < 0.35 ? COL.crimson : (g.tractability.clinical_stage.includes('Phase') ? COL.cobalt : (loeuf < 0.6 ? COL.amber : COL.teal));
          const topD = g.top5_hard_genetic_diseases[0] ? `${g.top5_hard_genetic_diseases[0].disease_name} (${g.top5_hard_genetic_diseases[0].max_genetic_source}=${g.top5_hard_genetic_diseases[0].max_genetic_score})` : 'None';
          const tip = `${g.symbol} (${g.ensembl_id})\n${g.sky_f1_role}\ngnomAD v4 LOEUF = ${loeuf} (pLI=${g.gnomad_constraint.pLI})\nOpen Targets Hard Genetic Hits = ${g.opentargets_hard_genetic_hits_in_top100} (Lit-only stripped = ${g.opentargets_lit_only_in_top100})\nGTEx Whole Blood cis-eQTLs = ${g.gtex_whole_blood_cis_eqtl_count} (WB TPM=${g.gtex_v10_median_tpm.Whole_Blood ?? 'n/a'}, Brain=${g.gtex_v10_median_tpm.Brain_Cortex ?? 'n/a'})\nStage: ${g.tractability.clinical_stage}\nTop Genetic Disease: ${topD}`;
          out += `<g data-tip-title="${esc(g.symbol)} (F2 Human Genetics)" data-tip="${esc(tip)}">`;
          out += `<text x="${padL - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navyMid}">${esc(g.symbol)}</text>`;
          out += `<rect x="${padL}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, sx(loeuf) - padL).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          const lbl = `Gen=${g.opentargets_hard_genetic_hits_in_top100} · eQTL=${g.gtex_whole_blood_cis_eqtl_count} · ${loeuf < 0.35 ? 'LoF HAZARD' : (g.tractability.clinical_stage.includes('Phase') ? 'Phase 2/3' : 'LoF-safe')}`;
          out += `<text x="${W - padR + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${loeuf < 0.35 ? COL.crimson : COL.navy}">${esc(lbl)}</text>`;
          out += `</g>`;
        });
        out += `<text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">gnomAD v4 LOEUF Constraint (Red dashed <0.35 = LoF-Intolerant Hazard) · Guard G26: 159 Lit-Only Hits Stripped</text>`;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        svg.innerHTML = out;
        SKY.bindTooltips(svg);
        const headers = ['Gene', 'Hard Gen Hits', 'Lit Stripped', 'Blood cis-eQTLs', 'WB / Brain TPM', 'gnomAD LOEUF', 'pLI', 'Stage', 'Top Hard Genetic Disease'];
        const rows = gs.map(g => [
          g.symbol, g.opentargets_hard_genetic_hits_in_top100, g.opentargets_lit_only_in_top100,
          g.gtex_whole_blood_cis_eqtl_count, `${g.gtex_v10_median_tpm.Whole_Blood ?? '—'} / ${g.gtex_v10_median_tpm.Brain_Cortex ?? '—'}`,
          g.gnomad_constraint.LOEUF_oe_lof_upper, g.gnomad_constraint.pLI, g.tractability.clinical_stage,
          g.top5_hard_genetic_diseases[0] ? g.top5_hard_genetic_diseases[0].disease_name : '—'
        ]);
        SKY.setTable('tbl-blood', headers, rows);
        SKY.csvBuilders.blood = () => ({ filename: 'sky-f2-human-genetics-causality.csv', headers, rows });
        return;
      }

      if (curView === 'mr') {
        // Pick diverse top exact-lead colocalized MR hits across hubs (deduplicated by gene+short trait)
        const seen = new Set();
        const picked = [];
        for (const h of f5Mr.top20_exact_lead_colocalized_MR_hits) {
          const shortT = h.gwas_trait.replace(/\s*\(.*?\)\s*/g, '').slice(0, 34);
          const key = `${h.gene}|${shortT.slice(0, 14)}`;
          if (seen.has(key)) continue;
          seen.add(key);
          picked.push({ ...h, shortT });
          if (picked.length >= 11) break;
        }
        const W = 980, H = 370, padL = 268, padR = 175, padT = 24, padB = 40;
        const zLim = 13.5;
        const sx = v => padL + ((Math.max(-zLim, Math.min(zLim, v)) + zLim) / (2 * zLim)) * (W - padL - padR);
        const x0 = sx(0), rowH = (H - padT - padB) / Math.max(1, picked.length);
        let out = '';
        [-12, -8, -4, 0, 4, 8, 12].forEach(z => {
          out += `<line x1="${sx(z).toFixed(1)}" y1="${padT}" x2="${sx(z).toFixed(1)}" y2="${H - padB}" stroke="${z === 0 ? COL.navy : COL.grid}" stroke-width="${z === 0 ? 1.3 : 1}"/>`;
          out += `<text x="${sx(z).toFixed(1)}" y="${H - padB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${z > 0 ? '+' : ''}${z}</text>`;
        });
        picked.forEach((h, i) => {
          const ym = padT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.62);
          const zc = Math.max(-zLim, Math.min(zLim, h.wald_z_mr));
          const col = h.wald_beta_mr < 0 ? COL.teal : COL.cobalt;
          const lbl = `${h.gene} → ${h.shortT}`;
          const tip = `${h.gene} (${h.eqtl_rsid}, F=${h.F_stat}) → ${h.gwas_trait}\nExact-lead Wald β_MR = ${h.wald_beta_mr > 0 ? '+' : ''}${h.wald_beta_mr} ± ${h.wald_se_mr} (Z=${h.wald_z_mr}, p=${Number(h.wald_p_mr).toExponential(2)})\nColoc PP.H4 = ${h.coloc_PP_H4.toFixed(3)} vs PP.H3 = ${h.coloc_PP_H3.toFixed(3)} · Steiger PASS\nGWAS N = ${h.gwas_n.toLocaleString()} (${h.gwas_study})`;
          out += `<g data-tip-title="${esc(h.gene)} → ${esc(h.shortT)} (F5 MR)" data-tip="${esc(tip)}">`;
          out += `<text x="${padL - 8}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="10.4" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          out += `<rect x="${Math.min(x0, sx(zc)).toFixed(1)}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(3, Math.abs(sx(zc) - x0)).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          out += `<text x="${W - padR + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.6" font-family="JetBrains Mono,monospace" fill="${COL.navy}">β=${h.wald_beta_mr > 0 ? '+' : ''}${h.wald_beta_mr.toFixed(3)} · H4=${h.coloc_PP_H4.toFixed(2)}</text>`;
          out += `</g>`;
        });
        out += `<text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.8" fill="${COL.navyMid}">F5 Two-Sample Cis-eQTL Wald MR Z-Score (Guard G28: F≥10, Steiger PASS, PP.H4≥0.75; 179 LD-Confounded Pairs Rejected)</text>`;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        svg.innerHTML = out;
        SKY.bindTooltips(svg);
        const headers = ['SKY Hub', 'SKY Dir', 'Blood CS', 'Coloc (H4≥0.75)', 'Exact Lead MR', 'LD Rejected (G28)', 'Top Causal Colocalized Trait'];
        const rows = f5Mr.per_gene_mr_and_coloc.map(g => [
          g.gene, g.sky_f1_direction > 0 ? 'UP' : 'DOWN', g.blood_immune_eqtl_credible_sets_scanned,
          g.n_causal_colocalized_unique_traits, g.n_exact_lead_matched_mr_hits, g.n_ld_confounded_rejected_H3,
          g.top5_causal_colocalized_traits[0] ? `${g.top5_causal_colocalized_traits[0].gwas_trait} (H4=${g.top5_causal_colocalized_traits[0].coloc_PP_H4})` : 'None'
        ]);
        SKY.setTable('tbl-blood', headers, rows);
        SKY.csvBuilders.blood = () => ({ filename: 'sky-f5-twosample-cis-mr.csv', headers, rows });
        return;
      }

      if (curView === 'scmr') {
        const gs = f9ScMr.per_gene_lineage_mr;
        const W = 980, H = 365, padL = 108, padR = 235, padT = 26, padB = 42;
        const maxC = Math.max(25, ...gs.map(g => g.n_lineage_coloc_traits));
        const sx = v => padL + (v / (maxC * 1.06)) * (W - padL - padR);
        const rowH = (H - padT - padB) / gs.length;
        const compCol = {
          MYELOID_INNATE: COL.teal,
          ADAPTIVE_T_CELL: COL.cobalt,
          ADAPTIVE_B_CELL: COL.purple,
          INNATE_LYMPHOID_NK: COL.amber,
          NONE: COL.steel,
        };
        let out = '';
        [0, 50, 100, 150, 200].filter(v => v <= maxC * 1.05).forEach(v => {
          out += `<line x1="${sx(v).toFixed(1)}" y1="${padT}" x2="${sx(v).toFixed(1)}" y2="${H - padB}" stroke="${COL.grid}"/>`;
          out += `<text x="${sx(v).toFixed(1)}" y="${H - padB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
        });
        gs.forEach((g, i) => {
          const ym = padT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.62);
          const col = compCol[g.dominant_compartment] || COL.steel;
          const topH = g.top5_lineage_hits && g.top5_lineage_hits[0]
            ? `${g.top5_lineage_hits[0].lineage}: ${g.top5_lineage_hits[0].gwas_trait} (H4=${g.top5_lineage_hits[0].coloc_PP_H4})`
            : 'No coloc >= 0.75';
          const tip = `${g.gene} — Dominant Compartment: ${g.dominant_compartment}\nOneK1K/sceQTL CS: ${g.sceqtl_cs_scanned} · Purified Lineage CS: ${g.purified_immune_eqtl_cs_scanned}\nLineage Coloc Hits (PP.H4>=0.75): ${g.n_lineage_coloc_traits} · Exact-Lead MR: ${g.n_exact_lead_mr}\nLD Confounds Rejected (G28/G31): ${g.n_ld_confounded_rejected_G28}\nTop Hit: ${topH}`;
          out += `<g data-tip-title="${esc(g.gene)} (F9 Single-Cell Immune MR)" data-tip="${esc(tip)}">`;
          out += `<text x="${padL - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navyMid}">${esc(g.gene)}</text>`;
          out += `<rect x="${padL}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, sx(g.n_lineage_coloc_traits) - padL).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          const note = `${g.dominant_compartment.replace(/_/g, ' ')} · ${g.n_lineage_coloc_traits} coloc · ${g.n_exact_lead_mr} MR`;
          out += `<text x="${W - padR + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${col}">${esc(note)}</text>`;
          out += `</g>`;
        });
        out += `<text x="${(padL + W - padR) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.8" fill="${COL.navyMid}">F9 Cell-Type-Resolved Immune eQTL MR (Guard G31): ${f9ScMr.summary.total_lineage_resolved_coloc_hits} Coloc Hits · ${f9ScMr.summary.total_exact_lead_lineage_MR_hits} Exact MR · ${f9ScMr.summary.total_LD_confounded_rejected_G28} LD Rejected</text>`;
        svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
        svg.innerHTML = out;
        SKY.bindTooltips(svg);
        const headers = ['SKY Hub', 'Dominant Compartment', 'sceQTL CS', 'Purified CS', 'Coloc (H4≥0.75)', 'Exact MR', 'LD Rejected', 'Top Lineage-Trait Hit'];
        const rows = gs.map(g => [
          g.gene, g.dominant_compartment, g.sceqtl_cs_scanned, g.purified_immune_eqtl_cs_scanned,
          g.n_lineage_coloc_traits, g.n_exact_lead_mr, g.n_ld_confounded_rejected_G28,
          g.top5_lineage_hits && g.top5_lineage_hits[0] ? `${g.top5_lineage_hits[0].lineage} → ${g.top5_lineage_hits[0].gwas_trait}` : 'None'
        ]);
        SKY.setTable('tbl-blood', headers, rows);
        SKY.csvBuilders.blood = () => ({ filename: 'sky-f9-single-cell-immune-mr.csv', headers, rows });
        return;
      }

      const list = currentList();
      const W = 980, H = Math.max(300, 62 + list.length * 29);
      svg.setAttribute('viewBox', `0 0 ${W} ${H}`);
      const padL = 105, padR = 95, padT = 22, padB = 34;
      const gMin = -0.52, gMax = 0.62;
      const sx = v => padL + ((v - gMin) / (gMax - gMin)) * (W - padL - padR);
      const rowH = (H - padT - padB) / Math.max(1, list.length);

      let out = '';
      [-0.4, -0.2, 0, 0.2, 0.4, 0.6].forEach(t => {
        const x = sx(t).toFixed(1);
        out += `<line x1="${x}" y1="${padT}" x2="${x}" y2="${H - padB}" stroke="${t === 0 ? COL.navy : COL.grid}" stroke-width="${t === 0 ? 1.3 : 1}" ${t === 0 ? 'stroke-dasharray="4,3"' : ''}/>`;
        out += `<text x="${x}" y="${H - padB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${t > 0 ? '+' : ''}${t.toFixed(1)}</text>`;
      });

      list.forEach((r, i) => {
        const yMid = padT + (i + 0.5) * rowH;
        const barH = Math.min(18, rowH * 0.62);
        const x0 = sx(0), x1 = sx(r.hedges_g_RE);
        const ciLo = sx(r.hedges_g_RE - 1.96 * r.se_RE);
        const ciHi = sx(r.hedges_g_RE + 1.96 * r.se_RE);
        const col = r.fdr_RE < 0.05 ? COL.cobalt : (r.hedges_g_RE > 0 ? COL.teal : COL.crimson);
        const isSel = r.symbol.toUpperCase() === selectedSym;
        const tip = `Hedges' g = ${r.hedges_g_RE > 0 ? '+' : ''}${Number(r.hedges_g_RE).toFixed(3)} (±${(1.96 * r.se_RE).toFixed(3)})\nZ_RE = ${Number(r.Z_RE).toFixed(2)}, FDR = ${Number(r.fdr_RE).toExponential(2)}\nI² = ${Number(r.I2_pct).toFixed(1)}%, LOCO max p = ${Number(r.loco_max_p).toFixed(4)}\nClick bar to inspect all 6 labs`;

        if (isSel) {
          out += `<rect x="4" y="${(yMid - rowH / 2 + 1).toFixed(1)}" width="${W - 8}" height="${(rowH - 2).toFixed(1)}" fill="#eaf1ff" rx="3"/>`;
        }
        out += `<g class="blood-row" data-sym="${esc(r.symbol)}" data-tip-title="${esc(r.symbol)}" data-tip="${esc(tip)}">`;
        out += `<text x="${padL - 10}" y="${(yMid + 4).toFixed(1)}" text-anchor="end" font-size="12" font-weight="700" font-family="JetBrains Mono,monospace" fill="${isSel ? COL.navy : COL.navyMid}">${esc(r.symbol)}${r.fdr_RE < 0.05 ? ' **' : ''}</text>`;
        out += `<rect x="${Math.min(x0, x1).toFixed(1)}" y="${(yMid - barH / 2).toFixed(1)}" width="${Math.max(2, Math.abs(x1 - x0)).toFixed(1)}" height="${barH.toFixed(1)}" fill="${col}" rx="2" opacity="0.92"/>`;
        out += `<line x1="${ciLo.toFixed(1)}" y1="${yMid.toFixed(1)}" x2="${ciHi.toFixed(1)}" y2="${yMid.toFixed(1)}" stroke="${COL.navy}" stroke-width="1.3"/>`;
        out += `<line x1="${ciLo.toFixed(1)}" y1="${(yMid - 4).toFixed(1)}" x2="${ciLo.toFixed(1)}" y2="${(yMid + 4).toFixed(1)}" stroke="${COL.navy}" stroke-width="1.3"/>`;
        out += `<line x1="${ciHi.toFixed(1)}" y1="${(yMid - 4).toFixed(1)}" x2="${ciHi.toFixed(1)}" y2="${(yMid + 4).toFixed(1)}" stroke="${COL.navy}" stroke-width="1.3"/>`;
        out += `<text x="${W - padR + 8}" y="${(yMid + 4).toFixed(1)}" font-size="11" font-family="JetBrains Mono,monospace" fill="${COL.muted}">Z=${r.Z_RE > 0 ? '+' : ''}${Number(r.Z_RE).toFixed(2)}</text>`;
        out += `</g>`;
      });

      out += `<text x="${(padL + W - padR) / 2}" y="${H - 4}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">Random-Effects Hedges' g (± 95% CI; ** = genome-wide FDR &lt; 0.05)</text>`;
      svg.innerHTML = out;
      SKY.bindTooltips(svg);

      svg.querySelectorAll('.blood-row').forEach(g => {
        g.addEventListener('click', () => selectGene(g.dataset.sym));
      });

      const headers = ['Gene', "Hedges' g", 'SE', 'Z_RE', 'FDR', 'I² (%)', 'LOCO max p', 'SKY 2h t', 'Retreat t'];
      const rows = list.map(r => [
        r.symbol, Number(r.hedges_g_RE).toFixed(3), Number(r.se_RE).toFixed(3),
        Number(r.Z_RE).toFixed(2), Number(r.fdr_RE).toExponential(2),
        Number(r.I2_pct).toFixed(1), Number(r.loco_max_p).toFixed(4),
        Number(r.t_G447_SKY).toFixed(2), Number(r.t_G174).toFixed(2)
      ]);
      SKY.setTable('tbl-blood', headers, rows);
      SKY.csvBuilders.blood = () => ({ filename: `sky-blood-reml-${curView}.csv`, headers, rows });
    }

    function selectGene(sym) {
      const row = bySym.get(String(sym).toUpperCase());
      if (!row) return;
      selectedSym = row.symbol.toUpperCase();
      document.getElementById('gi-title').textContent = `${row.symbol} — 6-Laboratory Per-Cohort Trajectory`;
      document.getElementById('gi-stats').textContent =
        `g = ${row.hedges_g_RE > 0 ? '+' : ''}${Number(row.hedges_g_RE).toFixed(3)} · Z = ${Number(row.Z_RE).toFixed(2)} · FDR = ${Number(row.fdr_RE).toExponential(2)} · I² = ${Number(row.I2_pct).toFixed(1)}% · Same-sign = ${row.cohorts_same_sign_of_5}/5`;

      document.querySelectorAll('.gene-chip').forEach(c => c.classList.toggle('active', c.dataset.gene.toUpperCase() === selectedSym));

      const cohorts = [
        { k: 't_G174', lbl: 'GSE174083\nRetreat 8d', longi: true },
        { k: 't_G447_SKY', lbl: 'GSE44777\nSKY 2h RCT', longi: true },
        { k: 't_G10041', lbl: 'GSE10041\nHarvard 8wk', longi: true },
        { k: 't_G66824', lbl: 'GSE66824\nIBS/IBD 9wk', longi: true },
        { k: 't_G252_twins', lbl: 'GSE252632\nTwins 7d', longi: true },
        { k: 't_G348_chronic', lbl: 'GSE348248\nChronic (G2)', longi: false },
      ];
      const vals = cohorts.map(c => Number(row[c.k] || 0));
      const maxAbs = Math.max(2.5, ...vals.map(Math.abs)) * 1.18;
      const gSvg = document.getElementById('svg-gene-cohorts');
      const W = 940, H = 135, padL = 44, padR = 16, padT = 16, padB = 34;
      const sy = v => padT + ((maxAbs - v) / (2 * maxAbs)) * (H - padT - padB);
      const y0 = sy(0);
      const slot = (W - padL - padR) / cohorts.length;

      let s = `<line x1="${padL}" y1="${y0.toFixed(1)}" x2="${W - padR}" y2="${y0.toFixed(1)}" stroke="${COL.navy}" stroke-width="1.2"/>`;
      [-maxAbs * 0.7, maxAbs * 0.7].forEach(tv => {
        const y = sy(tv);
        s += `<line x1="${padL}" y1="${y.toFixed(1)}" x2="${W - padR}" y2="${y.toFixed(1)}" stroke="${COL.grid}" stroke-width="1"/>`;
        s += `<text x="${padL - 6}" y="${(y + 3).toFixed(1)}" text-anchor="end" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${tv > 0 ? '+' : ''}${tv.toFixed(1)}</text>`;
      });
      cohorts.forEach((c, idx) => {
        const v = vals[idx];
        const cx = padL + (idx + 0.5) * slot;
        const bw = Math.min(72, slot * 0.54);
        const yv = sy(v);
        const col = !c.longi ? COL.steel : (v >= 0 ? COL.teal : COL.crimson);
        const tip = `${c.lbl.replace('\n', ' ')}: t = ${v > 0 ? '+' : ''}${v.toFixed(2)}${c.longi ? ' (included in 5-cohort REML)' : ' (cross-sectional — separated by Guard G2)'}`;
        s += `<g data-tip-title="${esc(row.symbol)} · ${esc(c.lbl.split('\n')[0])}" data-tip="${esc(tip)}">`;
        s += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${Math.min(y0, yv).toFixed(1)}" width="${bw.toFixed(1)}" height="${Math.max(2, Math.abs(yv - y0)).toFixed(1)}" fill="${col}" ${!c.longi ? 'fill-opacity="0.45" stroke="' + COL.steel + '" stroke-dasharray="3,2"' : 'fill-opacity="0.9"'} rx="2"/>`;
        s += `<text x="${cx.toFixed(1)}" y="${(v >= 0 ? Math.min(y0, yv) - 4 : Math.max(y0, yv) + 11).toFixed(1)}" text-anchor="middle" font-size="10.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">${v > 0 ? '+' : ''}${v.toFixed(2)}</text>`;
        const lines = c.lbl.split('\n');
        s += `<text x="${cx.toFixed(1)}" y="${H - 18}" text-anchor="middle" font-size="10" font-weight="700" fill="${COL.navyMid}">${esc(lines[0])}</text>`;
        s += `<text x="${cx.toFixed(1)}" y="${H - 5}" text-anchor="middle" font-size="9.5" fill="${COL.muted}">${esc(lines[1])}</text>`;
        s += `</g>`;
      });
      gSvg.innerHTML = s;
      SKY.bindTooltips(gSvg);
      renderBloodChart();
    }

    document.querySelectorAll('[data-blood-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        curView = btn.dataset.bloodView;
        document.querySelectorAll('[data-blood-view]').forEach(b => b.classList.toggle('active', b === btn));
        renderBloodChart();
      });
    });
    document.querySelectorAll('.gene-chip').forEach(ch => ch.addEventListener('click', () => selectGene(ch.dataset.gene)));
    searchInput.addEventListener('change', () => {
      const q = searchInput.value.trim().toUpperCase();
      if (bySym.has(q)) {
        selectGene(q);
        SKY.toast(`Loaded ${q} across all 6 cohorts`);
      } else if (q) {
        const hit = allGenes.find(r => r.symbol.toUpperCase().startsWith(q));
        if (hit) { selectGene(hit.symbol); searchInput.value = hit.symbol; }
        else SKY.toast(`Gene "${q}" not among 11,045 shared blood genes`);
      }
    });

    selectGene('XAF1');

    // Stream full 11,045-gene gzip CSV in browser using native DecompressionStream
    try {
      const resp = await fetch('assets/data/gene_level_5cohort_REML_meta.csv.gz');
      if (resp.ok && 'DecompressionStream' in window) {
        const text = await new Response(resp.body.pipeThrough(new DecompressionStream('gzip'))).text();
        const lines = text.trim().split('\n');
        const cols = lines[0].split(',');
        const parsed = [];
        for (let i = 1; i < lines.length; i++) {
          const parts = lines[i].split(',');
          if (parts.length < cols.length) continue;
          const obj = {};
          for (let j = 0; j < cols.length; j++) {
            obj[cols[j]] = j === 0 || j === 9 ? parts[j] : Number(parts[j]);
          }
          parsed.push(obj);
        }
        indexRows(parsed);
        badge.textContent = `${parsed.length.toLocaleString()} Genes Indexed Live`;
        const topOpts = parsed.slice(0, 250).map(r => `<option value="${esc(r.symbol)}"></option>`).join('');
        datalist.innerHTML = topOpts;
        selectGene(selectedSym);
      } else {
        badge.textContent = 'Top Hubs Loaded';
      }
    } catch {
      badge.textContent = 'Summary Mode (Offline)';
    }
  }

  /* =========================================================================
     EXPLORER 2: SKY BIOPHYSICS + PHYSIONET N=58 ECG VALIDATION
     ========================================================================= */
  async function initBiophysicsExplorer() {
    const [splitData, hrvData, altData] = await Promise.all([
      loadJSON('assets/data/barrier_depth_regime_split.json'),
      loadJSON('assets/data/physionet_meditation_hrv_validation.json'),
      loadJSON('assets/data/high_altitude_and_8protocol_biophysics.json'),
    ]);
    const BX = Object.keys(splitData).map(Number).sort((a, b) => a - b);
    const seriesKeys = ['slow_01hz', 'sky_full', 'sky_no_multirate', 'hypervent_hold', 'normal_rest'];
    const BD = {};
    seriesKeys.forEach(k => { BD[k] = BX.map(x => splitData[x.toFixed(2)][k]); });

    const interp = (xs, ys, x) => {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (let i = 0; i < xs.length - 1; i++) {
        if (x >= xs[i] && x <= xs[i + 1]) return ys[i] + ((x - xs[i]) / (xs[i + 1] - xs[i])) * (ys[i + 1] - ys[i]);
      }
      return ys[ys.length - 1];
    };

    const phys = (vt, vd, fBpm) => {
      const va = Math.max(0, fBpm * (vt - vd));
      const paco2Min = va <= 6.0 ? 35.65 : Math.max(12.5, Math.min(35.65, 11.8 + 141.0 / (va - 0.15)));
      const cbfPct = Math.max(52.0, Math.min(105.0, 100.0 * (0.55 + 0.45 / (1 + Math.exp(-(paco2Min - 28.0) / 7.2)))));
      return { va, paco2Min, cbfPct };
    };

    const slVt = document.getElementById('sl-vt');
    const slVd = document.getElementById('sl-vd');
    const slF = document.getElementById('sl-f');
    const slA = document.getElementById('sl-a');

    function updateSim() {
      const vt = +slVt.value, vd = +slVd.value, f = +slF.value, a = +slA.value;
      document.getElementById('out-vt').textContent = `${vt.toFixed(3)} L`;
      document.getElementById('out-vd').textContent = `${vd.toFixed(3)} L`;
      document.getElementById('out-f').textContent = `${f.toFixed(0)} bpm (${(f / 60).toFixed(2)} Hz)`;
      document.getElementById('out-a').textContent = a.toFixed(2);

      const { va, paco2Min, cbfPct } = phys(vt, vd, f);
      const skyEsc = interp(BX, BD.sky_full, a);
      const hzEsc = interp(BX, BD.slow_01hz, a);

      document.getElementById('val-paco2').textContent = `${paco2Min.toFixed(1)} mmHg` + (paco2Min < 24 ? ' (HAZARD)' : (paco2Min < 30 ? ' (CLIFF)' : ' (Safe)'));
      document.getElementById('val-cbf').textContent = `${cbfPct.toFixed(1)}%`;
      document.getElementById('val-va').textContent = `${va.toFixed(2)} L/min`;
      document.getElementById('box-paco2').className = 'kpi-box ' + (paco2Min < 24 ? 'danger' : (paco2Min < 30 ? 'warn' : 'safe'));
      document.getElementById('box-cbf').className = 'kpi-box ' + (cbfPct < 65 ? 'danger' : (cbfPct < 78 ? 'warn' : 'safe'));
      document.getElementById('val-rec').textContent = skyEsc >= hzEsc
        ? `SKY Full (${skyEsc.toFixed(1)}% vs ${hzEsc.toFixed(1)}%)`
        : `0.1 Hz Slow (${hzEsc.toFixed(1)}% vs ${skyEsc.toFixed(1)}%)`;

      // Deadspace SVG
      const dSvg = document.getElementById('svg-deadspace');
      const W = 470, H = 250, pL = 46, pR = 14, pT = 16, pB = 36;
      const sx = x => pL + ((x - 0.18) / 0.28) * (W - pL - pR);
      const sy = y => pT + ((42 - y) / 30) * (H - pT - pB);
      const pts = [];
      for (let x = 0.18; x <= 0.461; x += 0.005) pts.push(`${sx(x).toFixed(1)},${sy(phys(x, vd, f).paco2Min).toFixed(1)}`);
      const y24 = sy(24), cx = sx(vt), cy = sy(paco2Min);
      const dotC = paco2Min < 24 ? COL.crimson : (paco2Min < 30 ? COL.amber : COL.teal);

      dSvg.innerHTML = `
        <rect x="${pL}" y="${y24.toFixed(1)}" width="${W - pL - pR}" height="${(sy(12) - y24).toFixed(1)}" fill="#fdf0ef"/>
        ${[15, 20, 25, 30, 35, 40].map(y => `<line x1="${pL}" y1="${sy(y).toFixed(1)}" x2="${W - pR}" y2="${sy(y).toFixed(1)}" stroke="${COL.grid}"/><text x="${pL - 6}" y="${(sy(y) + 3).toFixed(1)}" text-anchor="end" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${y}</text>`).join('')}
        ${[0.20, 0.25, 0.30, 0.35, 0.40, 0.45].map(x => `<line x1="${sx(x).toFixed(1)}" y1="${pT}" x2="${sx(x).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/><text x="${sx(x).toFixed(1)}" y="${H - pB + 14}" text-anchor="middle" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${x.toFixed(2)}</text>`).join('')}
        <line x1="${pL}" y1="${y24.toFixed(1)}" x2="${W - pR}" y2="${y24.toFixed(1)}" stroke="${COL.crimson}" stroke-width="1.3" stroke-dasharray="5,4"/>
        <text x="${pL + 6}" y="${(y24 + 13).toFixed(1)}" font-size="10" font-weight="700" fill="${COL.crimson}">24 mmHg alkalosis / tetany hazard floor</text>
        <polyline fill="none" stroke="${COL.navy}" stroke-width="2.5" points="${pts.join(' ')}"/>
        <circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="6" fill="${dotC}" stroke="#fff" stroke-width="2" data-tip-title="Current Setting" data-tip="V_T = ${vt.toFixed(3)} L, V_A = ${va.toFixed(2)} L/min\nMin PaCO2 = ${paco2Min.toFixed(1)} mmHg, CBF = ${cbfPct.toFixed(1)}%"/>
        <text x="${Math.min(W - 92, Math.max(pL + 6, cx + 10)).toFixed(1)}" y="${Math.max(pT + 12, cy - 9).toFixed(1)}" font-size="10.5" font-weight="700" fill="${dotC}" font-family="JetBrains Mono,monospace">${paco2Min.toFixed(1)} mmHg</text>
        <text x="${(pL + W - pR) / 2}" y="${H - 5}" text-anchor="middle" font-size="10.5" fill="${COL.navyMid}">Fast-Kriya Tidal Volume V_T (L)</text>`;
      SKY.bindTooltips(dSvg);

      // Crossover SVG
      const cSvg = document.getElementById('svg-crossover');
      const sx2 = x => pL + ((x - 0.65) / 0.80) * (W - pL - pR);
      const sy2 = y => pT + ((100 - y) / 100) * (H - pT - pB);
      const curves = [
        ['slow_01hz', COL.cobalt, ''],
        ['sky_full', COL.navy, ''],
        ['sky_no_multirate', COL.tealLt, '5,3'],
        ['hypervent_hold', COL.crimson, '2,3'],
      ];
      cSvg.innerHTML = `
        <rect x="${sx2(1.15).toFixed(1)}" y="${pT}" width="${(sx2(1.45) - sx2(1.15)).toFixed(1)}" height="${H - pT - pB}" fill="#e6f4f2" opacity="0.65"/>
        ${[0, 25, 50, 75, 100].map(y => `<line x1="${pL}" y1="${sy2(y).toFixed(1)}" x2="${W - pR}" y2="${sy2(y).toFixed(1)}" stroke="${COL.grid}"/><text x="${pL - 6}" y="${(sy2(y) + 3).toFixed(1)}" text-anchor="end" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${y}%</text>`).join('')}
        ${BX.map(x => `<line x1="${sx2(x).toFixed(1)}" y1="${pT}" x2="${sx2(x).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/><text x="${sx2(x).toFixed(1)}" y="${H - pB + 14}" text-anchor="middle" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${x.toFixed(2)}</text>`).join('')}
        ${curves.map(([k, col, dash]) => `<polyline fill="none" stroke="${col}" stroke-width="${dash ? 1.7 : 2.5}" stroke-dasharray="${dash}" points="${BX.map((x, i) => `${sx2(x).toFixed(1)},${sy2(BD[k][i]).toFixed(1)}`).join(' ')}"/>`).join('')}
        <line x1="${sx2(a).toFixed(1)}" y1="${pT}" x2="${sx2(a).toFixed(1)}" y2="${H - pB}" stroke="${COL.navy}" stroke-width="1.2" stroke-dasharray="3,3"/>
        <circle cx="${sx2(a).toFixed(1)}" cy="${sy2(skyEsc).toFixed(1)}" r="5.5" fill="${COL.navy}" stroke="#fff" stroke-width="2" data-tip-title="SKY Full" data-tip="a_base = ${a.toFixed(2)}\nEscape = ${skyEsc.toFixed(1)}%"/>
        <circle cx="${sx2(a).toFixed(1)}" cy="${sy2(hzEsc).toFixed(1)}" r="5.5" fill="${COL.cobalt}" stroke="#fff" stroke-width="2" data-tip-title="0.1 Hz Slow" data-tip="a_base = ${a.toFixed(2)}\nEscape = ${hzEsc.toFixed(1)}%"/>
        <rect x="${pL + 6}" y="${pT + 4}" width="184" height="19" rx="3" fill="#fff" stroke="${COL.grid}"/>
        <text x="${pL + 12}" y="${pT + 17}" font-size="9.8" font-weight="700" fill="${COL.navy}">SKY: ${skyEsc.toFixed(1)}%</text>
        <text x="${pL + 95}" y="${pT + 17}" font-size="9.8" font-weight="700" fill="${COL.cobalt}">0.1 Hz: ${hzEsc.toFixed(1)}%</text>
        <text x="${sx2(1.30).toFixed(1)}" y="${pT + 16}" text-anchor="middle" font-size="9.5" font-weight="700" fill="${COL.teal}">Locked TRD/PTSD</text>
        <text x="${(pL + W - pR) / 2}" y="${H - 5}" text-anchor="middle" font-size="10.5" fill="${COL.navyMid}">Baseline Barrier Depth (a_base)</text>`;
      SKY.bindTooltips(cSvg);
    }

    // PhysioNet ECG SVG
    function renderHRV() {
      const svg = document.getElementById('svg-hrv');
      const gs = hrvData.group_summary;
      const order = [
        ['chi_pre', 'Chi Pre', COL.steel], ['chi_med', 'Chi Med', COL.teal],
        ['yoga_pre', 'Yoga Pre', COL.steel], ['yoga_med', 'Yoga Med', COL.navy],
        ['metron_025hz', 'Metron 0.25 Hz', COL.amber], ['normal_rest', 'Normal Rest', '#8ea3ba'],
      ];
      const W = 960, H = 320, pL = 68, pR = 24, pT = 28, pB = 50;
      const maxM = 5500;
      const sy = v => pT + ((maxM - v) / maxM) * (H - pT - pB);
      const slot = (W - pL - pR) / order.length;

      let s = '';
      [0, 1000, 2000, 3000, 4000, 5000].forEach(v => {
        s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${COL.grid}"/>`;
        s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
      });
      order.forEach(([k, lbl, col], idx) => {
        const g = gs[k];
        const cx = pL + (idx + 0.5) * slot;
        const bw = Math.min(82, slot * 0.56);
        const yv = sy(g.mayer_004_012_median);
        const tip = `n = ${g.n} ECG recordings\nMayer 0.04-0.12 Hz: ${g.mayer_004_012_median.toFixed(0)} ms²\nLF/HF ratio: ${g.lf_hf_median.toFixed(2)}\nRMSSD: ${g.rmssd_ms.toFixed(1)} ms · Peak conc: ${(g.peak_conc_mean * 100).toFixed(1)}%`;
        s += `<g data-tip-title="${esc(lbl)}" data-tip="${esc(tip)}">`;
        s += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${yv.toFixed(1)}" width="${bw.toFixed(1)}" height="${(sy(0) - yv).toFixed(1)}" fill="${col}" rx="3"/>`;
        s += `<text x="${cx.toFixed(1)}" y="${(yv - 6).toFixed(1)}" text-anchor="middle" font-size="11.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${g.mayer_004_012_median.toFixed(0)}</text>`;
        s += `<text x="${cx.toFixed(1)}" y="${H - 22}" text-anchor="middle" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
        s += `<text x="${cx.toFixed(1)}" y="${H - 7}" text-anchor="middle" font-size="10" fill="${COL.muted}" font-family="JetBrains Mono,monospace">RMSSD ${g.rmssd_ms.toFixed(0)} ms</text>`;
        s += `</g>`;
      });
      s += `<rect x="${pL + 12}" y="${pT + 6}" width="318" height="62" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
      s += `<text x="${pL + 22}" y="${pT + 24}" font-size="11" font-weight="700" fill="${COL.navy}">Paired Meditation vs Pre (N = 12 ECGs):</text>`;
      s += `<text x="${pL + 22}" y="${pT + 42}" font-size="10.5" fill="${COL.teal}" font-family="JetBrains Mono,monospace">Mayer 0.04–0.12 Hz: 3.26× (p = 2.38e-5) · LF/HF: 4.49×</text>`;
      s += `<text x="${pL + 22}" y="${pT + 58}" font-size="10.5" fill="${COL.crimson}" font-family="JetBrains Mono,monospace">Active RMSSD: flat (p = 0.32) — measure post-practice!</text>`;
      svg.innerHTML = s;
      SKY.bindTooltips(svg);
    }

    const PRESETS = {
      'sky-safe': { vt: 0.255, vd: 0.15, f: 57, a: 1.25 },
      'mild-stress': { vt: 0.255, vd: 0.15, f: 57, a: 0.70 },
      'naive-deep': { vt: 0.39, vd: 0.15, f: 57, a: 1.15 },
      'severe-ptsd': { vt: 0.255, vd: 0.15, f: 57, a: 1.40 },
    };
    [slVt, slVd, slF, slA].forEach(el => el.addEventListener('input', () => {
      document.querySelectorAll('[data-bio-preset]').forEach(b => b.classList.remove('active'));
      updateSim();
    }));
    document.querySelectorAll('[data-bio-preset]').forEach(btn => {
      btn.addEventListener('click', () => {
        const p = PRESETS[btn.dataset.bioPreset];
        slVt.value = p.vt; slVd.value = p.vd; slF.value = p.f; slA.value = p.a;
        document.querySelectorAll('[data-bio-preset]').forEach(b => b.classList.toggle('active', b === btn));
        updateSim();
      });
    });
    function renderAltitude() {
      const svg = document.getElementById('svg-altitude');
      const grid = altData.corridor_vs_altitude_grid;
      const W = 960, H = 320, pL = 68, pR = 30, pT = 28, pB = 48;
      const sx = z => pL + (z / 5500) * (W - pL - pR);
      const sy = v => pT + ((0.38 - v) / 0.22) * (H - pT - pB);
      let s = '';
      [0.18, 0.22, 0.26, 0.30, 0.34].forEach(v => {
        s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${COL.grid}"/>`;
        s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v.toFixed(2)} L</text>`;
      });
      [0, 1000, 2000, 3000, 3500, 4566, 5364].forEach(z => {
        s += `<line x1="${sx(z).toFixed(1)}" y1="${pT}" x2="${sx(z).toFixed(1)}" y2="${H - pB}" stroke="${z === 3500 ? COL.cobalt : (z === 4566 ? COL.crimson : COL.grid)}" ${z === 3500 || z === 4566 ? 'stroke-dasharray="5,3" stroke-width="1.4"' : ''}/>`;
        s += `<text x="${sx(z).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${z === 4566 ? COL.crimson : COL.muted}" font-family="JetBrains Mono,monospace">${z === 3500 ? 'Leh 3.5k' : (z === 4566 ? '4.57k ∅' : (z === 5364 ? 'EBC' : z + 'm'))}</text>`;
      });
      const valid = grid.filter(r => !r.fast_kriya_095hz.corridor_collapsed);
      const poly = valid.map(r => `${sx(r.altitude_m).toFixed(1)},${sy(r.fast_kriya_095hz.vt_max_alkalosis_ceiling_L).toFixed(1)}`)
        .concat([`${sx(4566).toFixed(1)},${sy(0.3077).toFixed(1)}`])
        .concat(valid.slice().reverse().map(r => `${sx(r.altitude_m).toFixed(1)},${sy(r.fast_kriya_095hz.vt_min_hypoxia_floor_L).toFixed(1)}`));
      s += `<polygon points="${poly.join(' ')}" fill="#d8f0ec" opacity="0.72"/>`;
      s += `<line x1="${pL}" y1="${sy(0.3077).toFixed(1)}" x2="${W - pR}" y2="${sy(0.3077).toFixed(1)}" stroke="${COL.crimson}" stroke-width="2.2"/>`;
      const minPts = grid.filter(r => r.fast_kriya_095hz.vt_min_hypoxia_floor_L && r.fast_kriya_095hz.vt_min_hypoxia_floor_L <= 0.38)
        .map(r => `${sx(r.altitude_m).toFixed(1)},${sy(r.fast_kriya_095hz.vt_min_hypoxia_floor_L).toFixed(1)}`);
      s += `<polyline fill="none" stroke="${COL.cobalt}" stroke-width="2.4" points="${minPts.join(' ')}"/>`;
      s += `<circle cx="${sx(3500).toFixed(1)}" cy="${sy(0.255).toFixed(1)}" r="5.5" fill="${COL.crimson}" stroke="#fff" stroke-width="2" data-tip-title="Leh 3,500 m · Sea-Level Shallow SKY (0.255 L)" data-tip="PAO2 = 48.34 mmHg (< 50 mmHg hypoxia floor!)\nPaCO2 = 36.05 mmHg · Proved in Lean 4 (HighAltitudeGasExchange.lean)"/>`;
      s += `<circle cx="${sx(3500).toFixed(1)}" cy="${sy(0.285).toFixed(1)}" r="6" fill="${COL.teal}" stroke="#fff" stroke-width="2" data-tip-title="Leh 3,500 m · +30 mL Adapted SKY (0.285 L)" data-tip="PAO2 = 58.36 mmHg (>= 50) & PaCO2 = 28.04 mmHg (>= 24)\nStrictly inside BOTH safety bounds (Lean 4 proved!)"/>`;
      s += `<text x="${pL + 10}" y="${sy(0.314).toFixed(1)}" font-size="10.5" font-weight="700" fill="${COL.crimson}">Alkalosis Ceiling V_max = 0.308 L (PaCO₂ = 24 mmHg)</text>`;
      s += `<text x="${sx(1400).toFixed(1)}" y="${sy(0.26).toFixed(1)}" text-anchor="middle" font-size="11" font-weight="700" fill="${COL.teal}">Lean-4 Proved Safe Corridor</text>`;
      s += `<text x="${sx(4620).toFixed(1)}" y="${pT + 22}" font-size="10.5" font-weight="700" fill="${COL.crimson}">Corridor Collapse (&gt;4,566 m)</text>`;
      s += `<text x="${(pL + W - pR) / 2}" y="${H - 6}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">Elevation (m) — Fast-Kriya (0.95 Hz) Safe Corridor [V_min(P_B), V_max] (Guard G23 &amp; Lean 4)</text>`;
      svg.innerHTML = s;
      SKY.bindTooltips(svg);
    }

    document.querySelectorAll('[data-bio-mode]').forEach(btn => {
      btn.addEventListener('click', () => {
        const m = btn.dataset.bioMode;
        document.querySelectorAll('[data-bio-mode]').forEach(b => b.classList.toggle('active', b === btn));
        document.getElementById('bio-sim-wrap').hidden = m !== 'sim';
        document.getElementById('bio-altitude-wrap').hidden = m !== 'altitude';
        document.getElementById('bio-hrv-wrap').hidden = m !== 'hrv';
        if (m === 'altitude') {
          const u8 = Object.entries(altData.unified_8protocol_ode_benchmark);
          const h8 = ['Protocol (70-min Coupled ODE/SDE)', 'Min PaCO₂ (mmHg)', 'Min CBF (rel)', 'RSA vs Rest', 'CSF Pump vs Rest', 'Post Vagal Gain', 'Escape (%)', 'Safe ≥24'];
          const r8 = u8.map(([k, v]) => [k, v.paco2_min_mmHg, v.cbf_min_rel, `${v.rsa_during_ratio_vs_rest}x`, `${v.csf_glymphatic_ratio_vs_rest}x`, v.vagal_tonic_gain_post, v.post20m_attractor_escape_pct, v.safe_above_24mmHg_tetany_floor ? 'SAFE' : 'BREACH']);
          SKY.setTable('tbl-biophysics', h8, r8);
          SKY.csvBuilders.biophysics = () => ({ filename: 'sky-8protocol-unified-ode.csv', headers: h8, rows: r8 });
        } else {
          SKY.setTable('tbl-biophysics', headers, rows);
          SKY.csvBuilders.biophysics = () => ({ filename: 'sky-biophysics-barrier-crossover.csv', headers, rows });
        }
      });
    });

    const headers = ['Barrier a_base', '0.1 Hz Slow (%)', 'SKY Full (%)', 'SKY Ablation (%)', 'Wim Hof (%)', 'Normal Rest (%)'];
    const rows = BX.map((x, i) => [x.toFixed(2), BD.slow_01hz[i], BD.sky_full[i], BD.sky_no_multirate[i], BD.hypervent_hold[i], BD.normal_rest[i]]);
    SKY.setTable('tbl-biophysics', headers, rows);
    SKY.csvBuilders.biophysics = () => ({ filename: 'sky-biophysics-barrier-crossover.csv', headers, rows });

    updateSim();
    renderAltitude();
    renderHRV();
  }

  /* =========================================================================
     EXPLORER 3: DUAL-LAB EEG REPLICATION & CARTAN-DEC TRAVELING WAVES
     ========================================================================= */
  async function initEEGExplorer() {
    const [eeg98, dec, loso, f4Pde, f7Cont, f10Sleep, t5Rep] = await Promise.all([
      loadJSON('assets/data/ds003969_REPLICATION_held58_and_full98.json'),
      loadJSON('assets/data/cartan_dec_eeg_dual_lab_N122.json'),
      loadJSON('assets/data/pillai2026_losocv_emg_ablation_N122.json'),
      loadJSON('assets/data/f4_coupled_breath_cortex_pde.json'),
      loadJSON('assets/data/f7_multilab_resp_eeg_locking.json'),
      loadJSON('assets/data/f10_sleep_resp_cartan_dec.json'),
      loadJSON('assets/data/t5_multilab_replication.json').catch(() => null),
    ]);
    const svg = document.getElementById('svg-eeg');
    let view = 'replication';

    function render() {
      const W = 960, H = 320, pL = 62, pR = 26, pT = 30, pB = 54;
      if (view === 'replication') {
        const d = eeg98.splits.discovery_N40, h = eeg98.splits.held_out_N58;
        const items = [
          ['H1: θ Coherence vs Years', d.H1_interhemi_coh_theta_years_lin.t_yrs_no_resp_drop, h.H1_interhemi_coh_theta_years_lin.t_yrs_no_resp_drop, h.H1_interhemi_coh_theta_years_lin.p_yrs_no_resp_drop],
          ['H2: θ DFA (CPO) vs Years', d.H2_dfa_theta_cpo_years_lin.t_yrs_no_resp_drop, h.H2_dfa_theta_cpo_years_lin.t_yrs_no_resp_drop, h.H2_dfa_theta_cpo_years_lin.p_yrs_no_resp_drop],
          ['H3: Shoonya γ (Raw, r_EMG=0.96)', d.H3_shoonya_midline_gamma.raw_t, h.H3_shoonya_midline_gamma.raw_t, h.H3_shoonya_midline_gamma.raw_p],
          ['H3: Shoonya γ (EMG-Partialed)', d.H3_shoonya_midline_gamma.t_at_dEMG0, h.H3_shoonya_midline_gamma.t_at_dEMG0, h.H3_shoonya_midline_gamma.p_at_dEMG0],
        ];
        const sy = v => pT + ((4.2 - v) / 8.4) * (H - pT - pB);
        const y0 = sy(0);
        const slot = (W - pL - pR) / items.length;
        let s = '';
        [-4, -2, 0, 2, 4].forEach(v => {
          s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${v === 0 ? COL.navy : COL.grid}" stroke-width="${v === 0 ? 1.3 : 1}"/>`;
          s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v > 0 ? '+' : ''}${v}</text>`;
        });
        [1.96, -1.96].forEach(v => { s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${COL.steel}" stroke-dasharray="5,4"/>`; });
        items.forEach(([lbl, td, th, ph], i) => {
          const cx = pL + (i + 0.5) * slot, bw = 44;
          const yd = sy(td), yh = sy(th);
          s += `<g data-tip-title="${esc(lbl)}" data-tip="Discovery (N=40): t = ${td.toFixed(2)}\nHeld-Out (N=58): t = ${th.toFixed(2)} (p = ${ph.toFixed(3)})\nVerdict: FAILED OUT-OF-SAMPLE REPLICATION">`;
          s += `<rect x="${(cx - bw - 4).toFixed(1)}" y="${Math.min(y0, yd).toFixed(1)}" width="${bw}" height="${Math.max(2, Math.abs(yd - y0)).toFixed(1)}" fill="${COL.amber}" rx="2"/>`;
          s += `<rect x="${(cx + 4).toFixed(1)}" y="${Math.min(y0, yh).toFixed(1)}" width="${bw}" height="${Math.max(2, Math.abs(yh - y0)).toFixed(1)}" fill="${COL.crimson}" rx="2"/>`;
          s += `<text x="${cx.toFixed(1)}" y="${H - 22}" text-anchor="middle" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          s += `<text x="${cx.toFixed(1)}" y="${H - 7}" text-anchor="middle" font-size="10" fill="${COL.crimson}" font-family="JetBrains Mono,monospace">Held p = ${ph.toFixed(3)}</text>`;
          s += `</g>`;
        });
        s += `<rect x="${W - 290}" y="${pT + 2}" width="260" height="24" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<rect x="${W - 280}" y="${pT + 9}" width="10" height="10" fill="${COL.amber}"/><text x="${W - 265}" y="${pT + 18}" font-size="10.5" fill="${COL.navy}">Discovery N=40</text>`;
        s += `<rect x="${W - 165}" y="${pT + 9}" width="10" height="10" fill="${COL.crimson}"/><text x="${W - 150}" y="${pT + 18}" font-size="10.5" fill="${COL.navy}">Held-Out N=58</text>`;
        svg.innerHTML = s;

        const headers = ['EEG Metric', 'Discovery N=40 (t)', 'Held-Out N=58 (t)', 'Held-Out p', 'Verdict'];
        const rows = items.map(([lbl, td, th, ph]) => [lbl, td.toFixed(2), th.toFixed(2), ph.toFixed(4), 'FAILED REPLICATION']);
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-eeg-replication-audit.csv', headers, rows });
      } else if (view === 'vortex') {
        const l2 = dec.lab2_ds001787_Toulouse_N24.surrogate_topology_proof;
        const l1 = dec.lab1_ds003969_India_N98.surrogate_topology_proof;
        const bands = [['theta', 'Theta (4–8 Hz)'], ['alpha', 'Alpha (8–13 Hz)'], ['beta', 'Beta (13–30 Hz)']];
        const sy = v => pT + ((1.12 - v) / 1.12) * (H - pT - pB);
        const slot = (W - pL - pR) / bands.length;
        let s = '';
        [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach(v => {
          s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${v === 1 ? COL.crimson : COL.grid}" ${v === 1 ? 'stroke-dasharray="6,4" stroke-width="1.3"' : ''}/>`;
          s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v.toFixed(1)}×</text>`;
        });
        s += `<text x="${pL + 8}" y="${(sy(1.0) - 6).toFixed(1)}" font-size="10.5" font-weight="700" fill="${COL.crimson}">Channel-Shuffled Spatial Null (1.0×)</text>`;
        bands.forEach(([b, lbl], i) => {
          const cx = pL + (i + 0.5) * slot, bw = 58;
          const vt = l2[b].vortex_suppression_mean, vi = l1[b].vortex_suppression_mean;
          const pt = l2[b].pgd_excess_mean, pi = l1[b].pgd_excess_over_shuf ?? l1[b].pgd_excess_mean;
          s += `<g data-tip-title="Cartan-DEC ${esc(lbl)}" data-tip="Toulouse (N=24): ${vt.toFixed(3)}× (PGD excess +${pt.toFixed(3)})\nIndia (N=98): ${vi.toFixed(3)}× (PGD excess +${pi.toFixed(3)})\np < 1e-31 on both continents">`;
          s += `<rect x="${(cx - bw - 5).toFixed(1)}" y="${sy(vt).toFixed(1)}" width="${bw}" height="${(sy(0) - sy(vt)).toFixed(1)}" fill="${COL.teal}" rx="3"/>`;
          s += `<rect x="${(cx + 5).toFixed(1)}" y="${sy(vi).toFixed(1)}" width="${bw}" height="${(sy(0) - sy(vi)).toFixed(1)}" fill="${COL.navy}" rx="3"/>`;
          s += `<text x="${(cx - bw / 2 - 5).toFixed(1)}" y="${(sy(vt) - 6).toFixed(1)}" text-anchor="middle" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.teal}">${vt.toFixed(3)}×</text>`;
          s += `<text x="${(cx + bw / 2 + 5).toFixed(1)}" y="${(sy(vi) - 6).toFixed(1)}" text-anchor="middle" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${vi.toFixed(3)}×</text>`;
          s += `<text x="${cx.toFixed(1)}" y="${H - 18}" text-anchor="middle" font-size="12" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          s += `</g>`;
        });
        s += `<rect x="${W - 350}" y="${pT + 22}" width="320" height="24" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<rect x="${W - 340}" y="${pT + 29}" width="10" height="10" fill="${COL.teal}"/><text x="${W - 325}" y="${pT + 38}" font-size="10.5" fill="${COL.navy}">Toulouse ds001787 (N=24)</text>`;
        s += `<rect x="${W - 175}" y="${pT + 29}" width="10" height="10" fill="${COL.navy}"/><text x="${W - 160}" y="${pT + 38}" font-size="10.5" fill="${COL.navy}">India ds003969 (N=98)</text>`;
        svg.innerHTML = s;

        const headers = ['Band', 'Toulouse Vortex Ratio', 'India Vortex Ratio', 'Toulouse PGD Excess', 'India PGD Excess'];
        const rows = bands.map(([b, lbl]) => [lbl, l2[b].vortex_suppression_mean.toFixed(4), l1[b].vortex_suppression_mean.toFixed(4), l2[b].pgd_excess_mean.toFixed(4), (l1[b].pgd_excess_over_shuf ?? l1[b].pgd_excess_mean).toFixed(4)]);
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-eeg-cartan-dec-vortex.csv', headers, rows });
      } else if (view === 'losocv') {
        const ind = loso.task_B_between_subject_ds003969_India_N98;
        const tou = loso.task_B_between_subject_ds001787_Toulouse_N24;
        const st = loso.task_A_within_subject_state_LOSO_CV_all98;
        const arms = [
          ['1_full_spectral_incl_gamma_emg', 'Full Spectral (1–90 Hz incl. EMG)'],
          ['2_emg_ablated_cortical_sub30hz', 'EMG-Ablated Cortical (<30 Hz, G18)'],
          ['3_highfreq_gamma_emg_only_30_90hz', 'High-Freq Gamma/EMG Only (30–90 Hz)'],
          ['4_cartan_dec_topology_only', 'Cartan-DEC Topology Only (EMG-free)'],
          ['0_age_only_confound_baseline', 'Age-Only Baseline (Toulouse 8.9y gap)'],
        ];
        const pL2 = 250, pR2 = 75;
        const sx = v => pL2 + ((v - 0.35) / 0.50) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / arms.length;
        let s = '';
        [0.40, 0.50, 0.60, 0.70, 0.80].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 0.50 ? COL.crimson : COL.grid}" ${v === 0.50 ? 'stroke-dasharray="5,4" stroke-width="1.3"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${v === 0.50 ? COL.crimson : COL.muted}" font-family="JetBrains Mono,monospace">${(v * 100).toFixed(0)}%</text>`;
        });
        arms.forEach(([ak, lbl], i) => {
          const ym = pT + (i + 0.5) * rowH;
          const aInd = ind[ak].mlp_pillai_style.roc_auc;
          const aTou = tou[ak].mlp_pillai_style.roc_auc;
          const aState = st[ak] ? st[ak].mlp_pillai_style.roc_auc : null;
          const tip = `${lbl}\nIndia N=98 Med vs Ctrl MLP AUC: ${aInd.toFixed(3)} (bal_acc=${ind[ak].mlp_pillai_style.balanced_accuracy.toFixed(3)})\nToulouse N=24 Exp vs Nov MLP AUC: ${aTou.toFixed(3)} (bal_acc=${tou[ak].mlp_pillai_style.balanced_accuracy.toFixed(3)})` + (aState ? `\nWithin-Subj State LOSO-CV AUC: ${aState.toFixed(3)}` : '');
          s += `<g data-tip-title="${esc(lbl)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          s += `<rect x="${pL2}" y="${(ym - 11).toFixed(1)}" width="${Math.max(2, sx(aInd) - pL2).toFixed(1)}" height="9" fill="${ak.includes('cartan') ? COL.teal : (ak.includes('age') ? COL.crimson : COL.navy)}" rx="2"/>`;
          s += `<rect x="${pL2}" y="${(ym + 1).toFixed(1)}" width="${Math.max(2, sx(aTou) - pL2).toFixed(1)}" height="9" fill="${ak.includes('age') ? COL.amber : COL.steel}" rx="2"/>`;
          s += `<text x="${(Math.max(sx(aInd), sx(aTou)) + 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${aInd.toFixed(2)} / ${aTou.toFixed(2)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">Pillai-Style MLP ROC-AUC: Top bar = India N=98 · Bottom bar = Toulouse N=24 (50% = Chance)</text>`;
        svg.innerHTML = s;
        const headers = ['Feature Set', 'State LOSO-CV AUC (N=98)', 'India N=98 MLP AUC', 'India BalAcc', 'Toulouse N=24 MLP AUC', 'Toulouse BalAcc'];
        const rows = arms.map(([ak, lbl]) => [lbl, st[ak] ? st[ak].mlp_pillai_style.roc_auc.toFixed(3) : 'N/A', ind[ak].mlp_pillai_style.roc_auc.toFixed(3), ind[ak].mlp_pillai_style.balanced_accuracy.toFixed(3), tou[ak].mlp_pillai_style.roc_auc.toFixed(3), tou[ak].mlp_pillai_style.balanced_accuracy.toFixed(3)]);
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-pillai2026-losocv-emg-ablation.csv', headers, rows });
      } else if (view === 'pde') {
        const sw = f4Pde.zero_parameter_breath_frequency_sweep;
        const seal = f4Pde.coral_sealed_toulouse_N24_holdout;
        const pL2 = 205, pR2 = 135;
        const xMax = 0.62;
        const sx = v => pL2 + (Math.min(xMax, Math.max(0, v)) / xMax) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / sw.length;
        let s = '';
        [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v.toFixed(1)}×</text>`;
        });
        sw.forEach((r, i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.62);
          const isRes = r.f_resp_hz === 0.10 || r.f_resp_hz === 0.08;
          const col = r.f_resp_hz === 0.10 ? COL.teal : (r.f_resp_hz === 0.08 ? COL.cobalt : (r.f_resp_hz === 0 ? COL.crimson : COL.steel));
          const tip = `${r.protocol.replace(/_/g, ' ')} (${r.f_resp_hz.toFixed(2)} Hz)\nBaroreflex Transfer Gain A = ${r.baroreflex_gain_A.toFixed(3)}\nAlpha Vortex Suppression (20-seed mean): ${r.alpha_vortex_suppression_mean.toFixed(4)} ± ${r.alpha_vortex_suppression_sd.toFixed(3)}\nTraveling-Wave PGD Excess: +${r.alpha_pgd_excess_mean.toFixed(4)}\nCORAL Sealed Toulouse N=24 MAE: ${seal.mean_abs_err_vortex_supp} (vs Uncoupled ${seal.uncoupled_null_mean_abs_err_vortex})`;
          s += `<g data-tip-title="${esc(r.protocol.replace(/_/g, ' '))}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="10.8" font-weight="${isRes ? 700 : 500}" fill="${isRes ? COL.navy : COL.navyMid}">${esc(r.protocol.replace(/_/g, ' '))}</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, sx(r.alpha_vortex_suppression_mean) - pL2).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          s += `<text x="${W - pR2 + 8}" y="${(ym + 4).toFixed(1)}" font-size="10" font-family="JetBrains Mono,monospace" fill="${isRes ? COL.teal : COL.muted}">${r.alpha_vortex_suppression_mean.toFixed(3)}× · PGD +${r.alpha_pgd_excess_mean.toFixed(3)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.8" fill="${COL.navyMid}">F4 Breath→64-Ch Kuramoto PDE (Zero-Param Sweep, 20 Seeds) · Sealed Toulouse MAE=${seal.mean_abs_err_vortex_supp} (Uncoupled ${seal.uncoupled_null_mean_abs_err_vortex})</text>`;
        svg.innerHTML = s;
        const headers = ['Breath Protocol', 'f_resp (Hz)', 'Baroreflex Gain A', 'Alpha Vortex Supp (mean±SD)', 'Traveling-Wave PGD Excess'];
        const rows = sw.map(r => [r.protocol.replace(/_/g, ' '), r.f_resp_hz.toFixed(2), r.baroreflex_gain_A.toFixed(3), `${r.alpha_vortex_suppression_mean.toFixed(4)} ± ${r.alpha_vortex_suppression_sd.toFixed(3)}`, `+${r.alpha_pgd_excess_mean.toFixed(4)}`]);
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-f4-coupled-breath-cortex-pde.csv', headers, rows });
      } else if (view === 'continent3') {
        const usa = f7Cont.part_A_3rd_continent_USA_ds006466_HeartBEAM;
        const indB = f7Cont.part_B_india_ds003969_simultaneous_resp_eeg;
        const l1 = dec.lab1_ds003969_India_N98.surrogate_topology_proof;
        const l2 = dec.lab2_ds001787_Toulouse_N24.surrogate_topology_proof;
        const l3 = usa.surrogate_topology_proof;
        const bands = [['theta', 'Theta (4–8 Hz)'], ['alpha', 'Alpha (8–13 Hz)'], ['beta', 'Beta (13–30 Hz)']];
        const sy = v => pT + ((1.12 - v) / 1.12) * (H - pT - pB);
        const slot = (W - pL - pR) / bands.length;
        let s = '';
        [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach(v => {
          s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${v === 1 ? COL.crimson : COL.grid}" ${v === 1 ? 'stroke-dasharray="6,4" stroke-width="1.3"' : ''}/>`;
          s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v.toFixed(1)}×</text>`;
        });
        s += `<text x="${pL + 8}" y="${(sy(1.0) - 6).toFixed(1)}" font-size="10.5" font-weight="700" fill="${COL.crimson}">Spatial-Shuffle Null (1.0×) — 3 Continents &amp; 2 Hardware Systems (BioSemi 64 vs EGI 65)</text>`;
        bands.forEach(([b, lbl], i) => {
          const cx = pL + (i + 0.5) * slot, bw = 42;
          const vInd = l1[b].vortex_suppression_mean, vFra = l2[b].vortex_suppression_mean, vUsa = l3[b].vortex_suppression_mean;
          const tip = `3-Continent Cartan-DEC ${lbl}\nIndia BioSemi 64-ch (N=98): ${vInd.toFixed(4)}×\nFrance BioSemi 64-ch (N=24): ${vFra.toFixed(4)}×\nUSA EGI 65-ch Geodesic (N=${usa.n_complete_subjects}, ${usa.n_recordings_processed} recs): ${vUsa.toFixed(4)}× (p=${Number(l3[b].p_vs_shuffled_null_1).toExponential(2)})\nUSA Positive Ctrl EC vs EO α-power: p=${Number(usa.positive_control_eyes_closed_vs_eyes_open.p_alpha_power).toExponential(2)}\nUSA Sympathetic Shock vs Calm α-vortex: ${usa.within_subject_sympathetic_arousal_shock_vs_calm.arousal_shock_alpha_vortex_supp} vs ${usa.within_subject_sympathetic_arousal_shock_vs_calm.calm_alpha_vortex_supp} (p=${usa.within_subject_sympathetic_arousal_shock_vs_calm.p_vortex})`;
          s += `<g data-tip-title="3-Continent ${esc(lbl)} (F7)" data-tip="${esc(tip)}">`;
          [[vInd, -bw - 4, COL.navy, 'IN'], [vFra, -bw / 2, COL.cobalt, 'FR'], [vUsa, 4, COL.teal, 'US']].forEach(([val, dx, col]) => {
            const x = dx === -bw / 2 ? cx - bw / 2 : (dx < 0 ? cx - 1.5 * bw - 5 : cx + 0.5 * bw + 5);
            s += `<rect x="${x.toFixed(1)}" y="${sy(val).toFixed(1)}" width="${bw}" height="${(sy(0) - sy(val)).toFixed(1)}" fill="${col}" rx="2.5"/>`;
            s += `<text x="${(x + bw / 2).toFixed(1)}" y="${(sy(val) - 5).toFixed(1)}" text-anchor="middle" font-size="9.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">${val.toFixed(3)}×</text>`;
          });
          s += `<text x="${cx.toFixed(1)}" y="${H - 22}" text-anchor="middle" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          s += `</g>`;
        });
        const rWs = indB.within_subject_fixed_effects_emg_partialed ? indB.within_subject_fixed_effects_emg_partialed.d_resp_centroid_vs_d_alpha_pgd_excess : { r: 0, p: 1 };
        const rWsV = indB.within_subject_fixed_effects_emg_partialed ? indB.within_subject_fixed_effects_emg_partialed.d_resp_centroid_vs_d_alpha_vortex_supp : { r: 0, p: 1 };
        s += `<rect x="${W - 430}" y="${pT + 20}" width="402" height="24" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<rect x="${W - 420}" y="${pT + 27}" width="10" height="10" fill="${COL.navy}"/><text x="${W - 406}" y="${pT + 36}" font-size="10" fill="${COL.navy}">India (BioSemi, N=98)</text>`;
        s += `<rect x="${W - 285}" y="${pT + 27}" width="10" height="10" fill="${COL.cobalt}"/><text x="${W - 271}" y="${pT + 36}" font-size="10" fill="${COL.navy}">France (N=24)</text>`;
        s += `<rect x="${W - 185}" y="${pT + 27}" width="10" height="10" fill="${COL.teal}"/><text x="${W - 171}" y="${pT + 36}" font-size="10" fill="${COL.navy}">USA EGI 65-ch (N=${usa.n_complete_subjects})</text>`;
        s += `<text x="${(pL + W - pR) / 2}" y="${H - 5}" text-anchor="middle" font-size="10.1" fill="${COL.navyMid}">India N=${indB.n_valid_subjects} Within-Subj Slower Breath→Higher α-PGD r=${rWs.r} (p=${rWs.p}, EMG-partialed) · USA Shock EMG p=${usa.within_subject_sympathetic_arousal_shock_vs_calm.p_emg} yet Vortex p=${usa.within_subject_sympathetic_arousal_shock_vs_calm.p_vortex}</text>`;
        svg.innerHTML = s;
        const ec = usa.positive_control_eyes_closed_vs_eyes_open;
        const ar = usa.within_subject_sympathetic_arousal_shock_vs_calm;
        const headers = ['Band / Test (Guard G30)', 'India BioSemi (N=98)', 'France BioSemi (N=24)', `USA EGI 65-ch (N=${usa.n_complete_subjects})`, 'p-value / Scientific Finding'];
        const rows = [
          ...bands.map(([b, lbl]) => [`Cartan-DEC ${lbl} Vortex`, l1[b].vortex_suppression_mean.toFixed(4), l2[b].vortex_suppression_mean.toFixed(4), `${l3[b].vortex_suppression_mean.toFixed(4)} ± ${l3[b].vortex_suppression_sd.toFixed(4)}`, `p=${Number(l3[b].p_vs_shuffled_null_1).toExponential(2)}`]),
          ['USA Positive Ctrl: EC vs EO α-Vortex', '—', '—', `EC ${ec.EC_alpha_vortex_supp} vs EO ${ec.EO_alpha_vortex_supp}`, `t=${ec.t_vortex_EC_minus_EO}, p=${ec.p_vortex_EC_minus_EO} (αPow p=${ec.p_alpha_power})`],
          ['USA Sympathetic Shock vs Calm', '—', '—', `Shock ${ar.arousal_shock_alpha_vortex_supp} vs Calm ${ar.calm_alpha_vortex_supp}`, `Vortex invariant p=${ar.p_vortex} despite 72× EMG surge (p=${ar.p_emg})!`],
          [`India Within-Subj Resp→α-PGD (N=${indB.n_valid_subjects})`, `r=${rWs.r} (p=${rWs.p})`, '—', '292 BioSemi blocks (EMG-adj)', `Slower breath → higher α-PGD coherence (vortex r=${rWsV.r}, p=${rWsV.p})`],
        ];
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-f7-3continent-eeg-and-resp-locking.csv', headers, rows });
      } else if (view === 'sleep4') {
        const stages = ['Wake', 'N1', 'N2', 'N3', 'REM'];
        const traj = f10Sleep.sleep_stage_trajectory_emg_adjusted;
        const ctr = f10Sleep.paired_sleep_stage_contrasts;
        const resp = f10Sleep.within_night_respiratory_coupling_emg_partialed;
        const syP = v => pT + ((0.32 - v) / 0.16) * (H - pT - pB);
        const slot = (W - pL - pR) / stages.length;
        let s = '';
        [0.18, 0.22, 0.26, 0.30].forEach(v => {
          s += `<line x1="${pL}" y1="${syP(v).toFixed(1)}" x2="${W - pR}" y2="${syP(v).toFixed(1)}" stroke="${COL.grid}"/>`;
          s += `<text x="${pL - 8}" y="${(syP(v) + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">+${v.toFixed(2)}</text>`;
        });
        const pts = stages.map((st, i) => `${(pL + (i + 0.5) * slot).toFixed(1)},${syP(traj[st].delta_pgd_emg_adj).toFixed(1)}`).join(' ');
        s += `<polyline fill="none" stroke="${COL.navy}" stroke-width="2.5" points="${pts}"/>`;
        stages.forEach((st, i) => {
          const cx = pL + (i + 0.5) * slot, bw = 54;
          const v = traj[st].delta_pgd_emg_adj;
          const vs = traj[st].delta_vsupp_emg_adj;
          const col = st === 'N3' ? COL.teal : (st === 'N2' ? COL.cobalt : (st === 'REM' ? COL.purple : COL.steel));
          const tip = `Sleep Stage ${st} (OpenNeuro ds005555 BOAS, N=${f10Sleep.n_nights} nights = ${f10Sleep.total_sleep_hours} h)\nEMG-Adjusted Delta PGD Excess: +${v.toFixed(4)}\nEMG-Adjusted Delta Vortex Supp: ${vs.toFixed(4)}×\nEMG-Adjusted Alpha Vortex Supp: ${traj[st].alpha_vsupp_emg_adj.toFixed(4)}×\nN3 vs Wake Delta PGD: t=${ctr.N3_vs_Wake_delta_pgd_emg_adj.t}, p=${ctr.N3_vs_Wake_delta_pgd_emg_adj.p}\nN3 vs REM Delta PGD: t=${ctr.N3_vs_REM_delta_pgd_emg_adj.t}, p=${ctr.N3_vs_REM_delta_pgd_emg_adj.p}`;
          s += `<g data-tip-title="BOAS Sleep Stage: ${st} (F10)" data-tip="${esc(tip)}">`;
          s += `<rect x="${(cx - bw / 2).toFixed(1)}" y="${syP(v).toFixed(1)}" width="${bw}" height="${Math.max(4, syP(0.16) - syP(v)).toFixed(1)}" fill="${col}" fill-opacity="0.82" rx="3"/>`;
          s += `<circle cx="${cx.toFixed(1)}" cy="${syP(v).toFixed(1)}" r="5" fill="${col}" stroke="#fff" stroke-width="1.8"/>`;
          s += `<text x="${cx.toFixed(1)}" y="${(syP(v) - 9).toFixed(1)}" text-anchor="middle" font-size="10.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">+${v.toFixed(3)}</text>`;
          s += `<text x="${cx.toFixed(1)}" y="${H - 22}" text-anchor="middle" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${st}</text>`;
          s += `<text x="${cx.toFixed(1)}" y="${H - 7}" text-anchor="middle" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${COL.muted}">v=${vs.toFixed(2)}×</text>`;
          s += `</g>`;
        });
        s += `<rect x="${pL + 10}" y="${pT + 2}" width="440" height="44" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<text x="${pL + 20}" y="${pT + 18}" font-size="10.3" font-weight="700" fill="${COL.navy}">4th-Lab Spain PSG (N=${f10Sleep.n_nights}, ${f10Sleep.total_sleep_hours} h, Micromed, Guard G32)</text>`;
        s += `<text x="${pL + 20}" y="${pT + 35}" font-size="9.6" font-family="JetBrains Mono,monospace" fill="${COL.teal}">N3>Wake p=${ctr.N3_vs_Wake_delta_pgd_emg_adj.p} · N3>REM p=${ctr.N3_vs_REM_delta_pgd_emg_adj.p} · Resp→δPGD r=${resp.r_resp_conc_vs_delta_pgd_emg_adj.mean_r} (p=${resp.r_resp_conc_vs_delta_pgd_emg_adj.p})</text>`;
        svg.innerHTML = s;
        const headers = ['Stage / Paired Test (Guard G32)', 'Delta PGD (EMG-Adj)', 'Delta Vortex Supp', 'Alpha Vortex Supp', 't-stat / p-value'];
        const rows = [
          ...stages.map(st => [`Stage: ${st}`, `+${traj[st].delta_pgd_emg_adj}`, `${traj[st].delta_vsupp_emg_adj}×`, `${traj[st].alpha_vsupp_emg_adj}×`, `N=${f10Sleep.n_nights} nights (${f10Sleep.total_clean_30s_epochs} epochs)`]),
          ['Paired: N3 vs Wake Delta PGD (EMG-adj)', `+${ctr.N3_vs_Wake_delta_pgd_emg_adj.delta_a_minus_b}`, `${ctr.N3_vs_Wake_delta_vsupp_emg_adj.delta_a_minus_b}`, `${ctr.N3_vs_Wake_alpha_vsupp_emg_adj.delta_a_minus_b}`, `t=${ctr.N3_vs_Wake_delta_pgd_emg_adj.t}, p=${ctr.N3_vs_Wake_delta_pgd_emg_adj.p}`],
          ['Paired: N3 vs REM Delta PGD (EMG-adj)', `+${ctr.N3_vs_REM_delta_pgd_emg_adj.delta_a_minus_b}`, `${ctr.N3_vs_REM_delta_vsupp_emg_adj.delta_a_minus_b}`, `${ctr.N3_vs_REM_alpha_vsupp_emg_adj.delta_a_minus_b}`, `t=${ctr.N3_vs_REM_delta_pgd_emg_adj.t}, p=${ctr.N3_vs_REM_delta_pgd_emg_adj.p}`],
          ['Within-Night Resp Regularity → δ-PGD', `r=${resp.r_resp_conc_vs_delta_pgd_emg_adj.mean_r}`, 'EMG-partialed', 'Thoracic/Abd belt', `t=${resp.r_resp_conc_vs_delta_pgd_emg_adj.t}, p=${resp.r_resp_conc_vs_delta_pgd_emg_adj.p}`],
        ];
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-f10-4th-lab-sleep-psg-cartan-dec.csv', headers, rows });
      } else if (view === 'labs6' && t5Rep) {
        const f11 = t5Rep.frontier_F11_unseen_eeg_labs;
        const f12 = t5Rep.frontier_F12_unseen_blood_and_autonomic;
        const labs = f11.cumulative_6lab_summary.labs;
        const pL2 = 240, pR2 = 85;
        const sx = v => pL2 + (v / 1.12) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / labs.length;
        let s = '';
        [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 1.0 ? COL.crimson : COL.grid}" ${v === 1.0 ? 'stroke-dasharray="5,4" stroke-width="1.5"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${v === 1.0 ? COL.crimson : COL.muted}" font-family="JetBrains Mono,monospace">${v.toFixed(1)}×</text>`;
        });
        labs.forEach((l, i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(20, rowH * 0.62);
          const isNew = l.dataset === 'ds005385' || l.dataset === 'ds003775';
          const col = isNew ? COL.cobalt : (l.dataset === 'ds005555' ? COL.purple : COL.teal);
          const tip = `${l.country} (${l.dataset}) · ${l.hardware}\nSubjects N = ${l.n_subjects}\nCartan-DEC Alpha Vortex Supp = ${l.alpha_vortex_supp.toFixed(4)}× vs 200 spatial-shuffle null (1.0×)\nStatus: ${isNew ? 'UNSEEN F11 REPLICATION (allsci fm-audit CLEAN)' : 'Prior Multi-Lab Baseline'}`;
          s += `<g data-tip-title="${esc(l.country)} (${esc(l.dataset)})" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(l.country)} (${esc(l.dataset)}, N=${l.n_subjects})</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, sx(l.alpha_vortex_supp) - pL2).toFixed(1)}" height="${bh}" fill="${col}" rx="2.5"/>`;
          s += `<text x="${(sx(l.alpha_vortex_supp) + 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">${l.alpha_vortex_supp.toFixed(3)}×${isNew ? ' (NEW)' : ''}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.5" fill="${COL.navyMid}">6 Labs · 6 Countries · 4 Hardware Families (N=${f11.cumulative_6lab_summary.total_human_subjects}, fm-audit CLEAN) · F12A GSE108215: ${f12.arm_12A_geo_gse108215_blood.verdict} · F12B Fantasia N=40: ${f12.arm_12B_physionet_fantasia_autonomic.verdict}</text>`;
        svg.innerHTML = s;
        const headers = ['Cohort / Frontier (Guard G35)', 'Country / Source', 'Hardware / Platform', 'N', 'Key Result / Verdict'];
        const rows = [
          ...labs.map(l => [`F11: ${l.dataset}`, l.country, l.hardware, l.n_subjects, `α vortex = ${l.alpha_vortex_supp}× vs shuffled null`]),
          ['F12A: GSE108215 (Unseen Blood RCT)', 'Singapore (PMID 29900257)', 'Affymetrix GPL570', f12.arm_12A_geo_gse108215_blood.dataset.n_total_samples, `${f12.arm_12A_geo_gse108215_blood.verdict} (0/3 SKY modules under valid subject-level perm)`],
          ['F12B: PhysioNet Fantasia', 'USA (PMID 8898003, ODC-By)', 'ECG + Respiration (935 win)', f12.arm_12B_physionet_fantasia_autonomic.dataset.n_subjects, `${f12.arm_12B_physionet_fantasia_autonomic.verdict} (Mayer vs RMSSD aging/window dissociation)`],
        ];
        SKY.setTable('tbl-eeg', headers, rows);
        SKY.csvBuilders.eeg = () => ({ filename: 'sky-f11-f12-6lab-multicohort-replication.csv', headers, rows });
      }
      SKY.bindTooltips(svg);
    }

    document.querySelectorAll('[data-eeg-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        view = btn.dataset.eegView;
        document.querySelectorAll('[data-eeg-view]').forEach(b => b.classList.toggle('active', b === btn));
        render();
      });
    });
    render();
  }

  /* =========================================================================
     EXPLORER 4: STRUCTURAL PHARMACOLOGY (VINA POCKETS + CELLGEMMA 6-CELL)
     ========================================================================= */
  async function initPharmaExplorer() {
    const [vina, cg, viral, f3Md, f6Tip, f8Mmgbsa] = await Promise.all([
      loadJSON('assets/data/cartan_pocket_vina_docking.json'),
      loadJSON('assets/data/cellgemma_replicated_and_crispr.json'),
      loadJSON('assets/data/ayurveda_viral_vs_host_dual_mechanism.json'),
      loadJSON('assets/data/f3_covalent_and_openmm_md.json'),
      loadJSON('assets/data/f6_explicit_tip3p_and_covalent_md.json'),
      loadJSON('assets/data/f8_mmgbsa_binding_free_energy.json').catch(() => null),
    ]);
    const svg = document.getElementById('svg-pharma');
    const svgWrap = document.getElementById('pharma-svg-wrap');
    const safeWrap = document.getElementById('pharma-safety-wrap');
    let view = 'TLR2';

    function render() {
      svgWrap.hidden = view === 'safety';
      safeWrap.hidden = view !== 'safety';
      if (view === 'safety') return;

      const W = 960, H = 350, pL = 74, pR = 30, pT = 28, pB = 46;

      if (view === 'TLR2' || view === 'SMYD5') {
        const list = vina.guard_G20_decoy_box_selectivity[view];
        const xMin = view === 'TLR2' ? -9.6 : -8.4, xMax = -3.4;
        const yMin = -4.2, yMax = 0.6;
        const sx = v => pL + ((v - xMin) / (xMax - xMin)) * (W - pL - pR);
        const sy = v => pT + ((yMax - v) / (yMax - yMin)) * (H - pT - pB);

        let s = '';
        [-4, -3, -2, -1, 0].forEach(y => {
          s += `<line x1="${pL}" y1="${sy(y).toFixed(1)}" x2="${W - pR}" y2="${sy(y).toFixed(1)}" stroke="${y === -2 ? COL.steel : COL.grid}" ${y === -2 ? 'stroke-dasharray="4,3"' : ''}/>`;
          s += `<text x="${pL - 8}" y="${(sy(y) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${y.toFixed(1)}</text>`;
        });
        for (let x = Math.ceil(xMin); x <= -4; x++) {
          s += `<line x1="${sx(x).toFixed(1)}" y1="${pT}" x2="${sx(x).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(x).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${x}</text>`;
        }
        const labelOff = {
          'Curcumin': [-68, -12],
          'Apigenin': [10, 14],
          'Andrographolide': [-96, -10],
          'OUL35': [12, -10],
          'Sinefungin': [10, -8],
          'CU-CPT22': [10, 14],
          'Glycyrrhizic acid': [10, -10],
          'Costunolide': [10, 14],
          'Eugenol': [-56, 16],
          '6-Gingerol': [10, -8],
        };
        list.forEach(item => {
          const cx = sx(item.dG_pocket), cy = sy(item.selectivity_ddG);
          const rad = Math.max(6, item.LE_pocket * 24);
          const col = item.role.startsWith('POS_CTRL') ? COL.purple
            : (item.role === 'NEG_CONTROL' ? COL.steel
              : (item.selectivity_ddG > -0.5 || item.LE_pocket < 0.16 ? COL.crimson
                : (item.LE_pocket >= 0.30 && item.selectivity_ddG <= -2.4 ? COL.cobalt : COL.teal)));
          const tip = `Role: ${item.role}\nPocket ΔG: ${item.dG_pocket.toFixed(2)} kcal/mol\nDecoy ΔG: ${item.dG_decoy.toFixed(2)} kcal/mol\nSelectivity ΔΔG: ${item.selectivity_ddG.toFixed(2)} kcal/mol\nLigand Efficiency (LE): ${item.LE_pocket.toFixed(3)} (N_heavy = ${item.n_heavy})`;
          const [ox, oy] = labelOff[item.ligand] || [rad + 5, 4];
          s += `<g data-tip-title="${esc(item.ligand)} (${view})" data-tip="${esc(tip)}">`;
          s += `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="${rad.toFixed(1)}" fill="${col}" fill-opacity="0.88" stroke="${COL.navy}" stroke-width="1.2"/>`;
          s += `<text x="${(cx + ox).toFixed(1)}" y="${(cy + oy).toFixed(1)}" font-size="10.6" font-weight="700" fill="${COL.navy}">${esc(item.ligand)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL + W - pR) / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">${view} Pocket Binding Affinity ΔG (kcal/mol; further left = tighter)</text>`;
        s += `<text x="16" y="${(pT + H - pB) / 2}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}" transform="rotate(-90 16 ${(pT + H - pB) / 2})">Decoy Selectivity ΔΔG (kcal/mol)</text>`;
        svg.innerHTML = s;

        const headers = ['Ligand', 'Role', 'N_heavy', 'Pocket ΔG', 'Decoy ΔG', 'Selectivity ΔΔG', 'LE'];
        const rows = list.map(x => [x.ligand, x.role, x.n_heavy, x.dG_pocket, x.dG_decoy, x.selectivity_ddG, x.LE_pocket]);
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: `sky-vina-${view.toLowerCase()}.csv`, headers, rows });
      } else if (view === 'PARP10') {
        const list = vina.pockets.PARP10_5LX6_ART;
        const pL2 = 155, pR2 = 110;
        const sx = v => pL2 + ((0 - v) / 11.2) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / list.length;
        let s = '';
        [0, -2, -4, -6, -8, -10].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
        });
        list.forEach((item, i) => {
          const ym = pT + (i + 0.5) * rowH;
          const bh = Math.min(16, rowH * 0.65);
          const col = item.role.startsWith('POS_CTRL') ? COL.purple : (item.ligand_efficiency_LE < 0.16 ? COL.crimson : (item.vina_dG_kcal_mol <= -8.5 ? COL.cobalt : COL.teal));
          const tip = `PARP10 (5LX6) ΔG = ${item.vina_dG_kcal_mol.toFixed(2)} kcal/mol\nLigand Efficiency LE = ${item.ligand_efficiency_LE.toFixed(3)} (N_heavy = ${item.n_heavy})\nRole: ${item.role}`;
          s += `<g data-tip-title="${esc(item.ligand)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(item.ligand)}</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${(sx(item.vina_dG_kcal_mol) - pL2).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          s += `<text x="${(sx(item.vina_dG_kcal_mol) + 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10.5" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${item.vina_dG_kcal_mol.toFixed(2)} (LE=${item.ligand_efficiency_LE.toFixed(2)})</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">PARP10 Catalytic Pocket Affinity ΔG (kcal/mol)</text>`;
        svg.innerHTML = s;

        const headers = ['Ligand', 'Role', 'N_heavy', 'PARP10 ΔG (kcal/mol)', 'Ligand Efficiency (LE)'];
        const rows = list.map(x => [x.ligand, x.role, x.n_heavy, x.vina_dG_kcal_mol, x.ligand_efficiency_LE]);
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-vina-parp10.csv', headers, rows });
      } else if (view === 'viral') {
        const dt = viral.viral_vs_host_dual_mechanism_table;
        const pL2 = 150, pR2 = 185;
        const xMin = -4.2, xMax = 1.0;
        const sx = v => pL2 + ((v - xMin) / (xMax - xMin)) * (W - pL2 - pR2);
        const x0 = sx(0);
        const rowH = (H - pT - pB) / dt.length;
        let s = '';
        [-4, -3, -2, -1, 0, 1].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 0 ? COL.navy : COL.grid}" ${v === -1.5 ? 'stroke-dasharray="4,3"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v > 0 ? '+' : ''}${v}</text>`;
        });
        s += `<line x1="${sx(-1.5).toFixed(1)}" y1="${pT}" x2="${sx(-1.5).toFixed(1)}" y2="${H - pB}" stroke="${COL.teal}" stroke-dasharray="5,4"/>`;
        dt.forEach((r, i) => {
          const ym = pT + (i + 0.5) * rowH;
          const m = r.Mpro_ddG, p = r.PLpro_ddG, h = r.Host_TLR2_ddG;
          const pNote = p < -6 ? ' [note: PLpro decoy box steric clash]' : '';
          const tip = `${r.ligand} (${r.source}, N_heavy=${r.n_heavy})\nMpro (7VH8): ΔG=${r.Mpro_dG}, ΔΔG=${m}, LE=${r.Mpro_LE}\nPLpro (7CMD): ΔG=${r.PLpro_dG}, ΔΔG=${p}${pNote}, LE=${r.PLpro_LE}\nHost TLR2: ΔΔG=${h ?? 'n/a'}\nClass: ${r.mechanism_class}`;
          s += `<g data-tip-title="${esc(r.ligand)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(r.ligand)}</text>`;
          [[m, -5, COL.cobalt], [Math.max(xMin, p), 0, COL.purple], ...(h != null ? [[h, 5, COL.teal]] : [])].forEach(([v, dy, col]) => {
            const vc = Math.max(xMin, Math.min(xMax, v));
            s += `<rect x="${Math.min(x0, sx(vc)).toFixed(1)}" y="${(ym + dy - 2.2).toFixed(1)}" width="${Math.max(2, Math.abs(sx(vc) - x0)).toFixed(1)}" height="4.4" fill="${col}" rx="1"/>`;
          });
          s += `<text x="${W - pR2 + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${r.mechanism_class.includes('DUAL') ? COL.teal : (r.mechanism_class.includes('ARTIFACT') ? COL.crimson : COL.muted)}">${esc(r.mechanism_class.replace(/_/g, ' '))}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">Guard G20 Decoy Selectivity ΔΔG (kcal/mol): Blue=Mpro · Purple=PLpro · Teal=Host TLR2 (more negative = more selective)</text>`;
        svg.innerHTML = s;
        const headers = ['Ligand', 'Source', 'Mpro ΔG (ΔΔG)', 'PLpro ΔG (ΔΔG)', 'Host TLR2 ΔΔG', 'Mechanism Class'];
        const rows = dt.map(r => [r.ligand, r.source, `${r.Mpro_dG} (${r.Mpro_ddG})`, `${r.PLpro_dG} (${r.PLpro_ddG})`, r.Host_TLR2_ddG ?? '—', r.mechanism_class]);
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-viral-vs-host-dual-mechanism.csv', headers, rows });
      } else if (view === 'openmm') {
        const mds = f3Md.openmm_300K_md_Mpro_7VH8;
        const mproMap = Object.fromEntries(f3Md.receptors_covalent_geometry.Mpro_7VH8_Cys145.docking_covalent_rows.map(x => [x.ligand, x]));
        const keapMap = Object.fromEntries(f3Md.receptors_covalent_geometry.KEAP1_4CXI_Cys151.docking_covalent_rows.map(x => [x.ligand, x]));
        const pL2 = 145, pR2 = 205;
        const xMax = 8.0;
        const sx = v => pL2 + (Math.min(xMax, Math.max(0, v)) / xMax) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / mds.length;
        let s = '';
        [0, 1, 2, 3, 4, 5, 6, 7, 8].forEach(v => {
          const isCut = v === 3;
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${isCut ? COL.teal : COL.grid}" ${isCut ? 'stroke-dasharray="5,3" stroke-width="1.5"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${isCut ? COL.teal : COL.muted}" font-family="JetBrains Mono,monospace">${v} Å</text>`;
        });
        mds.forEach((r, i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(20, rowH * 0.62);
          const mp = mproMap[r.ligand] || {};
          const kp = keapMap[r.ligand] || {};
          const col = r.stability_class === 'THERMALLY_STABLE_BOUND' ? (r.panel_role === 'covalent_pos_ctrl' ? COL.purple : COL.teal)
            : (r.stability_class === 'METASTABLE_SHIFTED' ? COL.amber : COL.crimson);
          const kDist = kp.covalent_geometry_top_pose ? `${kp.covalent_geometry_top_pose.cys_SG_to_electrophile_A} Å` : 'non-covalent';
          const tip = `${r.ligand} (${r.panel_role})\nOpenMM 300 K MD (${r.duration_ps} ps, ${r.platform}): eq_RMSD = ${r.equilibrated_mean_RMSD_A} Å (final ${r.final_RMSD_A} Å)\nMpro Rigid Vina = ${mp.vina_dG_kcal_mol} kcal/mol (LE=${mp.ligand_efficiency_LE}, bound strain=${mp.bound_strain_kcal_mol} kcal/mol)\nCys145 eq mean = ${r.cys145_to_electrophile_or_min_eq_mean_A} Å (min ${r.cys145_min_distance_A} Å)\nKEAP1 Cys151 covalent d(SG->Cb) = ${kDist}\nVerdict: ${r.stability_class}`;
          s += `<g data-tip-title="${esc(r.ligand)} (F3 OpenMM 300 K MD)" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(r.ligand)}</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, sx(r.equilibrated_mean_RMSD_A) - pL2).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" rx="2"/>`;
          const lbl = `${r.equilibrated_mean_RMSD_A.toFixed(2)} Å · ${r.stability_class === 'THERMALLY_STABLE_BOUND' ? 'STABLE' : (r.stability_class === 'METASTABLE_SHIFTED' ? 'SHIFTED' : 'DISSOCIATED')}`;
          s += `<text x="${W - pR2 + 8}" y="${(ym + 4).toFixed(1)}" font-size="10" font-family="JetBrains Mono,monospace" fill="${col}">${esc(lbl)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">F3 OpenMM 300 K MD (AMBER14 + OpenFF Sage 2.2 + OBC2): Equilibrated Ligand RMSD in Mpro 7VH8 (&lt;3.0 Å = Stable)</text>`;
        svg.innerHTML = s;
        const headers = ['Ligand', 'Rigid Vina Mpro', 'Bound Strain (kcal/mol)', 'OpenMM eq_RMSD (Å)', 'Cys145 Mean (Min) Å', 'KEAP1 Cys151 d(SG→Cβ)', '300 K Thermal Verdict'];
        const rows = mds.map(r => {
          const mp = mproMap[r.ligand] || {};
          const kp = keapMap[r.ligand] || {};
          const kDist = kp.covalent_geometry_top_pose ? `${kp.covalent_geometry_top_pose.cys_SG_to_electrophile_A} Å` : 'non-covalent';
          return [r.ligand, mp.vina_dG_kcal_mol ?? '—', mp.bound_strain_kcal_mol ?? '—', r.equilibrated_mean_RMSD_A, `${r.cys145_to_electrophile_or_min_eq_mean_A} (${r.cys145_min_distance_A})`, kDist, r.stability_class];
        });
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-f3-openmm-300k-md-and-covalent.csv', headers, rows });
      } else if (view === 'tip3p') {
        const cpx = f6Tip.complexes;
        const pL2 = 66, pR2 = 225, pT2 = 26, pB2 = 46;
        const maxR = Math.max(5.5, ...cpx.flatMap(c => c.rmsd_trace_25pt_A)) * 1.08;
        const sx = i => pL2 + (i / 24) * (W - pL2 - pR2);
        const sy = v => pT2 + ((maxR - v) / maxR) * (H - pT2 - pB2);
        const colors = [COL.teal, COL.cobalt, COL.crimson, COL.purple];
        let s = '';
        for (let v = 0; v <= Math.ceil(maxR); v += Math.max(1, Math.round(maxR / 6))) {
          s += `<line x1="${pL2}" y1="${sy(v).toFixed(1)}" x2="${W - pR2}" y2="${sy(v).toFixed(1)}" stroke="${COL.grid}"/>`;
          s += `<text x="${pL2 - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v} Å</text>`;
        }
        s += `<line x1="${pL2}" y1="${sy(3.5).toFixed(1)}" x2="${W - pR2}" y2="${sy(3.5).toFixed(1)}" stroke="${COL.amber}" stroke-dasharray="6,4" stroke-width="1.4"/>`;
        s += `<text x="${pL2 + 6}" y="${(sy(3.5) - 5).toFixed(1)}" font-size="10" font-weight="700" fill="${COL.amber}">Explicit-TIP3P Stability Threshold (3.5 Å)</text>`;
        [0, 0.5, 1.0, 1.5, 2.0].forEach(ns => {
          const x = sx((ns / (f6Tip.md_duration_ns || 2.0)) * 24);
          s += `<line x1="${x.toFixed(1)}" y1="${pT2}" x2="${x.toFixed(1)}" y2="${H - pB2}" stroke="${COL.grid}"/>`;
          s += `<text x="${x.toFixed(1)}" y="${H - pB2 + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${ns.toFixed(1)} ns</text>`;
        });
        cpx.forEach((c, idx) => {
          const col = colors[idx % colors.length];
          const tr = c.rmsd_trace_25pt_A || [];
          const pts = tr.map((v, i) => `${sx((i / Math.max(1, tr.length - 1)) * 24).toFixed(1)},${sy(v).toFixed(1)}`).join(' ');
          const tip = `${c.complex} (${c.total_atoms.toLocaleString()} atoms, ${c.n_explicit_water_molecules.toLocaleString()} TIP3P H2O)\nEquilibrated (1–2 ns) RMSD: ${c.equilibrated_mean_RMSD_A} ± ${c.equilibrated_sd_RMSD_A} Å (final ${c.final_RMSD_A} Å)\nPocket Contact (<4 Å): ${c.pocket_contact_persistence_pct}% (${c.mean_heavy_contacts_4A} heavy atoms)\nDirect H-bonds: ${c.mean_direct_hbonds_eq} · TIP3P Water-Bridged H-bonds: ${c.mean_water_bridged_hbonds_eq}\n${c.covalent_adduct ? `Covalent Cys151 Sγ–Cβ Bond: ${c.cys_target_eq_mean_dist_A} Å · Loop RMSF: ${c.cys_loop_ca_RMSF_A} Å` : `Target Cys dist: ${c.cys_target_eq_mean_dist_A} Å · Loop RMSF: ${c.cys_loop_ca_RMSF_A} Å`}\nVerdict: ${c.stability_class}`;
          s += `<g data-tip-title="${esc(c.complex)} (F6 Explicit TIP3P)" data-tip="${esc(tip)}">`;
          s += `<polyline fill="none" stroke="${col}" stroke-width="2.4" points="${pts}"/>`;
          const ly = pT2 + 18 + idx * 66;
          s += `<rect x="${W - pR2 + 10}" y="${ly - 12}" width="206" height="58" rx="4" fill="#f8fafd" stroke="${col}" stroke-width="1.2"/>`;
          s += `<text x="${W - pR2 + 18}" y="${ly + 2}" font-size="10" font-weight="700" fill="${col}">${esc(c.complex.replace(/_/g, ' ').slice(0, 26))}</text>`;
          s += `<text x="${W - pR2 + 18}" y="${ly + 17}" font-size="9.5" font-family="JetBrains Mono,monospace" fill="${COL.navy}">eq=${c.equilibrated_mean_RMSD_A}±${c.equilibrated_sd_RMSD_A} Å · ${c.pocket_contact_persistence_pct}%</text>`;
          s += `<text x="${W - pR2 + 18}" y="${ly + 32}" font-size="9" font-family="JetBrains Mono,monospace" fill="${COL.muted}">HB=${c.mean_direct_hbonds_eq} · H₂O=${c.mean_water_bridged_hbonds_eq}${c.covalent_adduct ? ` · S–C=${c.cys_target_eq_mean_dist_A}Å` : ''}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.8" fill="${COL.navyMid}">F6 Explicit-Water TIP3P + 0.15 M NaCl PME NPT MD (2.0 ns, 300 K, 1 bar) — Cα-Aligned Ligand RMSD (Guard G29)</text>`;
        svg.innerHTML = s;
        const headers = ['Complex', 'Total Atoms (TIP3P H₂O)', 'eq RMSD (Å)', 'Contact %', 'Direct HB', 'H₂O-Bridged HB', 'Target Cys (Å)', 'Loop RMSF (Å)', 'TIP3P Verdict'];
        const rows = cpx.map(c => [
          c.complex, `${c.total_atoms.toLocaleString()} (${c.n_explicit_water_molecules.toLocaleString()})`,
          `${c.equilibrated_mean_RMSD_A} ± ${c.equilibrated_sd_RMSD_A}`, `${c.pocket_contact_persistence_pct}%`,
          c.mean_direct_hbonds_eq, c.mean_water_bridged_hbonds_eq, c.cys_target_eq_mean_dist_A ?? '—',
          c.cys_loop_ca_RMSF_A, c.stability_class
        ]);
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-f6-explicit-tip3p-and-covalent-md.csv', headers, rows });
      } else if (view === 'mmgbsa' && f8Mmgbsa) {
        const cpx = f8Mmgbsa.complexes;
        const pL2 = 215, pR2 = 210;
        const minDG = Math.min(-45, ...cpx.map(c => c.dG_mmgbsa_pooled_mean_kcal_mol - c.dG_mmgbsa_pooled_sd_kcal_mol)) * 1.08;
        const sx = v => pL2 + ((0 - v) / (0 - minDG)) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / cpx.length;
        let s = '';
        [0, -10, -20, -30, -40, -50].filter(v => v >= minDG).forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === -15 ? COL.teal : COL.grid}" ${v === -15 ? 'stroke-dasharray="5,3"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
        });
        cpx.forEach((c, i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(24, rowH * 0.58);
          const col = c.role.includes('positive') ? COL.purple : (c.role.includes('negative') ? COL.crimson : (c.complex.includes('TLR2') ? COL.cobalt : COL.teal));
          const xEnd = sx(c.dG_mmgbsa_pooled_mean_kcal_mol);
          const xLo = sx(c.dG_mmgbsa_pooled_mean_kcal_mol - c.dG_mmgbsa_pooled_sd_kcal_mol);
          const xHi = sx(Math.min(0, c.dG_mmgbsa_pooled_mean_kcal_mol + c.dG_mmgbsa_pooled_sd_kcal_mol));
          const tip = `${c.complex} (${c.role}, N_heavy=${c.n_heavy})\nMulti-Replica Explicit TIP3P (${c.n_replicas}×, ${c.total_md_ns} ns, ${c.n_mmgbsa_snapshots} frames)\nMM-GBSA ΔG_bind = ${c.dG_mmgbsa_pooled_mean_kcal_mol} ± ${c.dG_mmgbsa_pooled_sd_kcal_mol} kcal/mol (rep SEM ±${c.dG_mmgbsa_replica_sem_kcal_mol})\nFree-Energy Ligand Efficiency LE_GBSA = ${c.LE_mmgbsa_kcal_per_heavy} kcal/mol/heavy\nMean eq_RMSD = ${c.mean_eq_RMSD_A} Å · Direct HB = ${c.mean_direct_hbonds} · H2O HB = ${c.mean_water_bridged_hbonds}`;
          s += `<g data-tip-title="${esc(c.complex)} (F8 MM-GBSA)" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="10.8" font-weight="700" fill="${COL.navyMid}">${esc(c.complex.replace(/_/g, ' '))}</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(4, xEnd - pL2).toFixed(1)}" height="${bh.toFixed(1)}" fill="${col}" fill-opacity="0.88" rx="2.5"/>`;
          s += `<line x1="${xHi.toFixed(1)}" y1="${ym.toFixed(1)}" x2="${xLo.toFixed(1)}" y2="${ym.toFixed(1)}" stroke="${COL.navy}" stroke-width="1.5"/>`;
          s += `<text x="${W - pR2 + 8}" y="${(ym + 4).toFixed(1)}" font-size="9.8" font-family="JetBrains Mono,monospace" fill="${col}">${c.dG_mmgbsa_pooled_mean_kcal_mol.toFixed(1)} · LE=${c.LE_mmgbsa_kcal_per_heavy.toFixed(3)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="10.6" fill="${COL.navyMid}">F8 Multi-Replica Explicit TIP3P → OpenMM MM-GBSA ΔG_bind (kcal/mol; further right = stronger binding) &amp; LE_GBSA</text>`;
        svg.innerHTML = s;
        const headers = ['Complex', 'Role', 'N_heavy', 'MD (ns)', 'MM-GBSA ΔG (kcal/mol)', 'Rep SEM', 'LE_GBSA', 'Mean eq_RMSD (Å)', 'Direct / H₂O HB'];
        const rows = cpx.map(c => [
          c.complex, c.role, c.n_heavy, c.total_md_ns, `${c.dG_mmgbsa_pooled_mean_kcal_mol} ± ${c.dG_mmgbsa_pooled_sd_kcal_mol}`,
          c.dG_mmgbsa_replica_sem_kcal_mol, c.LE_mmgbsa_kcal_per_heavy, c.mean_eq_RMSD_A, `${c.mean_direct_hbonds} / ${c.mean_water_bridged_hbonds}`
        ]);
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-f8-mmgbsa-binding-free-energy.csv', headers, rows });
      } else {
        const arm = cg.arm_a_multicell_6cell_replication_tahoe;
        const base = arm['D-Glucose'];
        const order = ['Withaferin A', 'Glycyrrhizic acid', 'Andrographolide', 'Costunolide', '6-Gingerol', 'Echitamine', 'Apigenin', 'Eugenol', 'Piperine'];
        const pL2 = 155, pR2 = 34;
        const sx = v => pL2 + ((v - (-1.0)) / 3.7) * (W - pL2 - pR2);
        const x0 = sx(0);
        const rowH = (H - pT - pB) / order.length;
        let s = '';
        [-0.5, 0, 0.5, 1.0, 1.5, 2.0, 2.5].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 0 ? COL.navy : COL.grid}" stroke-width="${v === 0 ? 1.3 : 1}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v > 0 ? '+' : ''}${v.toFixed(1)}</text>`;
        });
        order.forEach((k, i) => {
          const item = arm[k];
          const ym = pT + (i + 0.5) * rowH, h = 7;
          const dn = item.mean_nrf2_z - base.mean_nrf2_z;
          const dk = item.mean_nfkb_z - base.mean_nfkb_z;
          const di = item.mean_ifn_z - base.mean_ifn_z;
          const tip = `6 Tahoe A549 cells vs D-Glucose:\nΔ NRF2 = ${dn > 0 ? '+' : ''}${dn.toFixed(2)} (p=${Number(item.vs_glucose_nrf2_p).toFixed(3)})\nΔ NF-κB = ${dk > 0 ? '+' : ''}${dk.toFixed(2)} (p=${Number(item.vs_glucose_nfkb_p).toFixed(3)})\nΔ IFN = ${di > 0 ? '+' : ''}${di.toFixed(2)} (p=${Number(item.vs_glucose_ifn_p).toFixed(3)})\nDual p = ${Number(item.vs_glucose_dual_p).toFixed(3)}`;
          s += `<g data-tip-title="${esc(k)} (${esc(item.group)})" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(k)}</text>`;
          [[dn, -h, COL.teal], [dk, 0, COL.crimson], [di, h, COL.cobalt]].forEach(([v, dy, col]) => {
            s += `<rect x="${Math.min(x0, sx(v)).toFixed(1)}" y="${(ym + dy - h / 2).toFixed(1)}" width="${Math.max(2, Math.abs(sx(v) - x0)).toFixed(1)}" height="${h}" fill="${col}" rx="1.5"/>`;
          });
          s += `</g>`;
        });
        s += `<rect x="${W - 310}" y="${pT + 2}" width="272" height="24" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<rect x="${W - 300}" y="${pT + 9}" width="10" height="10" fill="${COL.teal}"/><text x="${W - 285}" y="${pT + 18}" font-size="10.5" fill="${COL.navy}">Δ NRF2</text>`;
        s += `<rect x="${W - 225}" y="${pT + 9}" width="10" height="10" fill="${COL.crimson}"/><text x="${W - 210}" y="${pT + 18}" font-size="10.5" fill="${COL.navy}">Δ NF-κB</text>`;
        s += `<rect x="${W - 140}" y="${pT + 9}" width="10" height="10" fill="${COL.cobalt}"/><text x="${W - 125}" y="${pT + 18}" font-size="10.5" fill="${COL.navy}">Δ Type-I IFN</text>`;
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">Mean CellGemma-e4b Z-Shift vs D-Glucose (6 Tahoe Single Cells)</text>`;
        svg.innerHTML = s;

        const headers = ['Compound', 'Group', 'Mean NRF2 z', 'Mean NF-κB z', 'Mean IFN z', 'Dual Score', 'Dual p vs Glucose'];
        const rows = order.map(k => { const x = arm[k]; return [k, x.group, x.mean_nrf2_z.toFixed(3), x.mean_nfkb_z.toFixed(3), x.mean_ifn_z.toFixed(3), x.mean_dual_score.toFixed(3), Number(x.vs_glucose_dual_p).toFixed(4)]; });
        SKY.setTable('tbl-pharma', headers, rows);
        SKY.csvBuilders.pharma = () => ({ filename: 'sky-cellgemma-6cell-replication.csv', headers, rows });
      }
      SKY.bindTooltips(svg);
    }

    document.querySelectorAll('[data-pharma-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        view = btn.dataset.pharmaView;
        document.querySelectorAll('[data-pharma-view]').forEach(b => b.classList.toggle('active', b === btn));
        render();
      });
    });
    render();
  }

  /* =========================================================================
     EXPLORER 5: 285-STUDY META-EPIDEMIOLOGY & TRIAL POWER CALCULATOR
     ========================================================================= */
  async function initMetaExplorer() {
    const [meta, eco, t1Forensic, t4Multi, t4Mut, bc100] = await Promise.all([
      loadJSON('assets/data/meta_epidemiology_audit_285.json'),
      loadJSON('assets/data/ssiar_unified_ecosystem_audit.json'),
      loadJSON('assets/data/t1_fulltext_forensic_audit.json').catch(() => null),
      loadJSON('assets/data/t4_multiverse_spec_curves.json').catch(() => null),
      loadJSON('assets/data/t4_guard_mutation_testing.json').catch(() => null),
      loadJSON('assets/data/bioconfound100_leaderboard.json').catch(() => null),
    ]);
    const svg = document.getElementById('svg-meta');
    const pwrCtrl = document.getElementById('meta-power-controls');
    const slN = document.getElementById('sl-n');
    const slD = document.getElementById('sl-d');
    const slDrop = document.getElementById('sl-drop');
    let view = 'pcurve';

    // Accurate normal CDF for two-arm power calculation (alpha=0.05 two-sided)
    const erf = x => {
      const sgn = x < 0 ? -1 : 1;
      const ax = Math.abs(x);
      const t = 1 / (1 + 0.3275911 * ax);
      const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-ax * ax);
      return sgn * y;
    };
    const normCdf = z => 0.5 * (1 + erf(z / Math.SQRT2));
    const calcPower = (totalN, d, dropPct) => {
      const nArm = Math.max(4, (totalN * (1 - dropPct / 100)) / 2);
      const ncp = d * Math.sqrt(nArm / 2);
      return 100 * (1 - normCdf(1.96 - ncp) + normCdf(-1.96 - ncp));
    };

    function render() {
      pwrCtrl.hidden = view !== 'power';
      const W = 960, H = 320, pL = 62, pR = 26, pT = 26, pB = 46;

      if (view === 'pcurve') {
        const pc = meta.pcurve_evidential_value.primary_one_per_rct_Simonsohn;
        const pa = meta.pcurve_evidential_value.all_exact_rct_pvals_sensitivity;
        const labels = ['< 0.01', '0.01–0.02', '0.02–0.03', '0.03–0.04', '0.04–0.05'];
        const p1 = pc['bins_0.00_to_0.05_by_0.01'].map(c => (100 * c) / pc.n_exact_p_under_05);
        const p2 = pa['bins_0.00_to_0.05_by_0.01'].map(c => (100 * c) / pa.n_exact_p_under_05);
        const sx = i => pL + ((i + 0.3) / 4.6) * (W - pL - pR);
        const sy = v => pT + ((75 - v) / 75) * (H - pT - pB);

        let s = '';
        [0, 20, 40, 60].forEach(v => {
          s += `<line x1="${pL}" y1="${sy(v).toFixed(1)}" x2="${W - pR}" y2="${sy(v).toFixed(1)}" stroke="${v === 20 ? COL.crimson : COL.grid}" ${v === 20 ? 'stroke-dasharray="5,4"' : ''}/>`;
          s += `<text x="${pL - 8}" y="${(sy(v) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}%</text>`;
        });
        s += `<text x="${W - pR - 4}" y="${(sy(20) - 6).toFixed(1)}" text-anchor="end" font-size="10.5" fill="${COL.crimson}">Flat Null (20% per bin)</text>`;
        s += `<polyline fill="none" stroke="${COL.tealLt}" stroke-width="2" stroke-dasharray="6,4" points="${p2.map((v, i) => `${sx(i).toFixed(1)},${sy(v).toFixed(1)}`).join(' ')}"/>`;
        s += `<polyline fill="none" stroke="${COL.navy}" stroke-width="3" points="${p1.map((v, i) => `${sx(i).toFixed(1)},${sy(v).toFixed(1)}`).join(' ')}"/>`;
        labels.forEach((lbl, i) => {
          s += `<circle cx="${sx(i).toFixed(1)}" cy="${sy(p1[i]).toFixed(1)}" r="6" fill="${COL.navy}" stroke="#fff" stroke-width="2" data-tip-title="Bin ${lbl}" data-tip="Primary 1/RCT: ${p1[i].toFixed(1)}% (${pc['bins_0.00_to_0.05_by_0.01'][i]}/${pc.n_exact_p_under_05})\nAll exact RCT p: ${p2[i].toFixed(1)}% (${pa['bins_0.00_to_0.05_by_0.01'][i]}/${pa.n_exact_p_under_05})"/>`;
          s += `<text x="${sx(i).toFixed(1)}" y="${(sy(p1[i]) - 11).toFixed(1)}" text-anchor="middle" font-size="11" font-weight="700" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${p1[i].toFixed(0)}%</text>`;
          s += `<text x="${sx(i).toFixed(1)}" y="${H - 22}" text-anchor="middle" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${lbl}</text>`;
        });
        s += `<rect x="${W - 365}" y="${pT + 6}" width="335" height="62" rx="4" fill="#f0f4fa" stroke="${COL.grid}"/>`;
        s += `<text x="${W - 353}" y="${pT + 24}" font-size="11" font-weight="700" fill="${COL.navy}">Verdict: STRONG EVIDENTIAL VALUE</text>`;
        s += `<text x="${W - 353}" y="${pT + 42}" font-size="10.5" fill="${COL.navyMid}" font-family="JetBrains Mono,monospace">Primary 1/RCT: Z = +2.994 (p = 0.00138)</text>`;
        s += `<text x="${W - 353}" y="${pT + 58}" font-size="10.5" fill="${COL.teal}" font-family="JetBrains Mono,monospace">All Exact RCT p: Z = +4.086 (p = 2.19e-5)</text>`;
        svg.innerHTML = s;

        const headers = ['p-Value Bin', 'Primary 1/RCT Count', 'Primary (%)', 'All Exact RCT Count', 'All Exact (%)'];
        const rows = labels.map((l, i) => [l, pc['bins_0.00_to_0.05_by_0.01'][i], p1[i].toFixed(1), pa['bins_0.00_to_0.05_by_0.01'][i], p2[i].toFixed(1)]);
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-simonsohn-pcurve.csv', headers, rows });
      } else if (view === 'forensic' && t1Forensic) {
        const mm = t1Forensic.multi_estimator_meta_analysis;
        const mod = mm.stratified_by_modality;
        const sc = t1Forensic.statcheck_forensic_audit;
        const gg = t1Forensic.grim_grimmer_forensic_audit;
        const ae = t1Forensic.adverse_event_reporting_audit;
        const items = [
          ['Waitlist / TAU (All AoL, k=9)', mm.stratified_by_comparator.waitlist_or_tau.estimators.HKSJ, COL.amber],
          ['Overall Clean RCTs (k=15)', mm.overall_all_independent_rcts.estimators.HKSJ, COL.cobalt],
          ['Active Controls (Incl. Herbal, k=6)', mm.stratified_by_comparator.active_control.estimators.HKSJ, COL.tealLt],
          ['Pure SKY/Contemp. Active (k=4)', mod.sky_and_contemplative_only.active_control.estimators.HKSJ, COL.teal],
        ];
        const pL2 = 255, pR2 = 100;
        const sx = v => pL2 + ((v - (-0.55)) / 1.85) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / items.length;
        let s = '';
        [-0.5, 0, 0.25, 0.5, 0.75, 1.0].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 0 ? COL.crimson : COL.grid}" ${v === 0 ? 'stroke-dasharray="5,4" stroke-width="1.4"' : ''}/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v > 0 ? '+' : ''}${v.toFixed(2)}</text>`;
        });
        items.forEach(([lbl, est, col], i) => {
          const ym = pT + (i + 0.5) * rowH;
          const [lo, hi] = est.ci95;
          const tip = `${lbl}\nREML Hedges' g = ${est.g >= 0 ? '+' : ''}${est.g.toFixed(4)}\nConservative HKSJ 95% CI = [${lo.toFixed(4)}, ${hi.toFixed(4)}] (p = ${est.p})\nWaitlist vs Active Q_b = ${mm.stratified_by_comparator.subgroup_heterogeneity_test.Q_between} (p = ${mm.stratified_by_comparator.subgroup_heterogeneity_test.p_between})`;
          s += `<g data-tip-title="${esc(lbl)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11.2" font-weight="700" fill="${COL.navyMid}">${esc(lbl)}</text>`;
          s += `<line x1="${sx(lo).toFixed(1)}" y1="${ym.toFixed(1)}" x2="${sx(hi).toFixed(1)}" y2="${ym.toFixed(1)}" stroke="${COL.navy}" stroke-width="2.2"/>`;
          s += `<circle cx="${sx(est.g).toFixed(1)}" cy="${ym.toFixed(1)}" r="6.5" fill="${col}" stroke="#fff" stroke-width="1.8"/>`;
          s += `<text x="${(sx(hi) + 8).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">g=${est.g >= 0 ? '+' : ''}${est.g.toFixed(3)}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 5}" text-anchor="middle" font-size="10.2" fill="${COL.navyMid}">231 Clean · 72 OA XMLs · GRIM ${gg.n_grim_passed}/${gg.n_grim_cells_tested} (0 strict fail) · Statcheck ${sc.inconsistency_rate_pct}% incons · AE omitted ${ae.missing_adverse_event_rate_pct}% (39/50)</text>`;
        svg.innerHTML = s;
        const headers = ['Forensic Stratum / Metric (Guard G33)', 'k / Count', 'REML g / Rate', 'HKSJ 95% CI / Detail', 'p / Status'];
        const rows = [
          ...items.map(([lbl, e]) => [lbl, e.df_t + 1, `${e.g >= 0 ? '+' : ''}${e.g.toFixed(4)}`, `[${e.ci95[0].toFixed(4)}, ${e.ci95[1].toFixed(4)}]`, `HKSJ p=${e.p}`]),
          ['GRIM / GRIMMER XML Table Forensics', `${gg.n_grim_cells_tested} cells`, `${gg.grim_pass_rate_pct}% pass`, `${gg.n_grim_failed_strict} strict GRIM fail / ${gg.n_grimmer_failed_strict} strict GRIMMER fail`, 'PASS'],
          ['Nuijten Statcheck (Methods 1-tail aware)', `${sc.n_statistics_extracted} stats`, `${sc.inconsistency_rate_pct}% incons`, `${sc.n_gross_decision_errors_both_tails} both-tail gross decision err`, 'AUDITED'],
          ['Adverse-Event Reporting (50 Clean RCTs)', `${ae.n_rcts_reporting_adverse_events}/50`, `${ae.missing_adverse_event_rate_pct}% omitted`, `OA full-text: ${ae.fulltext_oa_rcts.n_reporting_ae}/${ae.fulltext_oa_rcts.n_total} report AEs`, 'MAJOR GAP'],
        ];
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-t1-fulltext-forensic-modality-meta.csv', headers, rows });
      } else if (view === 'multiverse' && bc100 && t4Multi) {
        const lb = bc100.leaderboard;
        const pL2 = 240, pR2 = 95;
        const sx = v => pL2 + ((v - (-0.8)) / 2.0) * (W - pL2 - pR2);
        const x0 = sx(0);
        const rowH = (H - pT - pB) / lb.length;
        let s = '';
        [-0.6, -0.3, 0, 0.3, 0.6, 1.0].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${v === 0 ? COL.navy : COL.grid}" stroke-width="${v === 0 ? 1.3 : 1}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="10.5" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v > 0 ? '+' : ''}${v.toFixed(1)}</text>`;
        });
        lb.forEach((r, i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.62);
          const m = r.overall.mcc;
          const col = r.solver === 'Guarded_SkyAllSci_Solver' ? COL.teal : (r.solver.includes('Dummy') ? COL.steel : COL.crimson);
          const tip = `${r.solver}\nAccuracy = ${(r.overall.accuracy * 100).toFixed(1)}% · BalAcc = ${(r.overall.balanced_accuracy * 100).toFixed(1)}%\nF1 = ${r.overall.f1_signal.toFixed(3)} · MCC = ${m >= 0 ? '+' : ''}${m.toFixed(3)}\nFPR on 72 Traps = ${(r.overall.fpr_on_traps * 100).toFixed(1)}% · FNR on 28 Signals = ${(r.overall.fnr_on_signals * 100).toFixed(1)}%`;
          s += `<g data-tip-title="${esc(r.solver)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="10.8" font-weight="700" fill="${COL.navyMid}">${esc(r.solver.replace(/_/g, ' '))}</text>`;
          s += `<rect x="${Math.min(x0, sx(m)).toFixed(1)}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(3, Math.abs(sx(m) - x0)).toFixed(1)}" height="${bh}" fill="${col}" rx="2"/>`;
          s += `<text x="${(m >= 0 ? sx(m) + 6 : sx(m) - 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" text-anchor="${m >= 0 ? 'start' : 'end'}" font-size="10" font-weight="700" font-family="JetBrains Mono,monospace" fill="${col}">${m >= 0 ? '+' : ''}${m.toFixed(3)}</text>`;
          s += `</g>`;
        });
        const gc = t4Multi.G_COMP1_numerical_convergence.overall_passed;
        const ms = t4Mut ? `${t4Mut.structural_bypass_suite.n_killed}/${t4Mut.structural_bypass_suite.n_mutants}` : '21/22';
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 5}" text-anchor="middle" font-size="10.1" fill="${COL.navyMid}">BioConfound-100 Zero-Stub MCC (TF-IDF Text-Leakage MCC=−0.165) · All_Science G-COMP1 Convergence: ${gc ? 'PASS' : 'FAIL'} · Structural Mutants Killed: ${ms}</text>`;
        svg.innerHTML = s;
        const headers = ['Solver / Verification Gate (G34 & G36)', 'Accuracy', 'BalAcc', 'F1 (Signal)', 'MCC / Status'];
        const rows = [
          ...lb.map(r => [r.solver, `${(r.overall.accuracy * 100).toFixed(1)}%`, `${(r.overall.balanced_accuracy * 100).toFixed(1)}%`, r.overall.f1_signal.toFixed(3), `${r.overall.mcc >= 0 ? '+' : ''}${r.overall.mcc.toFixed(3)}`]),
          ['TF-IDF 5-Fold Zero-Data Text Adversary', '52.0%', '41.6%', '0.172', '−0.165 (ZERO LEAKAGE PASS)'],
          ['All_Science G-COMP1 ODE/PDE Convergence', '4 ODE dt + 3 PDE dt', 'V_crit exact', '0.10 Hz peak invariant', gc ? 'PASS' : 'FAIL'],
          ['Guard Mutation Suite (Structural Bypass)', ms, 'M18 hardened (F=8.0)', '23/23 CI Guards', 'VERIFIED'],
        ];
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-t4-multiverse-bioconfound100-leaderboard.csv', headers, rows });
      } else if (view === 'ecosystem') {
        const mods = Object.entries(eco.modality_evidence_matrix);
        const pL2 = 275, pR2 = 120;
        const maxTot = Math.max(...mods.map(([, v]) => v.tier1_clean + v.tier2_preprint_proto + v.tier3_quarantined));
        const sx = v => pL2 + (v / (maxTot * 1.08)) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / mods.length;
        let s = '';
        [0, 50, 100, 150, 200].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
        });
        mods.forEach(([name, v], i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.65);
          const x1 = sx(v.tier1_clean), x2 = sx(v.tier1_clean + v.tier2_preprint_proto), x3 = sx(v.tier1_clean + v.tier2_preprint_proto + v.tier3_quarantined);
          const tip = `${name}\nTier 1 Clean Peer-Reviewed: ${v.tier1_clean} (${v.tier1_rcts} RCTs)\nTier 2 Preprints/Protocols: ${v.tier2_preprint_proto}\nTier 3 Quarantined (Guard G24): ${v.tier3_quarantined}`;
          s += `<g data-tip-title="${esc(name)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="700" fill="${COL.navyMid}">${esc(name)}</text>`;
          if (v.tier1_clean > 0) s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(2, x1 - pL2).toFixed(1)}" height="${bh}" fill="${COL.navy}" rx="2"/>`;
          if (v.tier2_preprint_proto > 0) s += `<rect x="${x1.toFixed(1)}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(2, x2 - x1).toFixed(1)}" height="${bh}" fill="${COL.amber}"/>`;
          if (v.tier3_quarantined > 0) s += `<rect x="${x2.toFixed(1)}" y="${(ym - bh / 2).toFixed(1)}" width="${Math.max(2, x3 - x2).toFixed(1)}" height="${bh}" fill="${COL.crimson}"/>`;
          s += `<text x="${(x3 + 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10" font-family="JetBrains Mono,monospace" fill="${COL.navy}">T1:${v.tier1_clean} · T2:${v.tier2_preprint_proto} · Q:${v.tier3_quarantined}</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 6}" text-anchor="middle" font-size="11" fill="${COL.navyMid}">Unified SSIAR 258 + PubMed Union (231 Tier-1 Clean · 14 Tier-2 · 25 Guard G24 Quarantined)</text>`;
        svg.innerHTML = s;
        const headers = ['AoL Research Modality', 'Tier-1 Clean', 'Tier-1 RCTs', 'Tier-2 Preprint/Proto', 'Tier-3 Quarantined (G24)'];
        const rows = mods.map(([n, v]) => [n, v.tier1_clean, v.tier1_rcts, v.tier2_preprint_proto, v.tier3_quarantined]);
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-unified-ssiar-10modality-ecosystem.csv', headers, rows });
      } else if (view === 'domains') {
        const doms = Object.entries(meta.domain_evidence_matrix).filter(([, v]) => v.pubmed_clean_total > 0).sort((a, b) => b[1].pubmed_clean_total - a[1].pubmed_clean_total);
        const pL2 = 250, pR2 = 80;
        const sx = v => pL2 + (v / 88) * (W - pL2 - pR2);
        const rowH = (H - pT - pB) / doms.length;
        let s = '';
        [0, 20, 40, 60, 80].forEach(v => {
          s += `<line x1="${sx(v).toFixed(1)}" y1="${pT}" x2="${sx(v).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(v).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${v}</text>`;
        });
        doms.forEach(([name, v], i) => {
          const ym = pT + (i + 0.5) * rowH, bh = Math.min(18, rowH * 0.65);
          const tip = `${name}\nClean PubMed papers: ${v.pubmed_clean_total}\nClean RCTs: ${v.pubmed_rcts} (Active-ctrl: ${v.active_control_rcts}, Independent: ${v.independent_external_rcts})\nMedian RCT N = ${v.median_rct_N} · Citations = ${v.total_citations.toLocaleString()}`;
          s += `<g data-tip-title="${esc(name)}" data-tip="${esc(tip)}">`;
          s += `<text x="${pL2 - 10}" y="${(ym + 4).toFixed(1)}" text-anchor="end" font-size="11.5" font-weight="700" fill="${COL.navyMid}">${esc(name)}</text>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${(sx(v.pubmed_clean_total) - pL2).toFixed(1)}" height="${bh}" fill="#c3d7ee" rx="2"/>`;
          s += `<rect x="${pL2}" y="${(ym - bh / 2).toFixed(1)}" width="${(sx(v.pubmed_rcts) - pL2).toFixed(1)}" height="${bh}" fill="${COL.navy}" rx="2"/>`;
          s += `<text x="${(sx(v.pubmed_clean_total) + 6).toFixed(1)}" y="${(ym + 4).toFixed(1)}" font-size="10.5" font-family="JetBrains Mono,monospace" fill="${COL.navy}">${v.pubmed_clean_total} (${v.pubmed_rcts} RCT)</text>`;
          s += `</g>`;
        });
        s += `<text x="${(pL2 + W - pR2) / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">Clean PubMed SKY Publications (dark bar = Clean RCTs; light bar = Total Papers)</text>`;
        svg.innerHTML = s;

        const headers = ['Clinical Domain', 'Clean Papers', 'Clean RCTs', 'Active Ctrl', 'Independent RCTs', 'Median RCT N', 'OpenAlex Citations'];
        const rows = doms.map(([n, v]) => [n, v.pubmed_clean_total, v.pubmed_rcts, v.active_control_rcts, v.independent_external_rcts, v.median_rct_N, v.total_citations]);
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-clinical-domains.csv', headers, rows });
      } else {
        const curN = +slN.value, curD = +slD.value, drop = +slDrop.value;
        document.getElementById('out-n').textContent = `${curN}${curN === 57 ? ' (Historical Median)' : ''}`;
        document.getElementById('out-d').textContent = curD.toFixed(2);
        document.getElementById('out-drop').textContent = `${drop}%`;

        const curP = calcPower(curN, curD, drop);
        const sx = n => pL + ((n - 20) / 400) * (W - pL - pR);
        const sy = p => pT + ((100 - p) / 100) * (H - pT - pB);
        const pts = [];
        for (let n = 20; n <= 420; n += 6) pts.push(`${sx(n).toFixed(1)},${sy(calcPower(n, curD, drop)).toFixed(1)}`);
        const p57 = calcPower(57, curD, drop);
        const p283 = calcPower(283, curD, drop);

        let s = `<rect x="${pL}" y="${pT}" width="${W - pL - pR}" height="${(sy(80) - pT).toFixed(1)}" fill="#e6f4f2" opacity="0.6"/>`;
        [0, 20, 40, 60, 80, 100].forEach(p => {
          s += `<line x1="${pL}" y1="${sy(p).toFixed(1)}" x2="${W - pR}" y2="${sy(p).toFixed(1)}" stroke="${p === 80 ? COL.teal : COL.grid}" ${p === 80 ? 'stroke-dasharray="5,4" stroke-width="1.4"' : ''}/>`;
          s += `<text x="${pL - 8}" y="${(sy(p) + 4).toFixed(1)}" text-anchor="end" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${p}%</text>`;
        });
        [50, 100, 150, 200, 250, 300, 350, 400].forEach(n => {
          s += `<line x1="${sx(n).toFixed(1)}" y1="${pT}" x2="${sx(n).toFixed(1)}" y2="${H - pB}" stroke="${COL.grid}"/>`;
          s += `<text x="${sx(n).toFixed(1)}" y="${H - pB + 16}" text-anchor="middle" font-size="11" fill="${COL.muted}" font-family="JetBrains Mono,monospace">${n}</text>`;
        });
        s += `<text x="${pL + 8}" y="${(sy(80) - 6).toFixed(1)}" font-size="10.5" font-weight="700" fill="${COL.teal}">80% Gold-Standard Clinical Power Floor</text>`;
        s += `<polyline fill="none" stroke="${COL.navy}" stroke-width="2.8" points="${pts.join(' ')}"/>`;
        s += `<circle cx="${sx(57).toFixed(1)}" cy="${sy(p57).toFixed(1)}" r="5.5" fill="${COL.crimson}" stroke="#fff" stroke-width="2" data-tip-title="Historical SKY Median RCT (N=57)" data-tip="Power at d=${curD.toFixed(2)} (${drop}% drop): ${p57.toFixed(1)}%"/>`;
        s += `<circle cx="${sx(283).toFixed(1)}" cy="${sy(p283).toFixed(1)}" r="5.5" fill="${COL.teal}" stroke="#fff" stroke-width="2" data-tip-title="Powered Trial 1 Benchmark (N=283)" data-tip="Power at d=${curD.toFixed(2)} (${drop}% drop): ${p283.toFixed(1)}%"/>`;
        s += `<circle cx="${sx(curN).toFixed(1)}" cy="${sy(curP).toFixed(1)}" r="7" fill="${curP >= 80 ? COL.cobalt : COL.amber}" stroke="#fff" stroke-width="2.2" data-tip-title="Selected Trial N=${curN}" data-tip="Two-arm power at d=${curD.toFixed(2)}, ${drop}% attrition: ${curP.toFixed(1)}%"/>`;
        s += `<text x="${Math.min(W - 150, sx(curN) + 12).toFixed(1)}" y="${Math.max(pT + 14, sy(curP) - 10).toFixed(1)}" font-size="11.5" font-weight="700" font-family="JetBrains Mono,monospace" fill="${curP >= 80 ? COL.cobalt : COL.crimson}">N=${curN} → ${curP.toFixed(1)}% power</text>`;
        s += `<text x="${(pL + W - pR) / 2}" y="${H - 8}" text-anchor="middle" font-size="11.5" fill="${COL.navyMid}">Total Enrolled Sample Size N (2-Arm Parallel RCT, α = 0.05)</text>`;
        svg.innerHTML = s;

        const gridN = [40, 57, 104, 150, 240, 283, 353];
        const headers = ['Total Enrolled N', 'Completers/Arm', `Power at d=${curD.toFixed(2)} (%)`, 'Benchmark'];
        const rows = gridN.map(n => [n, ((n * (1 - drop / 100)) / 2).toFixed(1), calcPower(n, curD, drop).toFixed(1), n === 57 ? 'Historical SKY Median' : (n === 104 ? 'Trial 2 IFN Composite' : (n === 283 ? 'Trial 1 Stratified' : ''))]);
        SKY.setTable('tbl-meta', headers, rows);
        SKY.csvBuilders.meta = () => ({ filename: 'sky-trial-power-curve.csv', headers, rows });
      }
      SKY.bindTooltips(svg);
    }

    document.querySelectorAll('[data-meta-view]').forEach(btn => {
      btn.addEventListener('click', () => {
        view = btn.dataset.metaView;
        document.querySelectorAll('[data-meta-view]').forEach(b => b.classList.toggle('active', b === btn));
        render();
      });
    });
    [slN, slD, slDrop].forEach(el => el.addEventListener('input', render));
    render();
  }

  Promise.allSettled([
    initBloodExplorer(),
    initBiophysicsExplorer(),
    initEEGExplorer(),
    initPharmaExplorer(),
    initMetaExplorer(),
  ]).then(results => {
    results.forEach((res, i) => {
      if (res.status === 'rejected') {
        console.error(`SKY Explorer #${i + 1} failed to hydrate:`, res.reason);
      }
    });
  });
})();
