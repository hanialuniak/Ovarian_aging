#!/usr/bin/env python3
"""
test_all_pilots.py - self-contained tests for the code in the three step-by-step guides:

  Guide 1  first-pilot-experiments-step-by-step-guide.pdf      (GTEx Pilots 1, 2 and 4)
  Guide 2  next-tests-confirm-replicate-expand-guide.pdf       (Parts A, B, C, D)
  Guide 3  single-cell-atlas-replication-guide.pdf             (Steps 1 to 5)

Each guide cell is stored below exactly as printed in the guides. The script builds small mock
datasets in the same file formats as GTEx and GEO, runs the cells in order in a temporary folder,
and checks that they run without errors AND recover the signals deliberately built into the mock
data (for example, a gene that falls with age, or a false positive that a donor-level test should
reject). Nothing is downloaded: every web request is answered with a mock file.

How to run
  In Colab:   upload this file, then run   !python test_all_pilots.py --quick
  Locally:    python test_all_pilots.py --quick
  Options:    --quick    fewer random repeats in the slow cells (about 2 to 5 minutes in total)
              --verbose  show everything the cells print
              --scanpy   also run the single-cell clustering cells (Guide 3, Cells 7 to 10);
                         needs scanpy, igraph and leidenalg installed. These cells could not be run
                         where this file was written, so this is the first real test of them.
  Needs: numpy, pandas, scipy, scikit-learn, matplotlib (all preinstalled in Colab).

Not covered: the gseapy pathway cell (needs the internet), the R cell for the Jin .rds file
(needs R), and the Colab-only download-results cells.
"""
import argparse, contextlib, gzip, io, os, shutil, sys, tarfile, tempfile, time, traceback
import urllib.request
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.show = lambda *a, **k: plt.close("all")

CELLS = {'guide1': {'DL_EXPR': 'URL_TPM = BASE + '
                       '"bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"\n'
                       'urllib.request.urlretrieve(URL_TPM, "data/gene_tpm.gct.gz")\n'
                       'print("Downloaded the expression file")',
            'DL_META': 'import urllib.request\n'
                       '\n'
                       'BASE = "https://storage.googleapis.com/adult-gtex/"\n'
                       'URL_SAMPLES = BASE + '
                       '"annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"\n'
                       'URL_SUBJECTS = BASE + '
                       '"annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt"\n'
                       '\n'
                       'urllib.request.urlretrieve(URL_SAMPLES, "data/samples.txt")\n'
                       'urllib.request.urlretrieve(URL_SUBJECTS, "data/subjects.txt")\n'
                       'print("Downloaded the two metadata files")',
            'ISCH': 'isch = ovary.drop_duplicates("SAMPID").set_index("SAMPID").loc[z.columns, "SMTSISCH"]\n'
                    'print("Score vs ischemic time: rho =", round(spearmanr(isch, score, '
                    'nan_policy="omit")[0], 3))\n'
                    'print("Age vs ischemic time:   rho =", round(spearmanr(isch, age, '
                    'nan_policy="omit")[0], 3))',
            'LOAD': 'GCT = "data/gene_tpm.gct.gz"\n'
                    'wanted = set(ovary["SAMPID"])\n'
                    'header = pd.read_csv(GCT, sep="\\t", skiprows=2, nrows=0)\n'
                    'keep = ["Description"] + [c for c in header.columns if c in wanted]\n'
                    'expr = pd.read_csv(GCT, sep="\\t", skiprows=2, usecols=keep)\n'
                    'expr = expr.groupby("Description").mean()             # one row per gene symbol\n'
                    'print(expr.shape[0], "genes x", expr.shape[1], "ovary samples")',
            'MODULE': 'MODULE = [\n'
                      '    "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX3", "GPX4", "G6PD", "PGD",\n'
                      '    "TXN", "TXN2", "TXNIP", "TXNRD1", "TXNRD2",\n'
                      '    "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6", "SRXN1",\n'
                      '    "SOD1", "SOD2", "SOD3",\n'
                      '    "NFE2L2", "NQO1", "HMOX1", "PARK7", "GSTP1", "GSTO1",\n'
                      ']\n'
                      'print(len(MODULE), "genes in the pre-specified module")',
            'P1': 'samples = pd.read_csv("data/samples.txt", sep="\\t", low_memory=False)\n'
                  'subjects = pd.read_csv("data/subjects.txt", sep="\\t")\n'
                  '\n'
                  'ovary = samples[samples["SMTSD"] == "Ovary"].copy()\n'
                  'ovary = ovary[ovary["SMAFRZE"] == "RNASEQ"]          # keep samples with RNA-seq data\n'
                  'ovary["SUBJID"] = ovary["SAMPID"].str.split("-").str[:2].str.join("-")\n'
                  'ovary = ovary.merge(subjects[["SUBJID", "AGE", "SEX"]], on="SUBJID", how="left")\n'
                  '\n'
                  'print(len(ovary), "ovary RNA-seq samples from", ovary["SUBJID"].nunique(), "donors")\n'
                  'counts = ovary["AGE"].value_counts().sort_index()\n'
                  'print(counts)\n'
                  '\n'
                  'counts.plot(kind="bar", color="#3f6aa0")\n'
                  'plt.xlabel("Age bracket (years)")\n'
                  'plt.ylabel("Number of donors")\n'
                  'plt.title("GTEx ovary RNA-seq samples by age bracket")\n'
                  'plt.tight_layout()\n'
                  'plt.savefig("results/fig1_ovary_age_brackets.png", dpi=200)\n'
                  'plt.show()\n'
                  'ovary.to_csv("results/ovary_samples_table.csv", index=False)',
            'PERM': 'from math import comb\n'
                    'n_labelings = comb(8, 4)\n'
                    'print("Distinct 4-versus-4 labelings of 8 donors:", n_labelings)\n'
                    'print("Smallest one-sided p-value:", round(1 / n_labelings, 4))\n'
                    'print("Smallest two-sided p-value:", round(2 / n_labelings, 4))',
            'RANDOM': 'mean_expr = expr.loc[expressed].mean(axis=1)\n'
                      'decile = pd.qcut(mean_expr.rank(method="first"), 10, labels=False)\n'
                      'pool = {d: [g for g in decile.index[decile == d] if g not in in_module] for d in '
                      'range(10)}\n'
                      '\n'
                      'rng = np.random.default_rng(42)\n'
                      'rho_random = []\n'
                      'for i in range(1000):\n'
                      '    picks = [rng.choice(pool[decile[g]]) for g in in_module]\n'
                      '    r = spearmanr(age, z.loc[picks].mean(axis=0))[0]\n'
                      '    rho_random.append(r)\n'
                      'rho_random = np.array(rho_random)\n'
                      '\n'
                      'p_emp = (1 + np.sum(np.abs(rho_random) >= abs(rho))) / (1 + len(rho_random))\n'
                      'print("Empirical p versus 1000 expression-matched random modules:", round(p_emp, 4))\n'
                      '\n'
                      'plt.hist(rho_random, bins=40, color="#9fb3cc")\n'
                      'plt.axvline(rho, color="red", label="Redox module")\n'
                      'plt.xlabel("Spearman rho with age bracket")\n'
                      'plt.ylabel("Number of random modules")\n'
                      'plt.legend()\n'
                      'plt.tight_layout()\n'
                      'plt.savefig("results/fig2_redox_vs_random.png", dpi=200)\n'
                      'plt.show()',
            'SCORE': 'expressed = expr.index[expr.mean(axis=1) > 1]         # genes with mean TPM above 1\n'
                     'logx = np.log2(expr.loc[expressed] + 1)\n'
                     'z = logx.sub(logx.mean(axis=1), axis=0).div(logx.std(axis=1), axis=0)\n'
                     '\n'
                     'in_module = [g for g in MODULE if g in z.index]\n'
                     'missing = [g for g in MODULE if g not in z.index]\n'
                     'print("Module genes used:", len(in_module))\n'
                     'print("Module genes missing or low-expressed:", missing)\n'
                     '\n'
                     'order = {"20-29": 1, "30-39": 2, "40-49": 3, "50-59": 4, "60-69": 5, "70-79": 6}\n'
                     'age = ovary.drop_duplicates("SAMPID").set_index("SAMPID").loc[z.columns, '
                     '"AGE"].map(order)\n'
                     '\n'
                     'score = z.loc[in_module].mean(axis=0)\n'
                     'rho, p = spearmanr(age, score)\n'
                     'print("Redox module vs age bracket: rho =", round(rho, 3), " p =", round(p, 4))',
            'SETUP': 'import os\n'
                     'import numpy as np\n'
                     'import pandas as pd\n'
                     'import matplotlib.pyplot as plt\n'
                     'from scipy.stats import spearmanr\n'
                     '\n'
                     'os.makedirs("data", exist_ok=True)\n'
                     'os.makedirs("results", exist_ok=True)\n'
                     'print("Setup finished")'},
 'guide2': {'A1': 'rows = []\n'
                  'for g in in_module:\n'
                  '    r, p = spearmanr(age, z.loc[g])\n'
                  '    rows.append((g, r, p))\n'
                  'a1 = pd.DataFrame(rows, columns=["gene", "rho", "p"])\n'
                  'a1["FDR"] = bh_fdr(a1["p"])\n'
                  'a1 = a1.sort_values("p")\n'
                  'print(sum(a1["FDR"] < 0.05), "of", len(a1), "genes pass 5% FDR")\n'
                  'display(a1.round(4))\n'
                  'a1.to_csv("results/A1_genes_FDR.csv", index=False)',
            'A2': 'rows = []\n'
                  'for g in in_module + ["MODULE_SCORE"]:\n'
                  '    y = score if g == "MODULE_SCORE" else z.loc[g]\n'
                  '    b0, p0, n0 = age_effect(y)\n'
                  '    b1, p1, n1 = age_effect(y, COV)\n'
                  '    rows.append((g, b0, p0, b1, p1, n1))\n'
                  'a2 = pd.DataFrame(rows, columns=["gene", "slope_unadj", "p_unadj", "slope_adj", "p_adj", '
                  '"n"])\n'
                  'genes_only = a2["gene"] != "MODULE_SCORE"\n'
                  'a2.loc[genes_only, "FDR_adj"] = bh_fdr(a2.loc[genes_only, "p_adj"])\n'
                  'a2["same_direction"] = np.sign(a2["slope_unadj"]) == np.sign(a2["slope_adj"])\n'
                  'print("Slope = change in z-score per age bracket (about one decade)")\n'
                  'display(a2.sort_values("p_adj").round(4))\n'
                  'a2.to_csv("results/A2_adjusted_models.csv", index=False)',
            'A3': 'rng = np.random.default_rng(1)\n'
                  'age_vals = age.values\n'
                  'not_70s = (age != 6).values\n'
                  'perm_ages = np.array([rng.permutation(age_vals) for _ in range(2000)])\n'
                  '\n'
                  'def rank_rows(m):\n'
                  '    return np.apply_along_axis(stats.rankdata, 1, np.atleast_2d(m))\n'
                  '\n'
                  'rows = []\n'
                  'for g in list(LOCKED) + ["MODULE_SCORE"]:\n'
                  '    if g != "MODULE_SCORE" and g not in z.index:\n'
                  '        continue\n'
                  '    y = (score if g == "MODULE_SCORE" else z.loc[g]).values\n'
                  '    full = spearmanr(age_vals, y)[0]\n'
                  '    no70 = spearmanr(age_vals[not_70s], y[not_70s])[0]\n'
                  '    lobo = [spearmanr(age_vals[age_vals != b], y[age_vals != b])[0] for b in range(1, '
                  '7)]\n'
                  '    ry = stats.rankdata(y)\n'
                  '    perm = np.array([np.corrcoef(stats.rankdata(a), ry)[0, 1] for a in perm_ages])\n'
                  '    p_perm = (1 + np.sum(np.abs(perm) >= abs(full))) / (1 + len(perm))\n'
                  '    rows.append((g, full, no70, min(lobo), max(lobo), p_perm))\n'
                  '\n'
                  'a3 = pd.DataFrame(rows, columns=["gene", "rho_all", "rho_without_70s",\n'
                  '                                 "rho_min_drop_one_bracket", "rho_max_drop_one_bracket", '
                  '"p_permutation"])\n'
                  'a3["stable_sign"] = np.sign(a3["rho_min_drop_one_bracket"]) == '
                  'np.sign(a3["rho_max_drop_one_bracket"])\n'
                  'display(a3.round(4))\n'
                  'a3.to_csv("results/A3_robustness.csv", index=False)',
            'B1': 'MARKERS = {\n'
                  '    "stroma":        ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA"],\n'
                  '    "granulosa":     ["FSHR", "CYP19A1", "AMH", "INHA"],\n'
                  '    "theca":         ["CYP17A1", "STAR", "CYP11A1", "LHCGR"],\n'
                  '    "endothelial":   ["PECAM1", "VWF", "CDH5"],\n'
                  '    "immune":        ["PTPRC", "CD68", "CD3E"],\n'
                  '    "smooth_muscle": ["ACTA2", "MYH11", "DES"],\n'
                  '}\n'
                  'log_all = np.log2(expr + 1)\n'
                  'proxies = pd.DataFrame(index=ovary.index)\n'
                  'for name, genes in MARKERS.items():\n'
                  '    present = [g for g in genes if g in log_all.index and log_all.loc[g].std() > 0]\n'
                  '    if len(present) < 2:\n'
                  '        print(f"{name:14s} skipped - fewer than 2 marker genes found")\n'
                  '        continue\n'
                  '    m = log_all.loc[present]\n'
                  '    zz = m.sub(m.mean(axis=1), axis=0).div(m.std(axis=1), axis=0)\n'
                  '    proxies[name] = zz.mean(axis=0)\n'
                  '    print(f"{name:14s} genes used: {present}   rho with age = {spearmanr(age, '
                  'proxies[name])[0]:.3f}")\n'
                  '\n'
                  'COV_COMP = pd.concat([COV, proxies], axis=1)\n'
                  'rows = []\n'
                  'for g in in_module + ["MODULE_SCORE"]:\n'
                  '    y = score if g == "MODULE_SCORE" else z.loc[g]\n'
                  '    b1, p1, _ = age_effect(y, COV)\n'
                  '    b2, p2, _ = age_effect(y, COV_COMP)\n'
                  '    shrink = 1 - b2 / b1 if b1 != 0 else np.nan\n'
                  '    rows.append((g, b1, p1, b2, p2, shrink))\n'
                  'b1t = pd.DataFrame(rows, columns=["gene", "slope_adj", "p_adj", '
                  '"slope_adj_plus_composition",\n'
                  '                                  "p_adj_plus_composition", '
                  '"fraction_of_slope_removed"])\n'
                  'display(b1t.sort_values("p_adj").round(3))\n'
                  'b1t.to_csv("results/B1_composition_adjusted.csv", index=False)\n'
                  'proxies.to_csv("results/B1_composition_proxies.csv")',
            'B3': 'TISSUES = ["Uterus", "Vagina", "Breast - Mammary Tissue", "Adipose - Subcutaneous",\n'
                  '           "Skin - Sun Exposed (Lower leg)", "Whole Blood"]\n'
                  'other = samples[samples["SMTSD"].isin(TISSUES) & (samples["SMAFRZE"] == "RNASEQ") & '
                  '(samples["SEX"] == 2)]\n'
                  'other = other.drop_duplicates("SAMPID").set_index("SAMPID")\n'
                  'print(other["SMTSD"].value_counts())\n'
                  '\n'
                  'keep2 = ["Description"] + [c for c in header.columns if c in other.index]\n'
                  'parts = []\n'
                  'for chunk in pd.read_csv(GCT, sep="\\t", skiprows=2, usecols=keep2, chunksize=5000):\n'
                  '    parts.append(chunk[chunk["Description"].isin(MODULE)])\n'
                  'mod_expr = np.log2(pd.concat(parts).groupby("Description").mean() + 1)\n'
                  '\n'
                  'table = pd.DataFrame({"Ovary": [spearmanr(age, z.loc[g])[0] for g in LOCKED]}, '
                  'index=list(LOCKED))\n'
                  'for t in TISSUES:\n'
                  '    ids = other.index[other["SMTSD"] == t].intersection(mod_expr.columns)\n'
                  '    if len(ids) < 20:\n'
                  '        print("Skipping", t, "- fewer than 20 female samples")\n'
                  '        continue\n'
                  '    a = other.loc[ids, "AGE"].map(ORDER)\n'
                  '    table[t] = [spearmanr(a, mod_expr.loc[g, ids])[0] if g in mod_expr.index else np.nan '
                  'for g in LOCKED]\n'
                  '\n'
                  'concord = {t: int((np.sign(table[t]) == pd.Series(LOCKED)).sum()) for t in '
                  'table.columns}\n'
                  'print("Genes moving in the locked direction (of", len(LOCKED), "):", concord)\n'
                  '\n'
                  'plt.figure(figsize=(8, 6))\n'
                  'plt.imshow(table.values, cmap="RdBu_r", vmin=-0.4, vmax=0.4, aspect="auto")\n'
                  'plt.colorbar(label="Spearman rho with age bracket")\n'
                  'plt.xticks(range(table.shape[1]), table.columns, rotation=45, ha="right")\n'
                  'plt.yticks(range(table.shape[0]), table.index)\n'
                  'plt.title("Age trend of the 15 locked genes across female GTEx tissues")\n'
                  'plt.tight_layout()\n'
                  'plt.savefig("results/B3_tissue_specificity.png", dpi=200)\n'
                  'plt.show()\n'
                  'table.to_csv("results/B3_tissue_specificity.csv")',
            'C_TEMPLATE': '%pip install -q scanpy\n'
                          'import scanpy as sc\n'
                          '\n'
                          'adata = sc.read_h5ad("data/atlas.h5ad")       # replace with your file name\n'
                          'CELL_TYPE = "cell_type"                         # replace after checking '
                          'adata.obs.columns\n'
                          'DONOR = "donor"                                 # replace\n'
                          'AGE_GROUP = "age_group"                         # replace; for example "young" / '
                          '"old"\n'
                          'YOUNG, OLD = "young", "old"                     # replace with the real labels\n'
                          '\n'
                          'sc.pp.normalize_total(adata, target_sum=1e4)\n'
                          'sc.pp.log1p(adata)\n'
                          '\n'
                          'genes = [g for g in LOCKED if g in adata.var_names]\n'
                          'df = sc.get.obs_df(adata, keys=genes + [CELL_TYPE, DONOR, AGE_GROUP])\n'
                          'pseudo = df.groupby([CELL_TYPE, DONOR, AGE_GROUP], '
                          'observed=True)[genes].mean().reset_index()\n'
                          '\n'
                          'rows = []\n'
                          'for ct, sub in pseudo.groupby(CELL_TYPE):\n'
                          '    young = sub[sub[AGE_GROUP] == YOUNG]\n'
                          '    old = sub[sub[AGE_GROUP] == OLD]\n'
                          '    if len(young) < 2 or len(old) < 2:\n'
                          '        continue\n'
                          '    for g in genes:\n'
                          '        diff = old[g].mean() - young[g].mean()\n'
                          '        rows.append((ct, g, diff, np.sign(diff) == LOCKED[g]))\n'
                          'rep = pd.DataFrame(rows, columns=["cell_type", "gene", "old_minus_young", '
                          '"matches_prediction"])\n'
                          'summary = rep.groupby("cell_type")["matches_prediction"].agg(["sum", "count"])\n'
                          'summary["binomial_p"] = [stats.binomtest(int(k), int(n), 0.5, '
                          'alternative="greater").pvalue\n'
                          '                         for k, n in zip(summary["sum"], summary["count"])]\n'
                          'display(summary)\n'
                          'rep.to_csv("results/C_atlas_replication.csv", index=False)',
            'D1': 'LABELS = {1: "20s", 2: "30s", 3: "40s", 4: "50s", 5: "60s", 6: "70s"}\n'
                  'use = age < 6                                  # 70s have only 4 donors\n'
                  'down_score = z.loc[[g for g in DOWN if g in z.index]].mean(axis=0)\n'
                  'up_score = z.loc[[g for g in UP if g in z.index]].mean(axis=0)\n'
                  '\n'
                  'fig, ax = plt.subplots(figsize=(7, 4))\n'
                  'for name, s, col in [("Pre-specified module", score, "black"),\n'
                  '                     ("Falling genes (exploratory)", down_score, "#2b6cb0"),\n'
                  '                     ("Rising genes (exploratory)", up_score, "#c05621")]:\n'
                  '    g = s[use].groupby(age[use])\n'
                  '    m, se = g.mean(), g.sem()\n'
                  '    ax.errorbar([LABELS[i] for i in m.index], m, yerr=1.96 * se, label=name, color=col, '
                  'marker="o", capsize=3)\n'
                  'ax.axhline(0, color="grey", lw=0.5)\n'
                  'ax.set_xlabel("Age bracket")\n'
                  'ax.set_ylabel("Mean z-score (95% CI)")\n'
                  'ax.legend()\n'
                  'plt.tight_layout()\n'
                  'plt.savefig("results/D1_by_bracket.png", dpi=200)\n'
                  'plt.show()\n'
                  '\n'
                  'rows = []\n'
                  'for name, s in [("module", score), ("falling", down_score), ("rising", up_score)]:\n'
                  '    for a, b in [(1, 2), (2, 3), (3, 4), (4, 5)]:\n'
                  '        p = stats.mannwhitneyu(s[age == a], s[age == b]).pvalue\n'
                  '        rows.append((name, LABELS[a] + " vs " + LABELS[b], s[age == b].mean() - s[age == '
                  'a].mean(), p))\n'
                  'd1 = pd.DataFrame(rows, columns=["score", "comparison", "difference_in_mean", "p"])\n'
                  'd1["FDR"] = bh_fdr(d1["p"])\n'
                  'display(d1.round(4))\n'
                  'd1.to_csv("results/D1_adjacent_brackets.csv", index=False)',
            'D2A': 'ra = stats.rankdata(age.values)\n'
                   'ra = (ra - ra.mean()) / ra.std()\n'
                   'rz = np.apply_along_axis(stats.rankdata, 1, logx.values)\n'
                   'rz = (rz - rz.mean(axis=1, keepdims=True)) / rz.std(axis=1, keepdims=True)\n'
                   'rho_all = pd.Series(rz @ ra / len(ra), index=logx.index)\n'
                   'n = len(ra)\n'
                   't = rho_all * np.sqrt((n - 2) / (1 - rho_all ** 2))\n'
                   'p_all = pd.Series(2 * stats.t.sf(np.abs(t), n - 2), index=logx.index)\n'
                   'fdr_all = pd.Series(bh_fdr(p_all), index=logx.index)\n'
                   '\n'
                   'print(len(rho_all), "expressed genes ranked")\n'
                   'print("Genes passing 5% FDR for an age trend:", int((fdr_all < 0.05).sum()))\n'
                   'pct = (rho_all.abs().rank(pct=True) * '
                   '100).loc[in_module].round(1).sort_values(ascending=False)\n'
                   'print("Percentile of each module gene\'s |rho| among all genes:")\n'
                   'display(pct.to_frame("percentile"))\n'
                   'rho_all.sort_values().to_csv("results/D2_all_genes_rho.csv", header=["rho"])',
            'D2B': '%pip install -q gseapy\n'
                   'import gseapy as gp\n'
                   '\n'
                   'rnk = rho_all.sort_values(ascending=False)\n'
                   'pre = gp.prerank(rnk=rnk, gene_sets="MSigDB_Hallmark_2020",\n'
                   '                 permutation_num=1000, min_size=15, max_size=500,\n'
                   '                 seed=42, outdir=None, threads=2)\n'
                   'res = pre.res2d.sort_values("NES")\n'
                   'display(res.head(10))\n'
                   'display(res.tail(10))\n'
                   'res.to_csv("results/D2_prerank_hallmarks.csv", index=False)',
            'D3': 'from sklearn.pipeline import make_pipeline\n'
                  'from sklearn.preprocessing import StandardScaler\n'
                  'from sklearn.linear_model import ElasticNetCV\n'
                  'from sklearn.model_selection import RepeatedKFold, KFold\n'
                  'import warnings\n'
                  'warnings.filterwarnings("ignore")             # hides harmless convergence and '
                  'constant-input messages\n'
                  '\n'
                  'y = age.values.astype(float)\n'
                  'cv_outer = RepeatedKFold(n_splits=5, n_repeats=3, random_state=0)\n'
                  '\n'
                  'def cv_score(X):\n'
                  '    """Cross-validated Spearman rho between predicted and true age bracket."""\n'
                  '    rhos = []\n'
                  '    for train, test in cv_outer.split(X):\n'
                  '        inner = KFold(5, shuffle=True, random_state=0)\n'
                  '        enet = ElasticNetCV(l1_ratio=0.5, alphas=np.logspace(-3, 1, 30), cv=inner, '
                  'max_iter=5000)\n'
                  '        model = make_pipeline(StandardScaler(), enet)\n'
                  '        model.fit(X[train], y[train])\n'
                  '        pred = model.predict(X[test])\n'
                  '        # a model that predicts the same value for everyone carries no information: score '
                  'it 0\n'
                  '        r = spearmanr(pred, y[test])[0] if np.ptp(pred) > 1e-9 else np.nan\n'
                  '        rhos.append(0.0 if np.isnan(r) else r)\n'
                  '    return np.mean(rhos)\n'
                  '\n'
                  'feat_cov = np.column_stack([ovary["SMTSISCH"].fillna(ovary["SMTSISCH"].median()),\n'
                  '                            ovary["SMRIN"].fillna(ovary["SMRIN"].median())])\n'
                  'feat_redox = logx.loc[in_module].T.values\n'
                  'top_var = logx.var(axis=1).sort_values(ascending=False).index[:2000]\n'
                  'feat_all = logx.loc[top_var].T.values\n'
                  '\n'
                  'results = {"Covariates only": cv_score(feat_cov),\n'
                  '           "Redox module (30 genes)": cv_score(feat_redox),\n'
                  '           "Top 2000 variable genes": cv_score(feat_all)}\n'
                  '\n'
                  'mean_expr = logx.mean(axis=1)\n'
                  'decile = pd.qcut(mean_expr.rank(method="first"), 10, labels=False)\n'
                  'pool = {d: [g for g in decile.index[decile == d] if g not in in_module] for d in '
                  'range(10)}\n'
                  'rng = np.random.default_rng(42)\n'
                  'random_scores = []\n'
                  'for i in range(50):\n'
                  '    picks = [rng.choice(pool[decile[g]]) for g in in_module]\n'
                  '    random_scores.append(cv_score(logx.loc[picks].T.values))\n'
                  'random_scores = np.array(random_scores)\n'
                  '\n'
                  'for k, v in results.items():\n'
                  '    print(f"{k:28s} cross-validated rho = {v:.3f}")\n'
                  'print(f"Random 30-gene sets (50 draws): median {np.median(random_scores):.3f}, "\n'
                  '      f"95th percentile {np.percentile(random_scores, 95):.3f}")\n'
                  'print("Share of random sets doing at least as well as redox:",\n'
                  "      round(np.mean(random_scores >= results['Redox module (30 genes)']), 3))\n"
                  '\n'
                  'plt.hist(random_scores, bins=15, color="#9fb3cc", label="Random 30-gene sets")\n'
                  'plt.axvline(results["Redox module (30 genes)"], color="red", label="Redox module")\n'
                  'plt.axvline(results["Covariates only"], color="grey", ls="--", label="Covariates only")\n'
                  'plt.axvline(results["Top 2000 variable genes"], color="black", ls=":", label="Top 2000 '
                  'genes")\n'
                  'plt.xlabel("Cross-validated Spearman rho (predicted vs true age bracket)")\n'
                  'plt.ylabel("Count")\n'
                  'plt.legend()\n'
                  'plt.tight_layout()\n'
                  'plt.savefig("results/D3_elastic_net_benchmark.png", dpi=200)\n'
                  'plt.show()',
            'DOWNLOAD': 'from google.colab import files\n'
                        'import glob\n'
                        'for f in glob.glob("results/*"):\n'
                        '    files.download(f)',
            'GET267': 'import tarfile\n'
                      '\n'
                      'GSE = "GSE267315"\n'
                      'tar_path = f"data/{GSE}_RAW.tar"\n'
                      'if os.path.exists(f"data/{GSE}.RAW.tar"):     # the name used in your earlier test '
                      'download\n'
                      '    tar_path = f"data/{GSE}.RAW.tar"\n'
                      'out_dir = f"data/{GSE}_snRNA"\n'
                      'os.makedirs(out_dir, exist_ok=True)\n'
                      '\n'
                      'if not os.listdir(out_dir) and not os.path.exists(tar_path):\n'
                      '    print("Downloading", GSE, "(about 3.5 GB, mostly spatial files; 5 to 20 '
                      'minutes)")\n'
                      '    url = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={GSE}&format=file"\n'
                      '    urllib.request.urlretrieve(url, tar_path)\n'
                      '\n'
                      'if os.path.exists(tar_path):\n'
                      '    with tarfile.open(tar_path, "r") as tar:\n'
                      '        wanted = [m for m in tar.getmembers() if "snRNA" in m.name]\n'
                      '        for m in wanted:\n'
                      '            tar.extract(m, out_dir)\n'
                      '    os.remove(tar_path)      # frees about 3.5 GB of Colab disk; delete this line to '
                      'keep it\n'
                      '    print("Removed the archive to save space")\n'
                      'print(len(os.listdir(out_dir)), "single-nucleus files ready (spatial .gef files '
                      'skipped)")',
            'HELPERS': 'def bh_fdr(p):\n'
                       '    """Benjamini-Hochberg false discovery rate for a list of p-values."""\n'
                       '    p = np.asarray(p, dtype=float)\n'
                       '    n = len(p)\n'
                       '    order = np.argsort(p)\n'
                       '    adj = p[order] * n / np.arange(1, n + 1)\n'
                       '    adj = np.minimum.accumulate(adj[::-1])[::-1]\n'
                       '    out = np.empty(n)\n'
                       '    out[order] = np.minimum(adj, 1)\n'
                       '    return out\n'
                       '\n'
                       'def age_effect(y, covars=None):\n'
                       '    """Linear model y ~ age (+ covariates). Returns the age slope, its p-value and '
                       'n."""\n'
                       '    parts = [y.rename("y"), age.rename("age")]\n'
                       '    if covars is not None:\n'
                       '        parts.append(covars)\n'
                       '    d = pd.concat(parts, axis=1).dropna()\n'
                       '    Xd = pd.get_dummies(d.drop(columns="y"), drop_first=True, dtype=float)\n'
                       '    Xd = Xd.loc[:, Xd.std() > 0]\n'
                       '    X = np.column_stack([np.ones(len(Xd)), Xd.values])\n'
                       '    beta, *_ = np.linalg.lstsq(X, d["y"].values, rcond=None)\n'
                       '    resid = d["y"].values - X @ beta\n'
                       '    dof = X.shape[0] - X.shape[1]\n'
                       '    se = np.sqrt(np.diag(resid @ resid / dof * np.linalg.pinv(X.T @ X)))\n'
                       '    i = list(Xd.columns).index("age") + 1\n'
                       '    p = 2 * stats.t.sf(abs(beta[i] / se[i]), dof)\n'
                       '    return beta[i], p, len(d)\n'
                       '\n'
                       'COV = pd.DataFrame({\n'
                       '    "ischemic_time": ovary["SMTSISCH"],\n'
                       '    "RIN": ovary["SMRIN"],\n'
                       '    "hardy": ovary["DTHHRDY"].map(lambda v: "missing" if pd.isna(v) else "hardy" + '
                       'str(int(v))),\n'
                       '}, index=ovary.index)\n'
                       'print(COV.describe(include="all").T[["count"]])',
            'LOCK': 'from datetime import date\n'
                    '\n'
                    'DOWN = ["TXNRD1", "TXNIP", "GCLM", "GSR", "NQO1", "SRXN1", "GPX3", "PGD", "PRDX2", '
                    '"GCLC"]\n'
                    'UP = ["PRDX6", "SOD1", "GSTO1", "PARK7", "PRDX5"]\n'
                    'LOCKED = {g: -1 for g in DOWN} | {g: +1 for g in UP}\n'
                    '\n'
                    'with open("results/locked_hypotheses.txt", "w") as f:\n'
                    '    f.write("Locked on " + str(date.today()) + "\\n")\n'
                    '    f.write("Predicted to fall with age: " + ", ".join(DOWN) + "\\n")\n'
                    '    f.write("Predicted to rise with age: " + ", ".join(UP) + "\\n")\n'
                    '    f.write("Source: GTEx ovary exploratory analysis. Not independent evidence.\\n")\n'
                    'print(open("results/locked_hypotheses.txt").read())',
            'PSEUDO': 'import glob, gzip, re\n'
                      'from scipy.io import mmread\n'
                      '\n'
                      'rows = []\n'
                      'for mtx in sorted(glob.glob(f"{out_dir}/*_matrix.mtx.gz")):\n'
                      '    prefix = mtx.replace("_matrix.mtx.gz", "")\n'
                      '    sample = os.path.basename(prefix)                       # e.g. '
                      'GSM8263820_snRNA_age32\n'
                      '    donor_age = int(re.search(r"age(\\d+)", sample).group(1))\n'
                      '    feats = pd.read_csv(prefix + "_features.tsv.gz", sep="\\t", header=None)\n'
                      '    with gzip.open(mtx, "rb") as f:\n'
                      '        counts = mmread(f).tocsr()                          # genes x nuclei\n'
                      '    gene_sums = np.asarray(counts.sum(axis=1)).ravel()\n'
                      '    s = pd.Series(gene_sums, index=feats[1].values).groupby(level=0).sum()\n'
                      '    s.name = sample\n'
                      '    rows.append(s)\n'
                      '    print(f"{sample}: {counts.shape[1]} nuclei, age {donor_age}")\n'
                      '    del counts\n'
                      '\n'
                      'pb = pd.concat(rows, axis=1).fillna(0)                      # genes x donors (summed '
                      'counts)\n'
                      'cpm = pb / pb.sum(axis=0) * 1e6\n'
                      'pb_log = np.log2(cpm + 1)\n'
                      'pb_age = pd.Series({c: int(re.search(r"age(\\d+)", c).group(1)) for c in '
                      'pb.columns})\n'
                      'pb_log.to_csv(f"results/{GSE}_pseudobulk_logCPM.csv")\n'
                      'print(pb_log.shape[0], "genes x", pb_log.shape[1], "donors; ages:", '
                      'sorted(pb_age.tolist()))',
            'REBUILD': 'import os, urllib.request\n'
                       'import numpy as np\n'
                       'import pandas as pd\n'
                       'import matplotlib.pyplot as plt\n'
                       'from scipy import stats\n'
                       'from scipy.stats import spearmanr\n'
                       '\n'
                       'os.makedirs("data", exist_ok=True)\n'
                       'os.makedirs("results", exist_ok=True)\n'
                       '\n'
                       'BASE = "https://storage.googleapis.com/adult-gtex/"\n'
                       'META = BASE + "annotations/v8/metadata-files/"\n'
                       'FILES = {\n'
                       '    "data/samples.txt": META + '
                       '"GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt",\n'
                       '    "data/subjects.txt": META + '
                       '"GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt",\n'
                       '    "data/gene_tpm.gct.gz": BASE + '
                       '"bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz",\n'
                       '}\n'
                       'for path, url in FILES.items():\n'
                       '    if not os.path.exists(path):\n'
                       '        print("Downloading", path, "- the expression file takes 5 to 30 minutes")\n'
                       '        urllib.request.urlretrieve(url, path)\n'
                       '\n'
                       'samples = pd.read_csv("data/samples.txt", sep="\\t", low_memory=False)\n'
                       'subjects = pd.read_csv("data/subjects.txt", sep="\\t")\n'
                       'samples["SUBJID"] = samples["SAMPID"].str.split("-").str[:2].str.join("-")\n'
                       'samples = samples.merge(subjects, on="SUBJID", how="left")\n'
                       '\n'
                       'ovary = samples[(samples["SMTSD"] == "Ovary") & (samples["SMAFRZE"] == "RNASEQ")]\n'
                       'ovary = ovary.drop_duplicates("SAMPID").set_index("SAMPID")\n'
                       '\n'
                       'GCT = "data/gene_tpm.gct.gz"\n'
                       'header = pd.read_csv(GCT, sep="\\t", skiprows=2, nrows=0)\n'
                       'keep = ["Description"] + [c for c in header.columns if c in ovary.index]\n'
                       'expr = pd.read_csv(GCT, sep="\\t", skiprows=2, '
                       'usecols=keep).groupby("Description").mean()\n'
                       'ovary = ovary.loc[expr.columns]\n'
                       '\n'
                       'expressed = expr.index[expr.mean(axis=1) > 1]\n'
                       'logx = np.log2(expr.loc[expressed] + 1)\n'
                       'z = logx.sub(logx.mean(axis=1), axis=0).div(logx.std(axis=1), axis=0)\n'
                       '\n'
                       'ORDER = {"20-29": 1, "30-39": 2, "40-49": 3, "50-59": 4, "60-69": 5, "70-79": 6}\n'
                       'age = ovary["AGE"].map(ORDER)\n'
                       '\n'
                       'MODULE = [\n'
                       '    "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX3", "GPX4", "G6PD", "PGD",\n'
                       '    "TXN", "TXN2", "TXNIP", "TXNRD1", "TXNRD2",\n'
                       '    "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6", "SRXN1",\n'
                       '    "SOD1", "SOD2", "SOD3",\n'
                       '    "NFE2L2", "NQO1", "HMOX1", "PARK7", "GSTP1", "GSTO1",\n'
                       ']\n'
                       'in_module = [g for g in MODULE if g in z.index]\n'
                       'score = z.loc[in_module].mean(axis=0)\n'
                       'print(expr.shape[1], "ovary samples;", len(in_module), "module genes")\n'
                       'print("Check: module vs age rho =", round(spearmanr(age, score)[0], 3), "(your first '
                       'run gave -0.124)")',
            'REP267': 'def direction_check(expr_log, ages, label):\n'
                      '    rows = []\n'
                      '    for g, predicted in LOCKED.items():\n'
                      '        if g not in expr_log.index or expr_log.loc[g].std() == 0:\n'
                      '            continue\n'
                      '        r = spearmanr(ages[expr_log.columns], expr_log.loc[g])[0]\n'
                      '        rows.append((g, predicted, r, np.sign(r) == predicted))\n'
                      '    t = pd.DataFrame(rows, columns=["gene", "predicted", "rho", "matches"])\n'
                      '    k, n = int(t["matches"].sum()), len(t)\n'
                      '    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue\n'
                      '    print(f"{label}: {k} of {n} genes in the locked direction (binomial p = '
                      '{p:.3f})")\n'
                      '    return t\n'
                      '\n'
                      'primary = direction_check(pb_log, pb_age, "All donors (pre-specified primary)")\n'
                      'adults = pb_age.index[pb_age >= 18]\n'
                      'sens = direction_check(pb_log[adults], pb_age, "Adults only (sensitivity)")\n'
                      'display(primary.round(3))\n'
                      'primary.to_csv(f"results/C2_{GSE}_direction_check.csv", index=False)'},
 'guide3': {'AVAIL': 'ACCESSIONS = ["GSE202601", "GSE267315", "GSE255690", "GSE130664", "GSE329417"]\n'
                     '\n'
                     'def geo_dir(gse, sub):\n'
                     '    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/{sub}/"\n'
                     '\n'
                     'def list_dir(url):\n'
                     '    html = urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "ignore")\n'
                     '    names = re.findall(r\'href="([^"/?][^"]*)"\', html)\n'
                     '    return [n for n in names if not n.startswith("http")]\n'
                     '\n'
                     'def file_size_mb(url):\n'
                     '    req = urllib.request.Request(url, method="HEAD")\n'
                     '    with urllib.request.urlopen(req, timeout=60) as r:\n'
                     '        return round(int(r.headers.get("Content-Length", 0)) / 1e6, 1)\n'
                     '\n'
                     'def sample_table(gse):\n'
                     '    """Read the series matrix: one row per sample, with title and characteristics."""\n'
                     '    tables = []\n'
                     '    for name in [n for n in list_dir(geo_dir(gse, "matrix")) if '
                     'n.endswith(".txt.gz")]:\n'
                     '        raw = urllib.request.urlopen(geo_dir(gse, "matrix") + name, '
                     'timeout=120).read()\n'
                     '        lines = gzip.decompress(raw).decode("utf-8", "ignore").splitlines()\n'
                     '        cols = {}\n'
                     '        for line in lines:\n'
                     '            if line.startswith("!series_matrix_table_begin"):\n'
                     '                break\n'
                     '            if line.startswith(("!Sample_title", "!Sample_geo_accession", '
                     '"!Sample_source_name_ch1",\n'
                     '                                "!Sample_characteristics_ch1", '
                     '"!Sample_library_strategy")):\n'
                     '                parts = [p.strip(\'"\') for p in line.split("\\t")]\n'
                     '                key = parts[0].replace("!Sample_", "")\n'
                     '                k, i = key, 2\n'
                     '                while k in cols:\n'
                     '                    k = f"{key}_{i}"; i += 1\n'
                     '                cols[k] = parts[1:]\n'
                     '        tables.append(pd.DataFrame(cols))\n'
                     '    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()\n'
                     '\n'
                     'summary = []\n'
                     'for gse in ACCESSIONS:\n'
                     '    print("=" * 70, "\\n", gse)\n'
                     '    try:\n'
                     '        files = list_dir(geo_dir(gse, "suppl"))\n'
                     '        for f in files:\n'
                     '            try:\n'
                     '                size = file_size_mb(geo_dir(gse, "suppl") + f)\n'
                     '            except Exception:\n'
                     '                size = "?"\n'
                     '            print(f"   {f}   ({size} MB)")\n'
                     '        samples = sample_table(gse)\n'
                     '        samples.to_csv(f"results/{gse}_samples.csv", index=False)\n'
                     '        print(f"   {len(samples)} samples; sample table saved to '
                     'results/{gse}_samples.csv")\n'
                     '        if len(samples):\n'
                     '            display(samples.head(20))\n'
                     '        formats = sorted({re.sub(r"\\.gz$", "", f).split(".")[-1] for f in files})\n'
                     '        summary.append((gse, len(files), ", ".join(formats), len(samples)))\n'
                     '    except Exception as e:\n'
                     '        print("   Could not read:", e)\n'
                     '        summary.append((gse, "error", str(e)[:60], ""))\n'
                     '\n'
                     'overview = pd.DataFrame(summary, columns=["accession", "n_files", "file_types", '
                     '"n_samples"])\n'
                     'display(overview)\n'
                     'overview.to_csv("results/atlas_availability.csv", index=False)',
            'CHECK': 'def direction_check(expr_log, ages, genes, label):\n'
                     '    rows = []\n'
                     '    for g, predicted in genes.items():\n'
                     '        if g not in expr_log.index or expr_log.loc[g].std() == 0:\n'
                     '            continue\n'
                     '        r = spearmanr(ages[expr_log.columns], expr_log.loc[g])[0]\n'
                     '        rows.append((g, predicted, r, np.sign(r) == predicted))\n'
                     '    t = pd.DataFrame(rows, columns=["gene", "predicted", "rho", "matches"])\n'
                     '    k, n = int(t["matches"].sum()), len(t)\n'
                     '    p = stats.binomtest(k, n, 0.5, alternative="greater").pvalue if n else np.nan\n'
                     '    print(f"{label}: {k} of {n} genes in the locked direction (binomial p = '
                     '{p:.3f})")\n'
                     '    return t\n'
                     '\n'
                     'ok = pb_age.dropna().index\n'
                     'primary = direction_check(pb_log[ok], pb_age, LOCKED, "All donors, 15 locked genes '
                     '(primary rule)")\n'
                     'adults = pb_age.index[pb_age >= 18]\n'
                     'sens = direction_check(pb_log[adults], pb_age, LOCKED, "Adults only (sensitivity)")\n'
                     'for g in list(PRIMARY) + list(SECONDARY):\n'
                     '    if g in primary["gene"].values:\n'
                     '        r = primary.set_index("gene").loc[g, "rho"]\n'
                     '        print(f"{g:7s} whole-tissue rho with age = {r:+.2f}  (predicted {\'fall\' if '
                     'LOCKED[g] < 0 else \'rise\'})")\n'
                     'display(primary.round(3))\n'
                     'primary.to_csv(f"results/{GSE}_wholetissue_direction_check.csv", index=False)',
            'CHOOSE': 'GSE = "GSE267315"          # change to the dataset you are working on\n'
                      'KEEP = "snRNA"             # only extract archive files whose names contain this '
                      'text\n'
                      '\n'
                      '# Ages: leave empty if the age is in the file names (as in GSE267315, e.g. '
                      '"_age32_").\n'
                      '# Otherwise fill in from results/<GSE>_samples.csv, using the GSM number as the key, '
                      'e.g.\n'
                      '# AGES = {"GSM1234567": 23, "GSM1234568": 52}\n'
                      'AGES = {}',
            'CLUSTER': 'adata.var["mt"] = adata.var_names.str.startswith("MT-")\n'
                       'sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, '
                       'log1p=False)\n'
                       'print(adata.obs.groupby("donor")[["n_genes_by_counts", "pct_counts_mt"]].median())\n'
                       '\n'
                       'adata = adata[(adata.obs["n_genes_by_counts"] >= 200) & (adata.obs["pct_counts_mt"] '
                       '< 5)].copy()\n'
                       'print(adata.n_obs, "nuclei after quality filtering")\n'
                       '\n'
                       'sc.pp.normalize_total(adata, target_sum=1e4)\n'
                       'adata.layers["norm"] = adata.X.copy()                       # used for the '
                       'replication test\n'
                       'sc.pp.log1p(adata)\n'
                       'sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="donor")\n'
                       'sc.tl.pca(adata, n_comps=30)\n'
                       'sc.pp.neighbors(adata)\n'
                       'sc.tl.leiden(adata, resolution=0.5, flavor="igraph", n_iterations=2, '
                       'directed=False)\n'
                       'sc.tl.umap(adata)\n'
                       'sc.pl.umap(adata, color=["leiden", "donor"], ncols=2)\n'
                       '\n'
                       'MARKERS = {\n'
                       '    "granulosa": ["AMH", "FSHR", "CYP19A1", "INHA", "GSTA1"],\n'
                       '    "theca": ["CYP17A1", "STAR", "LHCGR"],\n'
                       '    "stroma": ["DCN", "LUM", "PDGFRA", "TCF21", "ARX"],\n'
                       '    "endothelial": ["PECAM1", "VWF", "CDH5"],\n'
                       '    "perivascular": ["ACTA2", "MYH11", "RGS5"],\n'
                       '    "immune": ["PTPRC", "CD68", "CD3E"],\n'
                       '    "oocyte": ["FIGLA", "GDF9", "ZP3"],\n'
                       '}\n'
                       'markers = {k: [g for g in v if g in adata.var_names] for k, v in MARKERS.items()}\n'
                       'sc.pl.dotplot(adata, markers, groupby="leiden", standard_scale="var")',
            'CT_CONCORD': 'rows = []\n'
                          'for ct, sub in avg.groupby(level=0):\n'
                          '    sub = sub.droplevel(0)\n'
                          '    if len(sub) < 3:\n'
                          '        continue\n'
                          '    a = donor_age_s.loc[sub.index]\n'
                          '    k = n_g = 0\n'
                          '    for g, predicted in LOCKED.items():\n'
                          '        if g in sub.columns and sub[g].std() > 0:\n'
                          '            n_g += 1\n'
                          '            k += int(np.sign(spearmanr(a, sub[g])[0]) == predicted)\n'
                          '    p = stats.binomtest(k, n_g, 0.5, alternative="greater").pvalue if n_g else '
                          'np.nan\n'
                          '    rows.append((ct, len(sub), k, n_g, p))\n'
                          'conc = pd.DataFrame(rows, columns=["cell_type", "n_donors", "genes_matching", '
                          '"genes_tested", "binomial_p"])\n'
                          'conc["primary_cell_type"] = conc["cell_type"].isin(PRIMARY_CELL_TYPES)\n'
                          'display(conc.round(3))\n'
                          'conc.to_csv(f"results/{GSE}_within_celltype_concordance.csv", index=False)',
            'CT_PRIMARY': '# 1. How much does each cell type contribute, per donor?\n'
                          'frac = pd.crosstab(cells["donor"], cells["cell_type"], normalize="index")\n'
                          'donor_age_s = cells.groupby("donor")["age"].first()\n'
                          'print("Cell-type share per donor (rows = donors, sorted by age):")\n'
                          'display(frac.loc[donor_age_s.sort_values().index].round(3))\n'
                          '\n'
                          '# 2. Average expression per donor and cell type (only where there are enough '
                          'nuclei)\n'
                          'n = cells.groupby(["cell_type", "donor"]).size()\n'
                          'genes = [g for g in dict.fromkeys(list(LOCKED) + list(LITERATURE)) if g in '
                          'cells.columns]\n'
                          'avg = np.log2(cells.groupby(["cell_type", "donor"])[genes].mean() + 1)\n'
                          'avg = avg[n.reindex(avg.index) >= MIN_CELLS]\n'
                          '\n'
                          '# 3. Which cell types express the primary and secondary genes most?\n'
                          'targets = [g for g in dict.fromkeys(list(PRIMARY) + list(SECONDARY) + '
                          'list(LITERATURE)) if g in genes]\n'
                          'print("Mean log expression by cell type:")\n'
                          'display(avg.groupby(level=0)[targets].mean().round(2))\n'
                          '\n'
                          '# 4. The key question: within each cell type, does the gene change with donor '
                          'age?\n'
                          '#    rho = direction only; slope = size of change (log2 units per decade). With '
                          'few donors,\n'
                          '#    a rho of -1 can come from tiny noise differences, so always read the slope '
                          'too.\n'
                          'def slope_per_decade(a, y):\n'
                          '    return np.polyfit(np.asarray(a, float) / 10, np.asarray(y, float), 1)[0]\n'
                          '\n'
                          'tissue = np.log2(cells.groupby("donor")[genes].mean() + 1)    # all nuclei '
                          'together\n'
                          'rows = []\n'
                          'for g in targets:\n'
                          '    a = donor_age_s.loc[tissue.index]\n'
                          '    rows.append(("ALL NUCLEI (whole tissue)", g, len(tissue), spearmanr(a, '
                          'tissue[g])[0],\n'
                          '                 slope_per_decade(a, tissue[g])))\n'
                          'for ct, sub in avg.groupby(level=0):\n'
                          '    sub = sub.droplevel(0)\n'
                          '    if len(sub) < 3:\n'
                          '        continue\n'
                          '    a = donor_age_s.loc[sub.index]\n'
                          '    for g in targets:\n'
                          '        rows.append((ct, g, len(sub), spearmanr(a, sub[g])[0], '
                          'slope_per_decade(a, sub[g])))\n'
                          'within = pd.DataFrame(rows, columns=["cell_type", "gene", "n_donors", '
                          '"rho_with_age",\n'
                          '                                     "log2_change_per_decade"])\n'
                          'display(within.round(3))\n'
                          '\n'
                          '# 5. Do the cell types that express the target genes most become rarer with age?\n'
                          'share_trend = {str(ct): round(float(spearmanr(donor_age_s.loc[frac.index], '
                          'frac[ct])[0]), 2)\n'
                          '               for ct in frac.columns}\n'
                          'print("Rho of cell-type share with age:", share_trend)\n'
                          'within.to_csv(f"results/{GSE}_within_celltype_primary.csv", index=False)\n'
                          'frac.to_csv(f"results/{GSE}_celltype_fractions.csv")',
            'DONOR329': 'url = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE329nnn/GSE329417/suppl/"\n'
                        '       "GSE329417_human_ovary_snucRNAseq_public_donor_metadata.tsv.gz")\n'
                        'if not os.path.exists("data/GSE329417_donor_metadata.tsv.gz"):\n'
                        '    urllib.request.urlretrieve(url, "data/GSE329417_donor_metadata.tsv.gz")\n'
                        'dm = pd.read_csv("data/GSE329417_donor_metadata.tsv.gz", sep="\\t")\n'
                        'print(dm.shape)\n'
                        'display(dm)',
            'DOWNLOAD': 'from google.colab import files\n'
                        'for f in glob.glob("results/*"):\n'
                        '    files.download(f)',
            'EXPORT': 'genes = [g for g in dict.fromkeys(list(LOCKED) + list(LITERATURE)) if g in '
                      'adata.var_names]\n'
                      'cells = sc.get.obs_df(adata, keys=genes + ["donor", "age", "cell_type"], '
                      'layer="norm")\n'
                      'cells.to_csv(f"results/{GSE}_cells_locked_genes.csv")\n'
                      'print(cells.shape[0], "nuclei,", len(genes), "locked and literature genes exported")',
            'FILELIST': 'for gse in ["GSE255690", "GSE202601"]:\n'
                        '    url = '
                        'f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:-3]}nnn/{gse}/suppl/filelist.txt"\n'
                        '    print("=" * 60, gse)\n'
                        '    print(urllib.request.urlopen(url).read().decode()[:3000])',
            'GET': 'tar_path = f"data/{GSE}_RAW.tar"\n'
                   'if os.path.exists(f"data/{GSE}.RAW.tar"):     # name used in an earlier test download\n'
                   '    tar_path = f"data/{GSE}.RAW.tar"\n'
                   'out_dir = f"data/{GSE}_{KEEP}"\n'
                   'os.makedirs(out_dir, exist_ok=True)\n'
                   '\n'
                   'if not os.listdir(out_dir) and not os.path.exists(tar_path):\n'
                   '    print("Downloading", GSE, "- large archives take 5 to 30 minutes")\n'
                   '    url = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={GSE}&format=file"\n'
                   '    urllib.request.urlretrieve(url, tar_path)\n'
                   '\n'
                   'if os.path.exists(tar_path):\n'
                   '    with tarfile.open(tar_path, "r") as tar:\n'
                   '        wanted = [m for m in tar.getmembers() if KEEP in m.name]\n'
                   '        for m in wanted:\n'
                   '            tar.extract(m, out_dir)\n'
                   '    os.remove(tar_path)      # frees disk space; delete this line to keep the archive\n'
                   '    print("Removed the archive to save space")\n'
                   'print(len(os.listdir(out_dir)), "files ready in", out_dir)\n'
                   'print(sorted(os.listdir(out_dir))[:12])',
            'INFO267': 'url = '
                       '"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE267nnn/GSE267315/suppl/GSE267315_snRNA_cell_info.txt.gz"\n'
                       'if not os.path.exists("data/GSE267315_snRNA_cell_info.txt.gz"):\n'
                       '    urllib.request.urlretrieve(url, "data/GSE267315_snRNA_cell_info.txt.gz")\n'
                       'info = pd.read_csv("data/GSE267315_snRNA_cell_info.txt.gz", sep=None, '
                       'engine="python")\n'
                       'print(info.shape)\n'
                       'print(info.columns.tolist())\n'
                       'display(info.head())\n'
                       'for c in info.columns:\n'
                       '    if info[c].nunique() < 40:\n'
                       '        print(c, info[c].value_counts().to_dict())',
            'JIN_GET': 'JIN = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202601/suppl/"\n'
                       'for f in ["GSE202601_human_ovary_snRNA-seq_count.rds.gz",\n'
                       '          "GSE202601_human_ovary_snRNA-seq_metadata.txt.gz"]:\n'
                       '    if not os.path.exists(f"data/{f}"):\n'
                       '        print("Downloading", f)\n'
                       '        urllib.request.urlretrieve(JIN + f, f"data/{f}")\n'
                       '\n'
                       'meta = pd.read_csv("data/GSE202601_human_ovary_snRNA-seq_metadata.txt.gz", sep=None, '
                       'engine="python")\n'
                       'print(meta.shape)\n'
                       'print(meta.columns.tolist())\n'
                       'display(meta.head())\n'
                       'for c in meta.columns:\n'
                       '    if meta[c].nunique() < 40:\n'
                       '        print(c, meta[c].value_counts().to_dict())',
            'LABEL': '# Fill this in with your bioinformatics supervisor after looking at the dot plot.\n'
                     '# Every cluster number printed by the line below needs a label (use "unclear" if '
                     'unsure).\n'
                     'print(sorted(adata.obs["leiden"].unique(), key=int))\n'
                     'CLUSTER_TO_TYPE = {\n'
                     '    "0": "stroma",\n'
                     '    "1": "stroma",\n'
                     '    "2": "granulosa",\n'
                     '    # ...\n'
                     '}\n'
                     'adata.obs["cell_type"] = '
                     'adata.obs["leiden"].map(CLUSTER_TO_TYPE).fillna("unlabelled")\n'
                     'print(pd.crosstab(adata.obs["cell_type"], adata.obs["donor"]))\n'
                     'adata.write_h5ad(f"data/{GSE}_annotated.h5ad")',
            'LOAD_AD': '%pip install -q scanpy igraph leidenalg\n'
                       'import scanpy as sc\n'
                       'import anndata as ad\n'
                       '\n'
                       'adatas = {}\n'
                       'for mtx in sorted(glob.glob(f"{out_dir}/*matrix.mtx.gz")):\n'
                       '    prefix = mtx[: -len("matrix.mtx.gz")]\n'
                       '    sample = os.path.basename(prefix).rstrip("_")\n'
                       '    feat_file = (glob.glob(prefix + "*features.tsv.gz") + glob.glob(prefix + '
                       '"*genes.tsv.gz"))[0]\n'
                       '    feats = pd.read_csv(feat_file, sep="\\t", header=None)\n'
                       '    barcodes = pd.read_csv(glob.glob(prefix + "*barcodes.tsv.gz")[0], '
                       'header=None)[0]\n'
                       '    with gzip.open(mtx, "rb") as f:\n'
                       '        X = mmread(f).T.tocsr()                             # nuclei x genes\n'
                       '    a = ad.AnnData(X=X, obs=pd.DataFrame(index=barcodes.values), '
                       'var=pd.DataFrame(index=feats[1].values))\n'
                       '    a.var_names_make_unique()\n'
                       '    a.obs["donor"] = sample\n'
                       '    a.obs["age"] = donor_age(sample)\n'
                       '    adatas[sample] = a\n'
                       '\n'
                       'adata = ad.concat(adatas, join="inner", index_unique="-")   # genes shared by all '
                       'samples\n'
                       'adata.layers["counts"] = adata.X.copy()\n'
                       'print(adata)',
            'PRIM_GET': 'P130 = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130664/suppl/"\n'
                        'COUNT_FILE = "data/GSE130664_merge_UMI_count.txt.gz"\n'
                        'BARCODE_FILE = "data/GSE130664_barcode_information.txt.gz"\n'
                        'for f in [COUNT_FILE, BARCODE_FILE]:\n'
                        '    if not os.path.exists(f):\n'
                        '        urllib.request.urlretrieve(P130 + os.path.basename(f), f)\n'
                        '\n'
                        'bc = pd.read_csv(BARCODE_FILE, sep=None, engine="python")\n'
                        'print("Barcode file:", bc.shape, bc.columns.tolist())\n'
                        'display(bc.head(10))\n'
                        '\n'
                        'head = pd.read_csv(COUNT_FILE, sep="\\t", index_col=0, nrows=5)\n'
                        'print("Count file:", head.shape[1], "cells (columns)")\n'
                        'print("First gene names:", head.index.tolist())\n'
                        'print("First 20 cell names:", head.columns[:20].tolist())',
            'PRIM_META': '# Fill in after reading the output of the previous cell (send it to me if '
                         'unsure).\n'
                         '# cellmeta needs one row per cell (index = the cell names in the count file) and '
                         'three columns:\n'
                         '#   donor      - which monkey the cell came from\n'
                         '#   age_group  - "young" or "old"\n'
                         '#   cell_type  - e.g. "granulosa", "oocyte"\n'
                         '# Example, if cell names look like "Y1_GC_A01" (donor_celltype_well):\n'
                         'cell_names = pd.read_csv(COUNT_FILE, sep="\\t", index_col=0, nrows=0).columns\n'
                         'parts = pd.Series(cell_names, index=cell_names).str.split("_", expand=True)\n'
                         'cellmeta = pd.DataFrame({\n'
                         '    "donor": parts[0],\n'
                         '    "age_group": parts[0].str[0].map({"Y": "young", "O": "old"}),\n'
                         '    "cell_type": parts[1].map({"GC": "granulosa", "OO": '
                         '"oocyte"}).fillna(parts[1]),\n'
                         '}, index=cell_names)\n'
                         'print(cellmeta.groupby(["age_group", "donor"]).size())\n'
                         'print(pd.crosstab(cellmeta["cell_type"], cellmeta["age_group"]))',
            'PRIM_TEST': 'from scipy.stats import mannwhitneyu, ttest_ind\n'
                         '\n'
                         'umi = pd.read_csv(COUNT_FILE, sep="\\t", index_col=0)\n'
                         'totals = umi.sum(axis=0)\n'
                         'if str(umi.index[0]).startswith("ENS"):\n'
                         '    print("WARNING: gene IDs, not symbols. Ask your supervisor for a mapping '
                         'before continuing.")\n'
                         'genes = [g for g in dict.fromkeys(list(LITERATURE) + list(LOCKED)) if g in '
                         'umi.index]\n'
                         'norm = umi.loc[genes] / totals * 1e4                     # per-cell normalisation\n'
                         'cells = np.log2(norm.T + 1).join(cellmeta, how="inner")\n'
                         'print(len(cells), "cells matched to metadata;", len(genes), "genes found")\n'
                         '\n'
                         'rows = []\n'
                         'for ct in sorted(cells["cell_type"].dropna().unique()):\n'
                         '    sub = cells[cells["cell_type"] == ct]\n'
                         '    donor_means = sub.groupby(["donor", "age_group"])[genes].mean().reset_index()\n'
                         '    young = donor_means[donor_means["age_group"] == "young"]\n'
                         '    old = donor_means[donor_means["age_group"] == "old"]\n'
                         '    if len(young) < 2 or len(old) < 2:\n'
                         '        continue\n'
                         '    for g in genes:\n'
                         '        diff = old[g].mean() - young[g].mean()\n'
                         '        p_donor = mannwhitneyu(old[g], young[g], alternative="two-sided").pvalue\n'
                         '        y_c, o_c = sub.loc[sub["age_group"] == "young", g], '
                         'sub.loc[sub["age_group"] == "old", g]\n'
                         '        p_cell = ttest_ind(o_c, y_c).pvalue\n'
                         '        pred = LITERATURE.get(g, LOCKED.get(g))\n'
                         '        rows.append((ct, g, "literature" if g in LITERATURE else "GTEx lock",\n'
                         '                     len(young), len(old), round(diff, 3), np.sign(diff) == pred,\n'
                         '                     p_donor, p_cell))\n'
                         '\n'
                         'prim = pd.DataFrame(rows, columns=["cell_type", "gene", "source", "n_young", '
                         '"n_old",\n'
                         '                                   "log2_old_minus_young", "matches_prediction",\n'
                         '                                   "p_donor_level", "p_cell_level_naive"])\n'
                         'focus = [(ct, g) for ct, gs in LITERATURE_CELL_TYPES.items() for g in gs]\n'
                         'prim["pre_specified"] = [(c, g) in focus for c, g in zip(prim["cell_type"], '
                         'prim["gene"])]\n'
                         'display(prim[prim["pre_specified"]].round(4))\n'
                         'display(prim[~prim["pre_specified"]].round(4))\n'
                         'prim.to_csv("results/GSE130664_donor_level_reanalysis.csv", index=False)',
            'PSEUDO': 'from scipy.io import mmread\n'
                      '\n'
                      'def donor_age(sample):\n'
                      '    gsm = sample.split("_")[0]\n'
                      '    if gsm in AGES:\n'
                      '        return AGES[gsm]\n'
                      '    m = re.search(r"age(\\d+)", sample)\n'
                      '    return int(m.group(1)) if m else np.nan\n'
                      '\n'
                      'rows = []\n'
                      'for mtx in sorted(glob.glob(f"{out_dir}/*matrix.mtx.gz")):\n'
                      '    prefix = mtx[: -len("matrix.mtx.gz")]\n'
                      '    sample = os.path.basename(prefix).rstrip("_")\n'
                      '    feat_file = glob.glob(prefix + "*features.tsv.gz") + glob.glob(prefix + '
                      '"*genes.tsv.gz")\n'
                      '    feats = pd.read_csv(feat_file[0], sep="\\t", header=None)\n'
                      '    with gzip.open(mtx, "rb") as f:\n'
                      '        counts = mmread(f).tocsr()                          # genes x nuclei\n'
                      '    gene_sums = np.asarray(counts.sum(axis=1)).ravel()\n'
                      '    s = pd.Series(gene_sums, index=feats[1].values).groupby(level=0).sum()\n'
                      '    s.name = sample\n'
                      '    rows.append(s)\n'
                      '    print(f"{sample}: {counts.shape[1]} nuclei, {len(s)} genes, age '
                      '{donor_age(sample)}")\n'
                      '    del counts\n'
                      '\n'
                      'pb = pd.concat(rows, axis=1, join="inner")                  # keep genes present in '
                      'every sample\n'
                      'cpm = pb / pb.sum(axis=0) * 1e6\n'
                      'pb_log = np.log2(cpm + 1)\n'
                      'pb_age = pd.Series({c: donor_age(c) for c in pb.columns})\n'
                      'if pb_age.isna().any():\n'
                      '    print("WARNING: no age for", list(pb_age[pb_age.isna()].index), "- fill in AGES '
                      'and rerun")\n'
                      'pb_log.to_csv(f"results/{GSE}_pseudobulk_logCPM.csv")\n'
                      'print(pb_log.shape[0], "genes shared by all samples;", pb_log.shape[1], "donors; '
                      'ages:",\n'
                      '      sorted(pb_age.dropna().astype(int).tolist()))',
            'RDS_PY': 'import shutil\n'
                      'with gzip.open("data/GSE202601_human_ovary_snRNA-seq_count.rds.gz", "rb") as fi, \\\n'
                      '     open("data/jin_snRNA.rds", "wb") as fo:\n'
                      '    shutil.copyfileobj(fi, fo)\n'
                      '%load_ext rpy2.ipython',
            'RDS_R': '%%R\nx <- readRDS("data/jin_snRNA.rds")\nprint(class(x))\nprint(dim(x))',
            'SAMPLES130': 'pd.set_option("display.max_rows", 100)\n'
                          's = pd.read_csv("results/GSE130664_samples.csv")\n'
                          'cols = ["title", "source_name_ch1"] + [c for c in s.columns if '
                          'c.startswith("characteristics")]\n'
                          'display(s[cols])',
            'SETUP': 'import os, re, gzip, glob, tarfile, urllib.request\n'
                     'import numpy as np\n'
                     'import pandas as pd\n'
                     'import matplotlib.pyplot as plt\n'
                     'from scipy import stats\n'
                     'from scipy.stats import spearmanr\n'
                     '\n'
                     'os.makedirs("data", exist_ok=True)\n'
                     'os.makedirs("results", exist_ok=True)\n'
                     '\n'
                     '# Original lock (GTEx exploratory, locked before replication). Do not edit.\n'
                     'DOWN = ["TXNRD1", "TXNIP", "GCLM", "GSR", "NQO1", "SRXN1", "GPX3", "PGD", "PRDX2", '
                     '"GCLC"]\n'
                     'UP = ["PRDX6", "SOD1", "GSTO1", "PARK7", "PRDX5"]\n'
                     'LOCKED = {g: -1 for g in DOWN} | {g: +1 for g in UP}\n'
                     '\n'
                     '# Updated priorities after the full GTEx analysis (must match your dated email)\n'
                     'PRIMARY = {"PRDX2": -1}\n'
                     'SECONDARY = {"GSR": -1, "TXNIP": -1}\n'
                     'PRIMARY_CELL_TYPES = ["granulosa", "stroma"]\n'
                     '\n'
                     '# Literature set (Wang et al., 2020, Cell): external, so it can be tested as a true '
                     'replication\n'
                     'LITERATURE = {"IDH1": -1, "PRDX4": -1, "NDUFB10": -1, "GPX1": -1, "GSR": -1}\n'
                     'LITERATURE_CELL_TYPES = {"granulosa": ["IDH1", "PRDX4", "NDUFB10"], "oocyte": ["GPX1", '
                     '"GSR"]}\n'
                     'MIN_CELLS = 20            # minimum nuclei per donor and cell type to compute an '
                     'average\n'
                     '\n'
                     'print(len(LOCKED), "locked genes; primary target:", list(PRIMARY), "; literature '
                     'set:", list(LITERATURE))'}}

# --------------------------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------------------------
def clean(code):
    """Remove notebook-only lines (%pip, %load_ext) so a cell runs as plain Python."""
    return "\n".join(l for l in code.split("\n") if not l.lstrip().startswith("%"))

def new_namespace():
    def display(x):
        print(x.head(25).to_string() if hasattr(x, "head") else x)
    return {"display": display, "__name__": "__cell__"}

def run(ns, guide, *names, edits=None):
    for n in names:
        code = clean(CELLS[guide][n])
        for old, new in (edits or {}).get(n, []):
            assert old in code, f"test edit not found in {guide}.{n}: {old[:40]}"
            code = code.replace(old, new)
        exec(compile(code, f"<{guide}.{n}>", "exec"), ns)

class FakeWeb:
    """Answers urllib requests with mock files; anything unexpected raises an error."""
    def __init__(self, files, pages):
        self.files, self.pages = files, pages        # url-substring -> local path / bytes
    def _match(self, table, url):
        for key, val in table.items():
            if key in url:
                return val
        raise RuntimeError(f"Unexpected web request in test: {url}")
    def urlretrieve(self, url, path, *a, **k):
        shutil.copy(self._match(self.files, url), path)
        return path, None
    def urlopen(self, req, timeout=None, *a, **k):
        url = req.full_url if hasattr(req, "full_url") else req
        is_head = hasattr(req, "get_method") and req.get_method() == "HEAD"
        body = b"" if is_head else self._match(self.pages, url)
        class R(io.BytesIO):
            headers = {"Content-Length": "1234567"}
            def __enter__(s): return s
            def __exit__(s, *a): pass
        return R(body)
    @contextlib.contextmanager
    def active(self):
        old = urllib.request.urlretrieve, urllib.request.urlopen
        urllib.request.urlretrieve, urllib.request.urlopen = self.urlretrieve, self.urlopen
        try:
            yield
        finally:
            urllib.request.urlretrieve, urllib.request.urlopen = old

def write_gz(path, text):
    with gzip.open(path, "wt") as f:
        f.write(text)

# --------------------------------------------------------------------------------------------
# Mock data
# --------------------------------------------------------------------------------------------
MODULE = ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX3", "GPX4", "G6PD", "PGD", "TXN", "TXN2", "TXNIP",
          "TXNRD1", "TXNRD2", "PRDX1", "PRDX2", "PRDX3", "PRDX4", "PRDX5", "PRDX6", "SRXN1", "SOD1",
          "SOD2", "SOD3", "NFE2L2", "NQO1", "HMOX1", "PARK7", "GSTP1", "GSTO1"]
DOWN = ["TXNRD1", "TXNIP", "GCLM", "GSR", "NQO1", "SRXN1", "GPX3", "PGD", "PRDX2", "GCLC"]
UP = ["PRDX6", "SOD1", "GSTO1", "PARK7", "PRDX5"]
MARKERS = ["DCN", "LUM", "COL1A1", "COL1A2", "PDGFRA", "FSHR", "CYP19A1", "AMH", "INHA", "CYP17A1",
           "STAR", "CYP11A1", "LHCGR", "PECAM1", "VWF", "CDH5", "PTPRC", "CD68", "CD3E",
           "ACTA2", "MYH11", "DES"]
BRACKETS = ["20-29", "30-39", "40-49", "50-59", "60-69", "70-79"]

def make_gtex(d, n_background=2000, seed=7):
    """GTEx v8 file layout: sample attributes, subject phenotypes and a gene TPM .gct.gz."""
    rng = np.random.default_rng(seed)
    genes = MODULE + MARKERS + [f"GENE{i}" for i in range(n_background)]
    counts = [22, 14, 37, 61, 42, 4]                     # real GTEx ovary donors per bracket
    ages_f = sum([[b] * c for b, c in zip(BRACKETS, counts)], [])
    subj_f = [f"GTEX-F{i:04d}" for i in range(len(ages_f))]
    subj_m = [f"GTEX-M{i:04d}" for i in range(30)]
    subjects = pd.DataFrame({"SUBJID": subj_f + subj_m, "SEX": [2] * len(subj_f) + [1] * 30,
                             "AGE": ages_f + list(rng.choice(BRACKETS, 30)),
                             "DTHHRDY": rng.choice([0, 1, 2, 3, 4, np.nan], len(subj_f) + 30)})
    rows = []
    def add(tissue, subs, frz="RNASEQ"):
        for s in subs:
            rows.append((f"{s}-{len(rows):04d}-SM-X{len(rows)}", tissue, frz,
                         int(rng.integers(100, 1500)), float(rng.uniform(5, 9))))
    add("Ovary", subj_f)
    add("Ovary", subj_f[:3], frz="EXCLUDE")              # must be filtered out by the cells
    for t, n in [("Uterus", 120), ("Vagina", 130), ("Breast - Mammary Tissue", 140),
                 ("Adipose - Subcutaneous", 150), ("Skin - Sun Exposed (Lower leg)", 150),
                 ("Whole Blood", 160)]:
        add(t, subj_f[:n])
    add("Whole Blood", subj_m)
    attr = pd.DataFrame(rows, columns=["SAMPID", "SMTSD", "SMAFRZE", "SMTSISCH", "SMRIN"])
    attr.to_csv(f"{d}/samples.txt", sep="\t", index=False)
    subjects.to_csv(f"{d}/subjects.txt", sep="\t", index=False)
    code = dict(zip(subjects.SUBJID, subjects.AGE.map({b: i for i, b in enumerate(BRACKETS)})))
    base = rng.lognormal(1.5, 1.0, len(genes)) + 2
    idx = {g: i for i, g in enumerate(genes)}
    mat = np.empty((len(genes), len(attr)))
    for j, (sid, t) in enumerate(zip(attr.SAMPID, attr.SMTSD)):
        a = code["-".join(sid.split("-")[:2])]
        v = base * rng.lognormal(0, 0.3, len(genes))
        if t == "Ovary":                                 # planted ovarian age signal
            for g in DOWN: v[idx[g]] *= np.exp(-0.12 * a)
            for g in UP: v[idx[g]] *= np.exp(0.10 * a)
            for g in ["DCN", "LUM"]: v[idx[g]] *= np.exp(0.15 * a)
            v[idx["PECAM1"]] *= np.exp(-0.10 * a)
            v[:200 + len(MODULE) + len(MARKERS)][-200:] *= np.exp(0.05 * a)   # broad background shift
        mat[:, j] = v
    with gzip.open(f"{d}/gene_tpm.gct.gz", "wt") as f:
        f.write("#1.2\n" + f"{len(genes)}\t{len(attr)}\n")
        f.write("Name\tDescription\t" + "\t".join(attr.SAMPID) + "\n")
        for i, g in enumerate(genes):
            f.write(f"ENSG{i:08d}.1\t{g}\t" + "\t".join(f"{x:.3f}" for x in mat[i]) + "\n")

def make_10x_tar(path, samples, n_cells=250, extra_genes=None, seed=0, with_gef=True):
    """GEO RAW.tar holding 10x triplets per sample (genes x nuclei Matrix Market)."""
    from scipy.io import mmwrite
    from scipy import sparse
    rng = np.random.default_rng(seed)
    base = MODULE + [f"G{i}" for i in range(300)]
    with tarfile.open(path, "w") as tar:
        def put(name, data):
            ti = tarfile.TarInfo(name); ti.size = len(data); tar.addfile(ti, io.BytesIO(data))
        for prefix, age in samples:
            genes = base + [f"EXTRA{i}" for i in range((extra_genes or {}).get(prefix, 0))]
            lam = np.full(len(genes), 0.5)
            for g in DOWN: lam[genes.index(g)] *= np.exp(-0.02 * age)
            for g in UP: lam[genes.index(g)] *= np.exp(0.02 * age)
            m = sparse.csr_matrix(rng.poisson(lam[:, None] * np.ones((1, n_cells))))
            b = io.BytesIO(); mmwrite(b, m)
            put(f"{prefix}_matrix.mtx.gz", gzip.compress(b.getvalue()))
            put(f"{prefix}_features.tsv.gz", gzip.compress("\n".join(
                f"ENSG{i}\t{g}\tGene Expression" for i, g in enumerate(genes)).encode()))
            put(f"{prefix}_barcodes.tsv.gz", gzip.compress("\n".join(
                f"C{i}-1" for i in range(n_cells)).encode()))
        if with_gef:
            put("GSM9_scStereo_age40.tissue.gef", b"x" * 50)

def make_geo_pages():
    listing = ('<a href="?C=N">Name</a> <a href="/geo/series/">Parent</a> '
               '<a href="GSE000_RAW.tar">a</a> <a href="GSE000_counts.rds.gz">b</a> <a href="filelist.txt">c</a>')
    matrix = gzip.compress(('!Series_title\t"x"\n!Sample_title\t"Young_1"\t"Old_1"\n'
                            '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
                            '!Sample_characteristics_ch1\t"age: 23"\t"age: 52"\n'
                            '!Sample_characteristics_ch1\t"tissue: ovary"\t"tissue: ovary"\n'
                            '!series_matrix_table_begin\n"ID_REF"\n').encode())
    return {"/suppl/filelist.txt": b"Archive/File\tName\nFile\tGSM1_matrix.mtx.gz\n",
            "/suppl/": listing.encode(),
            "/matrix/GSE": matrix,
            "/matrix/": b'<a href="GSE000_series_matrix.txt.gz">m</a>'}

def make_labelled_cells(seed=3):
    """Labelled nuclei with a planted composition effect (PRDX2) and a within-stroma decline (GSR)."""
    rng = np.random.default_rng(seed)
    genes = list(dict.fromkeys(DOWN + UP + ["IDH1", "PRDX4", "NDUFB10", "GPX1"]))
    rows = []
    for donor, age in [("D1", 23), ("D2", 27), ("D3", 28), ("D4", 29),
                       ("D5", 49), ("D6", 51), ("D7", 52), ("D8", 54)]:
        pg = 0.5 if age < 40 else 0.05                  # granulosa share collapses with age
        for _ in range(1500):
            ct = rng.choice(["granulosa", "stroma", "endothelial"], p=[pg, (1 - pg) * .85, (1 - pg) * .15])
            r = {"donor": donor, "age": age, "cell_type": ct}
            for g in genes:
                mu = 2.0
                if g == "PRDX2": mu = 6.0 if ct == "granulosa" else 1.0
                if g == "GSR" and ct == "stroma": mu = 3.0 * np.exp(-0.02 * age)
                r[g] = rng.gamma(2, mu / 2)
            rows.append(r)
    return pd.DataFrame(rows)

def make_primate(d, seed=5):
    """GSE130664-style single text count matrix with animal-to-animal variation."""
    rng = np.random.default_rng(seed)
    genes = ["IDH1", "PRDX4", "NDUFB10", "GPX1", "GSR", "PRDX2", "TXNIP"] + [f"G{i}" for i in range(200)]
    cols, data = [], []
    for donor in ["Y1", "Y2", "Y3", "Y4", "O1", "O2", "O3", "O4"]:
        shift = rng.normal(0, 0.3)
        for ct in ["GC", "OO"]:
            for w in range(60):
                cols.append(f"{donor}_{ct}_W{w}")
                lam = np.full(len(genes), 3.0) * np.exp(shift)
                if donor[0] == "O" and ct == "GC":
                    lam[0:3] *= 0.6                      # planted decline: IDH1, PRDX4, NDUFB10
                data.append(rng.poisson(lam))
    umi = pd.DataFrame(np.array(data).T, index=genes, columns=cols)
    with gzip.open(f"{d}/GSE130664_merge_UMI_count.txt.gz", "wt") as f:
        umi.to_csv(f, sep="\t")
    write_gz(f"{d}/GSE130664_barcode_information.txt.gz", "barcode\tsequence\nBC1\tACGTACGT\n")

def make_marker_10x(path, seed=11):
    """10x archive whose nuclei form three clear cell types, for the optional scanpy test."""
    from scipy.io import mmwrite
    from scipy import sparse
    rng = np.random.default_rng(seed)
    marker = {"granulosa": ["AMH", "FSHR", "CYP19A1", "INHA", "GSTA1"],
              "stroma": ["DCN", "LUM", "PDGFRA", "TCF21", "ARX"],
              "endothelial": ["PECAM1", "VWF", "CDH5"]}
    genes = list(dict.fromkeys(MODULE + sum(marker.values(), []) + [f"G{i}" for i in range(400)]))
    with tarfile.open(path, "w") as tar:
        def put(name, data):
            ti = tarfile.TarInfo(name); ti.size = len(data); tar.addfile(ti, io.BytesIO(data))
        for gsm, age in [("GSM1", 25), ("GSM2", 28), ("GSM3", 50), ("GSM4", 53)]:
            pg = 0.4 if age < 40 else 0.05
            types = rng.choice(list(marker), 400, p=[pg, (1 - pg) * .8, (1 - pg) * .2])
            lam = np.full((len(genes), 400), 1.0)
            for j, ct in enumerate(types):
                for g in marker[ct]: lam[genes.index(g), j] = 25
                if ct == "granulosa": lam[genes.index("PRDX2"), j] = 8
            m = sparse.csr_matrix(rng.poisson(lam))
            b = io.BytesIO(); mmwrite(b, m)
            prefix = f"{gsm}_snRNA_age{age}"
            put(f"{prefix}_matrix.mtx.gz", gzip.compress(b.getvalue()))
            put(f"{prefix}_features.tsv.gz", gzip.compress("\n".join(
                f"ENSG{i}\t{g}\tGene Expression" for i, g in enumerate(genes)).encode()))
            put(f"{prefix}_barcodes.tsv.gz", gzip.compress("\n".join(f"C{i}-1" for i in range(400)).encode()))

# --------------------------------------------------------------------------------------------
# Tests (each returns a short note; a failed assert means the test failed)
# --------------------------------------------------------------------------------------------
GTEX_URLS = {"SampleAttributesDS": "samples.txt", "SubjectPhenotypesDS": "subjects.txt", "gene_tpm": "gene_tpm.gct.gz"}

def gtex_web(mock):
    return FakeWeb({k: f"{mock}/{v}" for k, v in GTEX_URLS.items()}, {})

def test_guide1(mock, quick):
    ns = new_namespace()
    edits = {"RANDOM": [("range(1000)", "range(200)")]} if quick else None
    with gtex_web(mock).active():
        run(ns, "guide1", "SETUP", "DL_META", "P1", "DL_EXPR", "MODULE", "LOAD", "SCORE", "RANDOM",
            "ISCH", "PERM", edits=edits)
    assert len(ns["ovary"]) == 180, "Pilot 1 should keep 180 ovary RNA-seq samples (3 excluded ones dropped)"
    assert list(ns["counts"].values) == [22, 14, 37, 61, 42, 4], "age-bracket counts do not match"
    assert ns["expr"].shape[1] == 180
    assert len(ns["in_module"]) == 30
    assert 0 < ns["p_emp"] <= 1
    return f"180 donors; module rho {ns['rho']:.2f}; empirical p {ns['p_emp']:.3f}"

def test_guide2_A_B_D(mock, quick):
    ns = new_namespace()
    edits = {}
    if quick:
        edits["A3"] = [("for _ in range(2000)", "for _ in range(300)")]
        edits["D3"] = [("for i in range(50)", "for i in range(5)"), ("n_repeats=3", "n_repeats=1")]
    with gtex_web(mock).active():
        run(ns, "guide2", "REBUILD", "HELPERS", "LOCK", "A1", "A2", "A3", "B1", "B3", "D1", "D2A", "D3",
            edits=edits)
    a1, a2, a3 = ns["a1"], ns["a2"], ns["a3"]
    assert (a1.set_index("gene").loc[DOWN, "rho"] < 0).all(), "A1: planted falling genes should have negative rho"
    assert (a1["FDR"] < 0.05).sum() >= 10, "A1: planted genes should pass 5% FDR"
    assert len(a2) == 31 and a2["same_direction"].dtype == bool
    assert a3.set_index("gene").loc[DOWN, "stable_sign"].all(), "A3: planted genes should keep their sign"
    assert {"stroma", "endothelial"} <= set(ns["proxies"].columns), "B1: composition proxies missing"
    assert ns["b1t"]["fraction_of_slope_removed"].notna().any()
    assert "Ovary" in ns["table"].columns and ns["table"].shape[1] >= 5, "B3: other tissues missing"
    assert ns["concord"]["Ovary"] == 15, "B3: ovary must match all 15 locked directions"
    assert len(ns["d1"]) == 12
    assert ns["fdr_all"].shape[0] == ns["logx"].shape[0]
    r = ns["results"]
    assert set(r) == {"Covariates only", "Redox module (30 genes)", "Top 2000 variable genes"}
    assert all(-1 <= v <= 1 for v in r.values())
    assert r["Redox module (30 genes)"] > r["Covariates only"], "D3: planted redox signal should beat covariates"
    return (f"A1 {int((a1['FDR'] < 0.05).sum())}/30 pass FDR; B3 tissues {ns['table'].shape[1]}; "
            f"D3 redox {r['Redox module (30 genes)']:.2f} vs covariates {r['Covariates only']:.2f}")

def test_guide2_C(mock, quick):
    """Guide 2, Cells 9a-9c (GSE267315 whole-tissue check, earlier version of Guide 3 Steps 2)."""
    ns = new_namespace()
    tar = f"{mock}/GSE267315_RAW.tar"
    make_10x_tar(tar, [("GSM1_snRNA_age12", 12), ("GSM2_snRNA_age32", 32),
                       ("GSM3_snRNA_age34", 34), ("GSM4_snRNA_age42", 42)], extra_genes={"GSM1_snRNA_age12": 5})
    web = FakeWeb({"geo/download/?acc=GSE267315": tar, **{k: f"{mock}/{v}" for k, v in GTEX_URLS.items()}}, {})
    with web.active():
        run(ns, "guide2", "REBUILD", "LOCK", "GET267", "PSEUDO", "REP267")
    assert list(ns["pb_log"].columns) and ns["pb_log"].shape[1] == 4
    assert not os.path.exists("data/GSE267315_RAW.tar"), "archive should be deleted after extraction"
    assert ns["primary"]["matches"].sum() >= 12, "planted directions should be recovered"
    return f"{int(ns['primary']['matches'].sum())}/15 locked directions recovered"

def test_guide3_steps1_2(mock, quick):
    ns = new_namespace()
    t267 = f"{mock}/GSE267315_RAW.tar"
    tjin = f"{mock}/GSE202601_RAW.tar"
    make_10x_tar(t267, [("GSM1_snRNA_age12", 12), ("GSM2_snRNA_age32", 32), ("GSM3_snRNA_age34", 34),
                        ("GSM4_snRNA_age42", 42)], extra_genes={"GSM1_snRNA_age12": 5}, seed=1)
    make_10x_tar(tjin, [("GSM11_snRNA_donorA", 23), ("GSM12_snRNA_donorB", 27), ("GSM13_snRNA_donorC", 50),
                        ("GSM14_snRNA_donorD", 54)], seed=2)
    write_gz(f"{mock}/meta.txt.gz", "cell\tsample\tcelltype\nAAAC-1\tovary1\tGranulosa\nAAAG-1\tovary5\tStroma\n")
    write_gz(f"{mock}/info.txt.gz", "barcode,sample,cell_type\nA-1,age32,Stroma\n")
    write_gz(f"{mock}/donor.tsv.gz", "donor\tage\tparity\nD1\t61\t2\n")
    write_gz(f"{mock}/counts.rds.gz", "not really an rds file")
    files = {"acc=GSE267315": t267, "acc=GSE202601": tjin, "snRNA-seq_metadata": f"{mock}/meta.txt.gz",
             "snRNA-seq_count.rds": f"{mock}/counts.rds.gz", "snRNA_cell_info": f"{mock}/info.txt.gz",
             "donor_metadata": f"{mock}/donor.tsv.gz"}
    web = FakeWeb(files, make_geo_pages())
    with web.active():
        run(ns, "guide3", "SETUP", "AVAIL")
        assert len(ns["overview"]) == 5 and (ns["overview"]["n_samples"] == 2).all(), "Cell 2 overview wrong"
        run(ns, "guide3", "JIN_GET", "INFO267", "FILELIST", "RDS_PY")
        assert "celltype" in ns["meta"].columns and "cell_type" in ns["info"].columns
        assert os.path.exists("data/jin_snRNA.rds")
        pd.DataFrame({"title": ["a"], "source_name_ch1": ["b"], "characteristics_ch1": ["c"]}).to_csv(
            "results/GSE130664_samples.csv", index=False)
        run(ns, "guide3", "SAMPLES130", "DONOR329")
        assert ns["dm"].shape == (1, 3)
        # Step 2 on GSE267315 (ages in file names, one sample with extra genes)
        run(ns, "guide3", "CHOOSE", "GET", "PSEUDO", "CHECK")
        assert ns["pb_log"].shape[1] == 4 and not ns["pb_log"].index.str.startswith("EXTRA").any(), \
            "genes missing from some samples must be dropped, not filled with zeros"
        n267 = int(ns["primary"]["matches"].sum())
        assert n267 >= 12
        # Step 2 on a Jin-like archive (ages supplied through AGES)
        jin_choose = {"CHOOSE": [('GSE = "GSE267315"', 'GSE = "GSE202601"'),
                                 ("AGES = {}", 'AGES = {"GSM11": 23, "GSM12": 27, "GSM13": 50, "GSM14": 54}')]}
        run(ns, "guide3", "CHOOSE", "GET", "PSEUDO", "CHECK", edits=jin_choose)
        assert sorted(ns["pb_age"].tolist()) == [23, 27, 50, 54]
        njin = int(ns["primary"]["matches"].sum())
        assert njin >= 12
    return f"Cell 2 parsed 5 accessions; GSE267315 {n267}/15, Jin-like {njin}/15 directions recovered"

def test_guide3_step4(mock, quick):
    ns = new_namespace()
    run(ns, "guide3", "SETUP")
    ns["GSE"], ns["cells"] = "MOCK", make_labelled_cells()
    run(ns, "guide3", "CT_PRIMARY", "CT_CONCORD")
    w = ns["within"].set_index(["cell_type", "gene"])["log2_change_per_decade"]
    whole = w[("ALL NUCLEI (whole tissue)", "PRDX2")]
    assert whole < -0.2, "PRDX2 should fall in whole tissue (composition effect built in)"
    for ct in ["granulosa", "stroma"]:
        assert abs(w[(ct, "PRDX2")]) < 0.2 * abs(whole), f"PRDX2 should not change within {ct} (composition rule)"
    assert w[("stroma", "GSR")] < -0.1, "GSR should fall within stroma (built in)"
    assert ns["share_trend"]["granulosa"] < 0
    assert "IDH1" in ns["within"]["gene"].values, "literature genes should be included"
    ratio = max(abs(w[("granulosa", "PRDX2")]), abs(w[("stroma", "PRDX2")])) / abs(whole)
    return f"PRDX2 within/whole ratio {ratio:.2f} -> composition verdict; GSR stroma {w[('stroma', 'GSR')]:.2f}/decade"

def test_guide3_step5(mock, quick):
    ns = new_namespace()
    make_primate(mock)
    web = FakeWeb({"GSE130664_merge_UMI": f"{mock}/GSE130664_merge_UMI_count.txt.gz",
                   "GSE130664_barcode": f"{mock}/GSE130664_barcode_information.txt.gz"}, {})
    with web.active():
        run(ns, "guide3", "SETUP", "PRIM_GET", "PRIM_META", "PRIM_TEST")
    p = ns["prim"].set_index(["cell_type", "gene"])
    for g in ["IDH1", "PRDX4", "NDUFB10"]:
        assert p.loc[("granulosa", g), "log2_old_minus_young"] < 0
        assert p.loc[("granulosa", g), "p_donor_level"] < 0.05, f"{g}: built-in decline should pass at donor level"
    false_pos = p[(p["p_cell_level_naive"] < 0.05) & (p["p_donor_level"] > 0.05)]
    assert len(false_pos) >= 1, "expected at least one cell-level false positive that the donor test rejects"
    return (f"3/3 built-in declines detected; {len(false_pos)} cell-level false positive(s) rejected at donor level")

def test_guide3_scanpy(mock, quick):
    import scanpy  # noqa: F401  (skip if missing)
    ns = new_namespace()
    tar = f"{mock}/GSE999999_RAW.tar"
    make_marker_10x(tar)
    auto_label = ('''CLUSTER_TO_TYPE = {}
for cl in adata.obs["leiden"].unique():
    sub = adata[adata.obs["leiden"] == cl]
    score = {k: float(sub[:, v].X.mean()) for k, v in markers.items() if v}
    CLUSTER_TO_TYPE[cl] = max(score, key=score.get)
_unused = {''')
    edits = {"CHOOSE": [('GSE = "GSE267315"', 'GSE = "GSE999999"')],
             "LABEL": [("CLUSTER_TO_TYPE = {", auto_label)]}
    with FakeWeb({"acc=GSE999999": tar}, {}).active():
        run(ns, "guide3", "SETUP", "CHOOSE", "GET", "PSEUDO", "LOAD_AD", "CLUSTER", "LABEL", "EXPORT",
            "CT_PRIMARY", "CT_CONCORD", edits=edits)
    found = set(ns["adata"].obs["cell_type"])
    assert {"granulosa", "stroma", "endothelial"} <= found, f"cell types found: {found}"
    return f"clustering recovered {sorted(found)}"

# --------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--scanpy", action="store_true")
    args = ap.parse_args()

    tests = [("Guide 1: Pilots 1, 2, 4 (GTEx)", test_guide1),
             ("Guide 2: Parts A, B, D (GTEx)", test_guide2_A_B_D),
             ("Guide 2: Part C cells 9a-9c (GSE267315)", test_guide2_C),
             ("Guide 3: Steps 1, 1b, 2 (GEO checks, whole tissue)", test_guide3_steps1_2),
             ("Guide 3: Step 4 (cell-type replication)", test_guide3_step4),
             ("Guide 3: Step 5 (primate donor-level reanalysis)", test_guide3_step5)]
    if args.scanpy:
        tests.append(("Guide 3: Step 3 + 4 with scanpy (Cells 7-10)", test_guide3_scanpy))

    home = os.getcwd()
    results = []
    for title, fn in tests:
        work = tempfile.mkdtemp(prefix="pilot_test_")
        mock = os.path.join(work, "_mock")
        os.makedirs(mock)
        os.chdir(work)
        if fn in (test_guide1, test_guide2_A_B_D, test_guide2_C):
            make_gtex(mock)
        start = time.time()
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(sys.stdout if args.verbose else out):
                note = fn(mock, args.quick)
            status = "PASS"
        except ModuleNotFoundError as e:
            status, note = "SKIP", f"missing package: {e.name}"
        except Exception as e:
            status = "FAIL"
            tb = traceback.extract_tb(e.__traceback__)
            where = next((f"{f.filename} line {f.lineno}" for f in reversed(tb) if f.filename.startswith("<")), "")
            note = f"{type(e).__name__}: {e} {('[' + where + ']') if where else ''}"
            if not args.verbose:
                print(out.getvalue()[-3000:])
        finally:
            os.chdir(home)
            shutil.rmtree(work, ignore_errors=True)
        results.append((status, title, time.time() - start, note))
        print(f"[{status}] {title}  ({results[-1][2]:.0f}s)\n        {note}", flush=True)

    print("\n" + "=" * 78)
    for status, title, secs, _ in results:
        print(f"{status:5s}  {title}")
    n_fail = sum(r[0] == "FAIL" for r in results)
    print("=" * 78)
    print("All tests passed." if n_fail == 0 else f"{n_fail} test(s) failed.")
    print("Not covered: gseapy pathway cell (internet), the R cell for the Jin .rds file, "
          "Colab download cells" + ("" if args.scanpy else ", and the scanpy cells (run with --scanpy)") + ".")
    sys.exit(1 if n_fail else 0)

if __name__ == "__main__":
    main()
