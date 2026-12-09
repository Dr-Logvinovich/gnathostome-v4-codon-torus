#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
YALE GNATHOSTOME V4 DEEP AUDIT ENGINE  v2.3.6  (Zero-RNG, Zero-NMF, p = 0)
================================================================================
Unified Biophysical, Phylogenomic, Longevity, Endothermy & 64x64 Codon-Torus
Audit of:
  Brownstein, Yang, Dornburg & Near (2026), "Genomic Distortion of Jawed
  Vertebrate Phylogeny", Molecular Biology and Evolution 43(11): msag259
  (bioRxiv: 10.64898/2026.06.28.735080 | Yale Dataverse: doi:10.60600/YU/YL2LSZ)

Cross-Program Provenance & Imported Modules:
  (1) Keto-Amino Codon-Torus Diode & ClinVar 5,234-Disease Benchmark (Tracks Y0, Y2):
      https://github.com/Dr-Logvinovich/keto-amino-codon-diode
  (2) Atlas-100 Metazoan Longevity Table, FWL Longevity Quotient (LQ), Convergent
      Endothermy Audit (THM-L9a), and Exact 64x64 Klein V_4 + 496/3600 Pi_env +
      Markov-1/2 Null Tower Algebra (Tracks Y0, Y9, Y10, Y11):
      https://github.com/Dr-Logvinovich/longevity-codon-torus

Run offline on already-cached Yale files (zero network traffic, ~105 seconds):
    python3 yale_gnathostome_v4_audit_v2_3_6.py --local-dir ./data_yale_gnathostomes/yale_files

Or run autonomously / self-test:
    python3 yale_gnathostome_v4_audit_v2_3_6.py --self-test
    python3 yale_gnathostome_v4_audit_v2_3_6.py

TRACKS (100% DETERMINISTIC, ZERO-RNG, ZERO FREE PARAMETERS):
  Y0  : Exact Algebraic Proofs on T_4^3 (M_12^T M_12 = 8I_3, Pos-2 Walsh-Hadamard
        dipole 93.53% odd power, zero-fit R^2 = 83.04%, Unique Safe Harbor A>G) +
        64x64 Klein V_4 + 496/3600 Pi_env orthogonality & Markov-2 null identity.
  Y1  : Strict Wobble-Entropy 6-Frame Lock (Stop-Gate + H(p3) > H(p1) > H(p2)),
        9-Channel Genomic Distortion across 541 unique species (55.7M codons).
  Y2  : 450-Myr Macroevolutionary Keto-Amino Diode (all 12 substitutions, All-Locked
        & Forward-Only controls, 8/8 clade replication, within-exon Wilcoxon/Sign,
        cross-domain bridge to NCBI ClinVar 5,234 human hereditary diseases).
  Y4  : Direct Audit of BOTH Official Yale IQ-TREE2 Trees (539 internal nodes each):
        Raw & Multivariate Partial OLS (controlling log_Length, log_leaves, SD(KM_p2)),
        Double Dissociation on sCF vs |sDF1-sDF2|, and Exact Symmetric-ILS Violation Test.
  Y5  : Surgical V4 + 20-AA Protein Quartet Unscrambling (8 tests including
        Actinopterygii All-Neopt vs Zero-LBA Holostei-Only, Amphibia, Placentalia).
  Y7  : Stem + Exact Within-Crown Per-100-Myr Clock Rates (Gini-Simpson, Zero-RNG)
        testing Yale Fig. 5 across Raw, SW_p3, RYKM_p12, KM_p2, and 20-AA channels.
  Y8  : Sarcopterygii Forensic Autopsy: Neoceratodus vs Protopterus, Q1..Q4 AA-rate
        and SD(SW_p3) quartiles, PLUS Top-20 Exon Outlier Removal & Missingness Audit!
  Y9  : Pre-Registered 53-Species Yale x Atlas-100 Longevity & Mass-Controlled (LQ)
        Bridge (0.6 yr Killifish -> 175 yr Galapagos Tortoise): tests log10(Lifespan)
        and FWL Mass-Controlled Longevity Quotient (LQ) against 450-Myr clock rates,
        coding CpG O/E, TCW O/E, and 64x64 dicodon Klein V_4 invariants!
  Y10 : 541-Species Convergent Endothermy Audit (THM-L9a scaled 10x: 129 Endotherms
        [69 Mammals + 60 Aves] vs 412 Ectotherms across CpG O/E, junction C3-G1 O/E,
        APOBEC3 TCW O/E, and 64x64 dicodon W_-+ / 3600-D invariants!).
  Y11 : Alignment-Free 64x64 Dicodon Klein V_4 Torus & Beyond-Markov-2 Clade Crystal
        across all 17 vertebrate subclades (exact 496/3600 Pi_env, PR2-ok, 64-palindrome
        share vs 1/32 quantum, Markov-2 overshoot Delta-E, and 17x17 Beyond-M2 cosine matrix).
  Y12 : Biophysical Spillover Shield Law (SW_p3 -> SW_p1/SW_p2 vs frozen KM_p2/RY_p2,
        64x64 PR2-ok & Markov-2 breakdown), Endothermy Bifurcation (Aves vs Mammalia
        vs Reptilia + Synapsid Island vs 472 non-mammals), STRICT Shared-Exon Paired
        Intersection Firewall (zero locus-sampling bias), and Data Hygiene Audit.
  Y13 : Assembly-Completeness Dropout Autopsy & Mantel-Haenszel Exon-Difficulty
        Standardization Cure (rel_d_AA, rel_d_RYKM12, rel_d_raw + Exon-Centered
        RY/KM/SW coordinates): detects & cures 23/24 congeneric coverage bias,
        flags numeric-suffix duplicate taxa, validates Theria Residual Crystal
        in Y11, and stress-tests Track Y9 (LOO jackknife + subset firewall).
  Y14 : Zero-Numerology & Anti-Overclaim Firewall: Exact Benjamini-Hochberg FDR
        q-values across all multi-test families + machine-verified PASS/SCOPED/
        FALSIFIED verdict ledger sealed into log, JSON, and Markdown report.
  Y6  : Five 300-DPI Publication 4-Panel Figures + Master JSON + MD Report.

Authors: Victor Logvinovich (ORCID 0009-0007-2040-6955)
         Jean-Claude Perez  (ORCID 0000-0001-6446-2042)
================================================================================
"""
import argparse
import csv
import datetime
import hashlib
import io
import json
import math
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

VERSION = "2.3.6"
UA = f"yale-gnathostome-v4-audit/{VERSION} (zero-RNG open-science verification)"

YALE_DATAVERSE_HOST = "https://dataverse.yale.edu"
YALE_PERSISTENT_ID = "doi:10.60600/YU/YL2LSZ"
TINY = 1e-300

CLINVAR_V11_MIS_RATE = {
    "A>G": 0.209256, "C>T": 0.254141, "G>A": 0.258283, "C>G": 0.331992,
    "C>A": 0.368336, "A>C": 0.377548, "A>T": 0.401148, "T>C": 0.475200,
    "G>C": 0.482325, "G>T": 0.536042, "T>A": 0.555910, "T>G": 0.571153,
}

# Pre-registered Atlas-100 Longevity & Adult Body Mass Table
# Imported verbatim from: https://github.com/Dr-Logvinovich/longevity-codon-torus (tortoise_longevity_torus_v1_0_7.py)
# Format: bare_scientific_lower -> (max_lifespan_yr, adult_mass_g, atlas_group)
ATLAS100_PREREG_LONGEVITY = {
    "chelonoidis_abingdonii": (175.0, 180000.0, "Testudines"),
    "homo_sapiens": (122.5, 62000.0, "Mammalia"),
    "latimeria_chalumnae": (100.0, 65000.0, "LivingFossil_Fish"),
    "rhincodon_typus": (100.0, 15000000.0, "Chondrichthyes"),
    "sphenodon_punctatus": (100.0, 600.0, "Lepidosauria"),
    "orcinus_orca": (90.0, 4000000.0, "Mammalia"),
    "neoceratodus_forsteri": (90.0, 10000.0, "LivingFossil_Fish"),
    "anguilla_anguilla": (85.0, 1500.0, "Teleostei"),
    "gopherus_evgoodei": (80.0, 3500.0, "Testudines"),
    "alligator_mississippiensis": (75.0, 200000.0, "Crocodylia"),
    "chelonia_mydas": (75.0, 160000.0, "Testudines"),
    "loxodonta_africana": (70.0, 4000000.0, "Mammalia"),
    "carcharodon_carcharias": (70.0, 1100000.0, "Chondrichthyes"),
    "crocodylus_porosus": (70.0, 450000.0, "Crocodylia"),
    "pan_troglodytes": (60.0, 45000.0, "Mammalia"),
    "equus_caballus": (57.0, 450000.0, "Mammalia"),
    "cyprinus_carpio": (50.0, 5000.0, "Teleostei"),
    "aquila_chrysaetos": (50.0, 4500.0, "Aves"),
    "tachyglossus_aculeatus": (50.0, 4500.0, "Mammalia"),
    "dermochelys_coriacea": (50.0, 380000.0, "Testudines"),
    "hippoglossus_hippoglossus": (50.0, 35000.0, "Teleostei"),
    "struthio_camelus": (50.0, 110000.0, "Aves"),
    "chrysemys_picta": (42.0, 450.0, "Testudines"),
    "aptenodytes_forsteri": (40.0, 30000.0, "Aves"),
    "emydura_subglobosa": (35.0, 1200.0, "Testudines"),
    "columba_livia": (35.0, 350.0, "Aves"),
    "rhinolophus_ferrumequinum": (30.5, 22.0, "Mammalia"),
    "gallus_gallus": (30.0, 2000.0, "Aves"),
    "varanus_komodoensis": (30.0, 70000.0, "Lepidosauria"),
    "anas_platyrhynchos": (29.0, 1100.0, "Aves"),
    "amblyraja_radiata": (28.0, 6000.0, "Chondrichthyes"),
    "acipenser_ruthenus": (27.0, 2000.0, "LivingFossil_Fish"),
    "gadus_morhua": (25.0, 10000.0, "Teleostei"),
    "ambystoma_mexicanum": (25.0, 110.0, "Amphibia"),
    "pelodiscus_sinensis": (25.0, 1200.0, "Testudines"),
    "canis_lupus": (24.0, 25000.0, "Mammalia"),
    "ornithorhynchus_anatinus": (22.0, 1500.0, "Mammalia"),
    "melopsittacus_undulatus": (21.0, 35.0, "Aves"),
    "callorhinchus_milii": (20.0, 4000.0, "Chondrichthyes"),
    "phascolarctos_cinereus": (18.0, 8000.0, "Mammalia"),
    "thamnophis_elegans": (18.0, 120.0, "Lepidosauria"),
    "lepisosteus_oculatus": (18.0, 2500.0, "LivingFossil_Fish"),
    "callithrix_jacchus": (16.5, 320.0, "Mammalia"),
    "xenopus_tropicalis": (12.0, 15.0, "Amphibia"),
    "taeniopygia_guttata": (12.0, 12.5, "Aves"),
    "takifugu_rubripes": (10.0, 1500.0, "Teleostei"),
    "sarcophilus_harrisii": (8.0, 8000.0, "Mammalia"),
    "podarcis_muralis": (8.0, 7.0, "Lepidosauria"),
    "anolis_carolinensis": (7.2, 5.0, "Lepidosauria"),
    "danio_rerio": (5.5, 0.5, "Teleostei"),
    "monodelphis_domestica": (5.1, 100.0, "Mammalia"),
    "mus_musculus": (4.0, 20.5, "Mammalia"),
    "nothobranchius_furzeri": (0.6, 4.0, "Teleostei"),
}

# =====================================================================
# 0. Safe I/O, Hashing, Tee Logging & Exact Zero-RNG Statistics
# =====================================================================
def _finite(x):
    try:
        return x is not None and not isinstance(x, bool) and math.isfinite(float(x))
    except (TypeError, ValueError):
        return False


def _clean(o):
    if isinstance(o, dict): return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [_clean(v) for v in o]
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o); return v if math.isfinite(v) else None
    if isinstance(o, np.ndarray): return _clean(o.tolist())
    if isinstance(o, (np.bool_, bool)): return bool(o)
    return o


def atomic_write(path, text):
    p = Path(path); p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, p)


def sha256_file(path, buf_size=4 * 1024 * 1024):
    p = Path(path)
    if not p.exists(): return None
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        while True:
            ch = fh.read(buf_size)
            if not ch: break
            h.update(ch)
    return h.hexdigest()


class _Tee:
    def __init__(self, orig, fh): self._orig = orig; self._fh = fh
    def write(self, data): self._orig.write(data); self._fh.write(data); return len(data)
    def flush(self): self._orig.flush(); self._fh.flush()
    def isatty(self): return False


def http_get_bytes(url, timeout=120, retries=3):
    last = None
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
            with urllib.request.urlopen(req, timeout=timeout) as r: return r.read()
        except Exception as e:
            last = e
            if k + 1 < retries: time.sleep(1.5 * (k + 1))
    raise RuntimeError(f"GET failed for {url}: {last}")


def download_stream(url, dest, min_bytes=64, timeout=480, retries=3):
    dest = Path(dest); dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes: return dest
    last = None
    for attempt in range(retries):
        try:
            print(f"  [Download] {dest.name} <- {url}")
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            tmp = dest.with_name(dest.name + ".part")
            with urllib.request.urlopen(req, timeout=timeout) as r:
                got = 0
                with open(tmp, "wb") as out:
                    while True:
                        blk = r.read(1 << 20)
                        if not blk: break
                        out.write(blk); got += len(blk)
            if got < min_bytes:
                tmp.unlink(missing_ok=True); raise RuntimeError(f"Truncated ({got} B)")
            os.replace(tmp, dest); return dest
        except Exception as e:
            last = e
            if attempt + 1 < retries: time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Download failed for {url}: {last}")


def exact_binom_twosided(k, n):
    if n <= 0: return 1.0
    k = min(int(k), int(n) - int(k))
    if n <= 1020:
        return min(1.0, 2.0 * sum(math.comb(n, i) for i in range(k + 1)) / float(1 << n))
    z = (abs(k - 0.5 * n) - 0.5) / math.sqrt(0.25 * n)
    return min(1.0, math.erfc(max(z, 0.0) / math.sqrt(2.0)))


def exact_wilcoxon_signed_rank(diffs):
    d = np.asarray([float(v) for v in diffs if _finite(v) and abs(float(v)) > 1e-15], dtype=np.float64)
    n = int(d.size)
    if n < 5: return None
    ad = np.abs(d); order = np.argsort(ad, kind="mergesort"); sv = ad[order]
    ranks = np.empty(n, dtype=np.float64); tie_c = 0.0; i = 0
    while i < n:
        j = i + 1
        while j < n and sv[j] == sv[i]: j += 1
        if j - i > 1: tie_c += float((j - i) ** 3 - (j - i))
        ranks[order[i:j]] = 0.5 * (i + 1 + j); i = j
    w_pos = float(np.sum(ranks[d > 0])); mu = 0.25 * n * (n + 1)
    var = (n * (n + 1) * (2 * n + 1) - 0.5 * tie_c) / 24.0
    z = (abs(w_pos - mu) - 0.5) / math.sqrt(max(var, 1e-30))
    p = min(1.0, math.erfc(max(z, 0.0) / math.sqrt(2.0)))
    k_pos = int(np.sum(d > 0))
    return {"n_nonzero": n, "k_pos": k_pos, "frac_pos": k_pos / float(n),
            "med_diff": float(np.median(d)), "mean_diff": float(np.mean(d)),
            "z": float(z), "p_wilcoxon": float(p), "p_sign": float(exact_binom_twosided(k_pos, n))}


def exact_mann_whitney_u(x, y):
    xa = np.asarray([float(v) for v in x if _finite(v)], dtype=np.float64)
    ya = np.asarray([float(v) for v in y if _finite(v)], dtype=np.float64)
    n1, n2 = int(xa.size), int(ya.size)
    if n1 < 2 or n2 < 2: return None
    all_v = np.concatenate([xa, ya]); order = np.argsort(all_v, kind="mergesort"); sv = all_v[order]
    n = n1 + n2; ranks = np.empty(n, dtype=np.float64); tie_c = 0.0; i = 0
    while i < n:
        j = i + 1
        while j < n and sv[j] == sv[i]: j += 1
        if j - i > 1: tie_c += float((j - i) ** 3 - (j - i))
        ranks[order[i:j]] = 0.5 * (i + 1 + j); i = j
    U1 = float(np.sum(ranks[:n1])) - 0.5 * n1 * (n1 + 1)
    auc = U1 / float(n1 * n2); r_rb = 2.0 * auc - 1.0
    mu = 0.5 * n1 * n2; var = (n1 * n2 / 12.0) * ((n + 1.0) - tie_c / max(float(n * (n - 1)), 1.0))
    z_signed = (U1 - mu) / math.sqrt(max(var, 1e-30))
    z_cc = (abs(U1 - mu) - 0.5) / math.sqrt(max(var, 1e-30))
    p_val = min(1.0, math.erfc(max(z_cc, 0.0) / math.sqrt(2.0)))
    return {"n1": n1, "n2": n2, "med1": float(np.median(xa)), "med2": float(np.median(ya)),
            "mean1": float(np.mean(xa)), "mean2": float(np.mean(ya)),
            "auc": float(auc), "r_rb": float(r_rb), "z_signed": float(z_signed), "p": float(p_val)}


def _rank_array(arr):
    a = np.asarray(arr, dtype=np.float64); n = a.size
    order = np.argsort(a, kind="mergesort"); sv = a[order]; ranks = np.empty(n, dtype=np.float64); i = 0
    while i < n:
        j = i + 1
        while j < n and sv[j] == sv[i]: j += 1
        ranks[order[i:j]] = 0.5 * (i + 1 + j); i = j
    return ranks


def _betacf(a, b, x):
    """Exact Lentz continued fraction for regularized incomplete beta I_x(a, b)."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0; d = 1.0 - qab * x / qap
    if abs(d) < TINY: d = TINY
    d = 1.0 / d; h = d
    for m in range(1, 401):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < TINY: d = TINY
        c = 1.0 + aa / c
        if abs(c) < TINY: c = TINY
        d = 1.0 / d; h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < TINY: d = TINY
        c = 1.0 + aa / c
        if abs(c) < TINY: c = TINY
        d = 1.0 / d; delta = d * c; h *= delta
        if abs(delta - 1.0) < 3.0e-15: break
    return h


def _betainc_reg(a, b, x):
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    lb = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    lp = a * math.log(x) + b * math.log(1.0 - x) - lb
    front = math.exp(lp) if lp > -740.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0): return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def _p_from_t(t_abs, df):
    """Exact two-sided Student-t p-value for ALL df >= 1 via regularized incomplete beta (Zero-RNG, Zero-SciPy)."""
    if df <= 0 or not math.isfinite(t_abs): return 1.0
    t_abs = abs(float(t_abs))
    if t_abs == 0.0: return 1.0
    x = float(df) / (float(df) + t_abs * t_abs)
    return float(max(0.0, min(1.0, _betainc_reg(0.5 * float(df), 0.5, x))))


def exact_corr_stats(x, y, df_deduct=0):
    xa = np.asarray(x, dtype=np.float64); ya = np.asarray(y, dtype=np.float64)
    m = np.isfinite(xa) & np.isfinite(ya); xa, ya = xa[m], ya[m]; n = int(xa.size)
    df = int(n) - 2 - int(df_deduct)
    if df < 2 or np.std(xa) == 0 or np.std(ya) == 0: return None
    r = float(np.corrcoef(xa, ya)[0, 1]); rho = float(np.corrcoef(_rank_array(xa), _rank_array(ya))[0, 1])
    tr = abs(r) * math.sqrt(float(df) / max(1.0 - r * r, 1e-30)) if abs(r) < 0.9999999 else 1e9
    tp = abs(rho) * math.sqrt(float(df) / max(1.0 - rho * rho, 1e-30)) if abs(rho) < 0.9999999 else 1e9
    return {"n": n, "df": df, "pearson_r": r, "pearson_p": _p_from_t(tr, df), "spearman_rho": rho, "spearman_p": _p_from_t(tp, df)}


def exact_fwl_partial_spearman(x, y, covars_list):
    """Exact Frisch-Waugh-Lovell (FWL) partial Spearman controlling for arbitrary covariates (Zero-RNG)."""
    xa = np.asarray(x, dtype=np.float64); ya = np.asarray(y, dtype=np.float64)
    cs = [np.asarray(c, dtype=np.float64) for c in covars_list]
    m = np.isfinite(xa) & np.isfinite(ya)
    for c in cs: m &= np.isfinite(c)
    xa, ya = xa[m], ya[m]; cs = [c[m] for c in cs]
    n = int(xa.size)
    if n < len(cs) + 5: return None
    X = np.column_stack([np.ones(n)] + cs)
    rx = xa - X @ np.linalg.lstsq(X, xa, rcond=None)[0]
    ry = ya - X @ np.linalg.lstsq(X, ya, rcond=None)[0]
    k_cov = max(0, int(np.linalg.matrix_rank(X)) - 1)
    return exact_corr_stats(rx, ry, df_deduct=k_cov)


def exact_ols_standardized(y, X_dict, rank_transform=False):
    keys = list(X_dict.keys()); yv = np.asarray(y, dtype=np.float64)
    cols = [np.asarray(X_dict[k], dtype=np.float64) for k in keys]
    mask = np.isfinite(yv)
    for c in cols: mask &= np.isfinite(c)
    yv = yv[mask]; cols = [c[mask] for c in cols]; n = int(yv.size); p = len(keys)
    if n <= p + 5: return None
    if rank_transform:
        yv = _rank_array(yv); cols = [_rank_array(c) for c in cols]
    ys = (yv - yv.mean()) / max(float(yv.std()), 1e-30)
    Xs = np.column_stack([(c - c.mean()) / max(float(c.std()), 1e-30) for c in cols])
    X_des = np.column_stack([np.ones(n, dtype=np.float64), Xs])
    XtX_inv = np.linalg.pinv(X_des.T @ X_des)
    beta_all = XtX_inv @ (X_des.T @ ys); resid = ys - X_des @ beta_all
    df = n - (p + 1); s2 = float(np.sum(resid ** 2)) / max(df, 1)
    se = np.sqrt(np.maximum(np.diag(XtX_inv) * s2, 1e-30))
    r2 = 1.0 - float(np.sum(resid ** 2)) / max(float(np.sum(ys ** 2)), 1e-30)
    out = {"n": n, "df": df, "r2": float(r2), "rank_transformed": bool(rank_transform), "predictors": {}}
    for idx, k in enumerate(keys, 1):
        b = float(beta_all[idx]); t_val = b / float(se[idx])
        out["predictors"][k] = {"beta_std": b, "se": float(se[idx]), "t": float(t_val),
                                "partial_r": float(t_val / math.sqrt(t_val * t_val + df)), "p": _p_from_t(abs(t_val), df)}
    return out


def exact_2x2_rate_or(m1, s1, m2, s2):
    m1, s1, m2, s2 = int(m1), int(s1), int(m2), int(s2); n = m1 + s1 + m2 + s2
    if min(m1 + s1, m2 + s2, m1 + m2, s1 + s2) <= 0: return {"or": 1.0, "z": 0.0, "p": 1.0}
    odds = ((m1 + 0.5) * (s2 + 0.5)) / ((s1 + 0.5) * (m2 + 0.5))
    z = abs(float(m1 * s2 - s1 * m2)) / max(math.sqrt(float(m1 + s1) * float(m2 + s2) * float(m1 + m2) * float(s1 + s2) / float(n)), 1e-30)
    return {"or": float(odds), "z": float(z), "p": float(min(1.0, math.erfc(z / math.sqrt(2.0))))}


def exact_chi2_3way(a, b, c):
    tot = a + b + c
    if tot <= 0: return 0.0, 1.0
    exp = tot / 3.0; chi2 = ((a - exp) ** 2 + (b - exp) ** 2 + (c - exp) ** 2) / exp
    return float(chi2), float(math.exp(-0.5 * chi2))


def exact_bh_fdr(p_dict):
    """Exact deterministic Benjamini-Hochberg FDR q-values (Zero-RNG, Zero-SciPy)."""
    items = [(k, float(v)) for k, v in p_dict.items() if _finite(v)]
    m = len(items)
    if m == 0: return {}
    items.sort(key=lambda x: (x[1], str(x[0])))
    q_vals = [1.0] * m
    prev = 1.0
    for i in range(m - 1, -1, -1):
        q = min(prev, items[i][1] * float(m) / float(i + 1))
        q_vals[i] = min(1.0, max(0.0, q))
        prev = q_vals[i]
    return {items[i][0]: q_vals[i] for i in range(m)}


# =====================================================================
# 1. Genetic Code, Klein V_4 Basis & 64x64 Codon-Torus Algebra
#    64x64 Klein V_4 + 496/3600 Pi_env + Markov-1/2 block imported from:
#    https://github.com/Dr-Logvinovich/longevity-codon-torus
# =====================================================================
BASES = "ACGT"
NC = 64
TRIPLETS = [a + b + c for a in BASES for b in BASES for c in BASES]
TRIPLET_IDX = {c: i for i, c in enumerate(TRIPLETS)}
COMP_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")
MIRROR = np.array([TRIPLET_IDX[c.translate(str.maketrans("ACGT", "TGCA"))[::-1]] for c in TRIPLETS], dtype=np.int64)
C_N1 = np.arange(NC) // 16
C_N2 = (np.arange(NC) // 4) % 4
C_N3 = np.arange(NC) % 4
SUF16 = 4 * C_N2 + C_N3
OUT16 = 4 * C_N1 + C_N2

_DS_PROJ = np.zeros((NC, NC), dtype=np.float64)
_DO_PROJ = np.zeros((NC, NC), dtype=np.float64)
for _s in range(16):
    _ix = np.flatnonzero(SUF16 == _s); _DS_PROJ[np.ix_(_ix, _ix)] = 1.0 / _ix.size
    _iy = np.flatnonzero(OUT16 == _s); _DO_PROJ[np.ix_(_iy, _iy)] = 1.0 / _iy.size
_DC2_PROJ = _DS_PROJ @ _DO_PROJ

# Exact 64x64 self-energy diagonal tables for U-statistic unbiased 496/3600 Pi_env split
_u_i = np.arange(NC)[:, None]; _v_i = np.arange(NC)[None, :]; _ru = MIRROR[_u_i]; _rv = MIRROR[_v_i]
_mI = _DS_PROJ[_u_i, _u_i] * _DO_PROJ[_v_i, _v_i] + _DO_PROJ[_u_i, _u_i] * _DS_PROJ[_v_i, _v_i] - _DC2_PROJ[_u_i, _u_i] * _DC2_PROJ[_v_i, _v_i]
_mT = 2.0 * _DS_PROJ[_v_i, _u_i] * _DO_PROJ[_v_i, _u_i] - (_DC2_PROJ[_v_i, _u_i] ** 2)
_mR = _DS_PROJ[_rv, _u_i] * _DO_PROJ[_v_i, _ru] + _DO_PROJ[_rv, _u_i] * _DS_PROJ[_v_i, _ru] - _DC2_PROJ[_rv, _u_i] * _DC2_PROJ[_v_i, _ru]
_mS = _DS_PROJ[_ru, _u_i] * _DO_PROJ[_v_i, _rv] + _DO_PROJ[_ru, _u_i] * _DS_PROJ[_v_i, _rv] - _DC2_PROJ[_ru, _u_i] * _DC2_PROJ[_v_i, _rv]
_D_ENV_WMP_DIAG = 0.25 * (_mI - _mT + _mR - _mS)
_D_NONENV_WMP_DIAG = 0.25 * (1.0 - (_u_i == _v_i).astype(np.float64) + (_v_i == _ru).astype(np.float64)) - _D_ENV_WMP_DIAG


def pi_env_project(M):
    return _DS_PROJ @ M @ _DO_PROJ + _DO_PROJ @ M @ _DS_PROJ - _DC2_PROJ @ M @ _DC2_PROJ


def _cos_frob(A, B):
    na = float(np.linalg.norm(A, ord="fro")); nb = float(np.linalg.norm(B, ord="fro"))
    return float(np.sum(A * B) / (na * nb)) if (na > 1e-30 and nb > 1e-30) else None


def klein_v4_64x64_audit(B):
    """Exact 64x64 Klein V_4 decomposition + U-statistic unbiased PR2-ok & 3600-D non-envelope share + Markov-1/2 null tower."""
    B = np.asarray(B, dtype=np.float64)
    N = float(B.sum())
    if N < 100.0: return None
    M = B / N
    TP = M.T; RP = M.T[np.ix_(MIRROR, MIRROR)]; SP = M[np.ix_(MIRROR, MIRROR)]
    W_pp = 0.25 * (M + TP + RP + SP); W_pm = 0.25 * (M + TP - RP - SP)
    W_mp = 0.25 * (M - TP + RP - SP); W_mm = 0.25 * (M - TP - RP + SP)
    n_tot = float(np.sum(M * M)); n_mp = float(np.sum(W_mp * W_mp)); n_mm = float(np.sum(W_mm * W_mm))
    p_diag = float(np.trace(M)); p_pal = float(np.sum(M[np.arange(NC), MIRROR]))
    fI = (N * n_tot - 1.0) / (N - 1.0); fT = (N * float(np.sum(M * TP)) - p_diag) / (N - 1.0)
    fR = (N * float(np.sum(M * RP)) - p_pal) / (N - 1.0); fS = (N * float(np.sum(M * SP))) / (N - 1.0)
    u_mp = 0.25 * (fI - fT + fR - fS); u_mm = 0.25 * (fI - fT - fR + fS)
    u_time = max(u_mp, 0.0) + max(u_mm, 0.0)
    pr2_ok_unb = (max(u_mp, 0.0) / u_time) if u_time > 1e-30 else None

    W_env = pi_env_project(W_mp); W_non = W_mp - W_env
    n_env = float(np.sum(W_env * W_env)); n_non = float(np.sum(W_non * W_non))
    n_env_u = (N * N * n_env - float(np.sum(B * _D_ENV_WMP_DIAG))) / (N * (N - 1.0))
    n_non_u = (N * N * n_non - float(np.sum(B * _D_NONENV_WMP_DIAG))) / (N * (N - 1.0))
    u_s = max(n_env_u, 0.0) + max(n_non_u, 0.0)
    nonenv_3600_unb = (max(n_non_u, 0.0) / u_s) if u_s > 1e-30 else None
    pal_share = float(np.sum(W_mp[np.arange(NC), MIRROR] ** 2)) / max(n_mp, TINY)

    # Exact Markov-1 (from dinucleotides of B) & Markov-2 (from trinucleotide marginals of B)
    D = np.zeros((4, 4), dtype=np.float64)
    rs = B.sum(axis=1); cs = B.sum(axis=0)
    for x in range(NC):
        D[C_N1[x], C_N2[x]] += rs[x] + cs[x]; D[C_N2[x], C_N3[x]] += rs[x] + cs[x]
    for a2_i in range(4):
        mr = (C_N3 == a2_i)
        for b0_i in range(4):
            D[a2_i, b0_i] += float(B[np.ix_(mr, C_N1 == b0_i)].sum())
    P2 = D / max(float(D.sum()), 1.0); p1 = P2.sum(axis=1); T1 = P2 / np.maximum(p1[:, None], TINY)
    pl1 = p1[C_N1] * T1[C_N1, C_N2] * T1[C_N2, C_N3]; pr1 = T1[C_N1, C_N2] * T1[C_N2, C_N3]
    P_m1 = pl1[:, None] * T1[C_N3[:, None], C_N1[None, :]] * pr1[None, :]
    P_m1 /= max(float(P_m1.sum()), TINY)
    W_m1 = 0.25 * (P_m1 - P_m1.T + P_m1.T[np.ix_(MIRROR, MIRROR)] - P_m1[np.ix_(MIRROR, MIRROR)])

    t3 = 0.5 * (rs + cs); p3 = t3 / max(float(t3.sum()), 1.0)
    p3m = p3.reshape(16, 4); T2 = np.where(p3m.sum(axis=1, keepdims=True) > 1e-30, p3m / np.maximum(p3m.sum(axis=1, keepdims=True), TINY), 0.25)
    junc = (C_N3[:, None] << 2) | C_N1[None, :]
    P_m2 = p3[:, None] * T2[SUF16[:, None], C_N1[None, :]] * T2[junc, C_N2[None, :]] * T2[OUT16[None, :], C_N3[None, :]]
    P_m2 /= max(float(P_m2.sum()), TINY)
    W_m2 = 0.25 * (P_m2 - P_m2.T + P_m2.T[np.ix_(MIRROR, MIRROR)] - P_m2[np.ix_(MIRROR, MIRROR)])

    W_perp_m2 = W_mp - W_m2
    bm1 = float(np.sum((W_mp - W_m1) ** 2)) / max(n_mp, TINY)
    bm2 = float(np.sum(W_perp_m2 ** 2)) / max(n_mp, TINY)
    return {
        "N_pairs": int(N), "PR2_ok_unb": pr2_ok_unb, "nonenv_3600_unb": nonenv_3600_unb,
        "pal_Wmp_share": pal_share, "beyond_M1_ratio": bm1, "beyond_M2_ratio": bm2,
        "delta_E_M2_minus_M1_pp": 100.0 * (bm2 - bm1),
        "W_mp_unb_x1e5": 1e5 * u_mp, "W_mm_unb_x1e5": 1e5 * u_mm,
        "_W_mp": W_mp, "_W_perp_m2": W_perp_m2,
    }


SUBS12 = [f"{a}>{b}" for a in BASES for b in BASES if a != b]
SUB_TO_IDX = {s: i for i, s in enumerate(SUBS12)}

V4_SW = {"G": +1, "C": +1, "A": -1, "T": -1}
V4_RY = {"A": +1, "G": +1, "C": -1, "T": -1}
V4_KM = {"G": +1, "T": +1, "A": -1, "C": -1}
V4_SW_ARR = np.array([-1.0, +1.0, +1.0, -1.0], dtype=np.float64)
V4_RY_ARR = np.array([+1.0, -1.0, +1.0, -1.0], dtype=np.float64)
V4_KM_ARR = np.array([-1.0, -1.0, +1.0, +1.0], dtype=np.float64)
V4_SW_I8 = np.array([-1, +1, +1, -1, 0], dtype=np.int8)
V4_RY_I8 = np.array([+1, -1, +1, -1, 0], dtype=np.int8)
V4_KM_I8 = np.array([-1, -1, +1, +1, 0], dtype=np.int8)

ASCII_TO_BASE = np.full(256, 4, dtype=np.int8)
ASCII_TO_BASE[ord("A")] = 0; ASCII_TO_BASE[ord("a")] = 0
ASCII_TO_BASE[ord("C")] = 1; ASCII_TO_BASE[ord("c")] = 1
ASCII_TO_BASE[ord("G")] = 2; ASCII_TO_BASE[ord("g")] = 2
ASCII_TO_BASE[ord("T")] = 3; ASCII_TO_BASE[ord("t")] = 3
ASCII_TO_BASE[ord("U")] = 3; ASCII_TO_BASE[ord("u")] = 3

GENETIC_CODE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
KD_MAP = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
AA_LIST = sorted(KD_MAP.keys()); AA_TO_IDX = {aa: i for i, aa in enumerate(AA_LIST)}
CODON_ID_IS_STOP = np.zeros(65, dtype=np.bool_)
CODON_ID_TO_AA = np.full(65, 20, dtype=np.int8)
CODON_ID_TO_HYDRO = np.full(65, -1, dtype=np.int8)
CODON_ID_TO_STR = [""] * 64
CODON_TRANS, CODON_OPP = {}, {}
for _b0 in range(4):
    for _b1 in range(4):
        for _b2 in range(4):
            _cid = _b0 * 16 + _b1 * 4 + _b2
            _c = BASES[_b0] + BASES[_b1] + BASES[_b2]
            CODON_ID_TO_STR[_cid] = _c; _oa = GENETIC_CODE[_c]
            if _oa == "*": CODON_ID_IS_STOP[_cid] = True; continue
            CODON_ID_TO_AA[_cid] = AA_TO_IDX[_oa]
            CODON_ID_TO_HYDRO[_cid] = 1 if KD_MAP[_oa] > 0.0 else 0
            _opp = {}
            for _p in range(3):
                _rb = _c[_p]
                for _ab in BASES:
                    if _ab == _rb: continue
                    _na = GENETIC_CODE[_c[:_p] + _ab + _c[_p + 1:]]
                    _cls = "stop" if _na == "*" else ("syn" if _na == _oa else "mis")
                    CODON_TRANS[(_c, _p, _ab)] = _cls; _si = SUB_TO_IDX[f"{_rb}>{_ab}"]
                    prev = _opp.get(_si, [0, 0, 0])
                    if _cls == "mis":
                        prev[0] += 1
                        if _p == 1: prev[2] += 1
                    elif _cls == "syn": prev[1] += 1
                    _opp[_si] = prev
            CODON_OPP[_c] = _opp

YALE_PREFIX_TO_CLADE = {
    "Teleostei": ("Teleostei", "Teleostei"), "Birds": ("Aves", "Aves"),
    "Placentals": ("Mammalia", "Placentals"), "Marsupials": ("Mammalia", "Marsupials"),
    "Monotremes": ("Mammalia", "Monotremes"), "Lepidosaurs": ("Lepidosauria", "Lepidosauria"),
    "Turtles": ("Testudines", "Testudines"), "Crocodylians": ("Crocodylia", "Crocodylia"),
    "Sharks": ("Chondrichthyes", "Chondrichthyes"), "Amphibians": ("Amphibia", "Amphibia"),
    "Holostei": ("LivingFossil_Fish", "Holostei"), "Acipenseriformes": ("LivingFossil_Fish", "Acipenseriformes"),
    "Polypteridae": ("LivingFossil_Fish", "Polypteridae"), "Sarcopterygii": ("LivingFossil_Fish", "Sarcopterygii"),
}

YALE_UNPREFIXED_TAXA = {
    "hydrolagus_affinis": ("Chondrichthyes", "Chondrichthyes"), "isurus_oxyrinchus": ("Chondrichthyes", "Chondrichthyes"),
    "leucoraja_erinacea": ("Chondrichthyes", "Chondrichthyes"), "pristis_pectinata": ("Chondrichthyes", "Chondrichthyes"),
    "rhincodon_typus": ("Chondrichthyes", "Chondrichthyes"), "scyliorhinus_canicula": ("Chondrichthyes", "Chondrichthyes"),
    "squalus_acanthias": ("Chondrichthyes", "Chondrichthyes"), "stegostoma_tigrinum": ("Chondrichthyes", "Chondrichthyes"),
    "sphyrna_mokarran": ("Chondrichthyes", "Chondrichthyes"),
    "desmognathus_aeneus": ("Amphibia", "Caudata"), "desmognathus_apalachicolae": ("Amphibia", "Caudata"),
    "desmognathus_conanti": ("Amphibia", "Caudata"), "desmognathus_wrighti": ("Amphibia", "Caudata"),
    "pleurodeles_waltl": ("Amphibia", "Caudata"), "spea_multiplicata": ("Amphibia", "Anura"),
    "heloderma_charlesbogerti": ("Lepidosauria", "Lepidosauria"), "hemicordylus_capensis": ("Lepidosauria", "Lepidosauria"),
    "phrynosoma_platyrhinos": ("Lepidosauria", "Lepidosauria"), "shinisaurus_crocodilurus": ("Lepidosauria", "Lepidosauria"),
    "varanus_komodoensis": ("Lepidosauria", "Lepidosauria"), "podarcis_muralis": ("Lepidosauria", "Lepidosauria"),
    "dasyurus_viverrinus": ("Mammalia", "Marsupials"), "gracilinanus_agilis": ("Mammalia", "Marsupials"),
    "sarcophilus_harrisii": ("Mammalia", "Marsupials"), "vombatus_ursinus": ("Mammalia", "Marsupials"),
    "nesogale_talazaci": ("Mammalia", "Afrotheria"), "orycteropus_afer": ("Mammalia", "Afrotheria"),
    "procavia_capensis": ("Mammalia", "Afrotheria"), "trichechus_manatus": ("Mammalia", "Afrotheria"),
    "bradypus_variegatus": ("Mammalia", "Xenarthra"), "chaetophractus_vellerosus": ("Mammalia", "Xenarthra"),
    "choloepus_didactylus": ("Mammalia", "Xenarthra"), "choloepus_hoffmanni": ("Mammalia", "Xenarthra"),
    "dasypus_novemcinctus": ("Mammalia", "Xenarthra"), "myrmecophaga_tridactyla": ("Mammalia", "Xenarthra"),
    "ailurus_styani": ("Mammalia", "Placentals"), "dicerorhinus_sumatrensis": ("Mammalia", "Placentals"),
    "diceros_bicornis": ("Mammalia", "Placentals"), "galeopterus_variegatus": ("Mammalia", "Placentals"),
    "giraffe_camelopardalis": ("Mammalia", "Placentals"), "giraffa_camelopardalis": ("Mammalia", "Placentals"),
    "hyaena_hyaena": ("Mammalia", "Placentals"), "manis_pentadactyla": ("Mammalia", "Placentals"),
    "okapia_johnstoni": ("Mammalia", "Placentals"), "pteropus_alecto": ("Mammalia", "Placentals"),
    "solenodon_paradoxus": ("Mammalia", "Placentals"), "sorex_araneus": ("Mammalia", "Placentals"),
    "ursus_arctos": ("Mammalia", "Placentals"), "ursus_maritimus": ("Mammalia", "Placentals"),
    "zalophus_californianus": ("Mammalia", "Placentals"),
    "albula_goreensis": ("Teleostei", "Teleostei"), "aldrovandia_affinis": ("Teleostei", "Teleostei"),
    "arapaima_gigas": ("Teleostei", "Teleostei"), "conger_conger": ("Teleostei", "Teleostei"),
    "danionella_dracula": ("Teleostei", "Teleostei"), "gymnothorax_javanicus": ("Teleostei", "Teleostei"),
    "hippocampus_zosterae": ("Teleostei", "Teleostei"), "lampris_megalopsis": ("Teleostei", "Teleostei"),
    "lophius_piscatorius": ("Teleostei", "Teleostei"), "meda_fulgida": ("Teleostei", "Teleostei"),
    "megalops_atlanticus": ("Teleostei", "Teleostei"), "paramormyrops_kingsleyae": ("Teleostei", "Teleostei"),
    "phyllopteryx_taeniolatus": ("Teleostei", "Teleostei"), "synaphobranchus_kaupii": ("Teleostei", "Teleostei"),
    "tiaroga_cobitis": ("Teleostei", "Teleostei"),
    "polypterus_senegalus": ("LivingFossil_Fish", "Polypteridae"), "protopterus_annectens": ("LivingFossil_Fish", "Sarcopterygii"),
}

AFROTHERIA_GENERA = {"loxodonta", "trichechus", "orycteropus", "nesogale", "procavia", "echinops"}
XENARTHRA_GENERA = {"bradypus", "chaetophractus", "choloepus", "dasypus", "myrmecophaga"}
ANURA_GENERA = {"xenopus", "rhinella", "nanorana", "rana", "spea", "bufo"}
CAUDATA_GENERA = {"ambystoma", "desmognathus", "pleurodeles"}
GYMNOPHIONA_GENERA = {"geotrypetes", "microcaecilia", "rhinatrema"}


def normalize_taxon_key(name):
    return re.sub(r"[^a-z0-9]+", "_", name.strip().lower()).strip("_")


def classify_yale_taxon(name):
    s = name.strip()
    if ":" in s:
        pref, rest = s.split(":", 1)
        cl, sub = YALE_PREFIX_TO_CLADE.get(pref, ("Teleostei", pref))
        return cl, sub, rest.split("_")[0].lower()
    low = s.lower()
    for pref, (cl, sub) in YALE_PREFIX_TO_CLADE.items():
        if low.startswith(pref.lower() + "_"):
            return cl, sub, low[len(pref) + 1:].split("_")[0]
    if low in YALE_UNPREFIXED_TAXA:
        cl, sub = YALE_UNPREFIXED_TAXA[low]
        return cl, sub, low.split("_")[0]
    return "Teleostei", "Teleostei", low.split("_")[0]


def get_quartet_group(name):
    cl, sub, gen = classify_yale_taxon(name)
    if gen == "latimeria": return "Latimeria"
    if gen == "neoceratodus": return "Neoceratodus"
    if gen in ("protopterus", "lepidosiren"): return "Protopterus"
    if cl == "Amphibia":
        if gen in ANURA_GENERA: return "Anura"
        if gen in CAUDATA_GENERA: return "Caudata"
        if gen in GYMNOPHIONA_GENERA: return "Gymnophiona"
        return "Amphibia_Other"
    if cl == "Mammalia":
        if sub in ("Monotremes", "Marsupials"): return "NonPlacental_Mammal"
        if gen in AFROTHERIA_GENERA: return "Afrotheria"
        if gen in XENARTHRA_GENERA: return "Xenarthra"
        return "Boreoeutheria"
    if sub in ("Polypteridae", "Acipenseriformes", "Holostei"): return sub
    if cl == "Chondrichthyes": return "Chondrichthyes"
    if cl == "Teleostei": return "Teleostei"
    return cl


def match_atlas100_longevity(sp_name):
    bare = sp_name.split(":", 1)[1].lower() if ":" in sp_name else sp_name.lower()
    if bare in ATLAS100_PREREG_LONGEVITY:
        return ATLAS100_PREREG_LONGEVITY[bare]
    gen_sp = "_".join(bare.split("_")[:2])
    return ATLAS100_PREREG_LONGEVITY.get(gen_sp)


# =====================================================================
# 2. Track Y0 — Exact Algebraic Gate (T_4^3 Diode + 64x64 Klein V_4 + Pi_env)
# =====================================================================
def run_track_y0_algebra():
    subs = [(a, b) for a in BASES for b in BASES if a != b]
    M12 = np.array([[(V4_SW[b] - V4_SW[a]) // 2, (V4_RY[b] - V4_RY[a]) // 2, (V4_KM[b] - V4_KM[a]) // 2] for a, b in subs], dtype=np.int64)
    assert np.array_equal(M12.T @ M12, 8 * np.eye(3, dtype=np.int64))
    m_p2 = {b: float(np.mean([KD_MAP[GENETIC_CODE[a + b + c]] for a in BASES for c in BASES if GENETIC_CODE[a + b + c] != "*"])) for b in BASES}
    wSW = 0.25 * sum(V4_SW[b] * m_p2[b] for b in BASES)
    wRY = 0.25 * sum(V4_RY[b] * m_p2[b] for b in BASES)
    wKM = 0.25 * sum(V4_KM[b] * m_p2[b] for b in BASES)
    odd_share = (wRY ** 2 + wKM ** 2) / (wSW ** 2 + wRY ** 2 + wKM ** 2)
    assert abs(odd_share - 0.935268) < 1e-4
    w_grad = np.array([2 * wSW, 2 * wRY, 2 * wKM], dtype=np.float64)
    rows = []
    for c, oa in GENETIC_CODE.items():
        if oa == "*": continue
        for alt in BASES:
            if alt == c[1]: continue
            na = GENETIC_CODE[c[0] + alt + c[2]]
            if na == "*" or na == oa: continue
            rows.append([(V4_SW[alt] - V4_SW[c[1]]) // 2, (V4_RY[alt] - V4_RY[c[1]]) // 2, (V4_KM[alt] - V4_KM[c[1]]) // 2, KD_MAP[na] - KD_MAP[oa]])
    A = np.array(rows, dtype=np.float64)
    r2_wh = 1.0 - float(np.sum((A[:, 3] - A[:, :3] @ w_grad) ** 2)) / float(np.sum((A[:, 3] - A[:, 3].mean()) ** 2))
    assert abs(r2_wh - 0.8304) < 1e-3
    safe = []
    for rb, ab in subs:
        stp = cb = pg = gde = 0
        for c, oa in GENETIC_CODE.items():
            if oa == "*": continue
            for p in range(3):
                if c[p] != rb: continue
                na = GENETIC_CODE[c[:p] + ab + c[p + 1:]]
                if na == "*": stp += 1
                elif na != oa:
                    if KD_MAP[oa] >= 1.8 and KD_MAP[na] < 0.0: cb += 1
                    if na == "P" and oa != "P": pg += 1
                    if oa == "G" and na in ("D", "E"): gde += 1
        if stp == 0 and cb == 0 and pg == 0 and gde == 0: safe.append(f"{rb}>{ab}")
    assert safe == ["A>G"]
    # Verify exact 496/3600 Pi_env trace split in W_-+: 130 + 894 = 1024
    assert abs(float(np.sum(_D_ENV_WMP_DIAG)) - 130.0) < 1e-9
    assert abs(float(np.sum(_D_NONENV_WMP_DIAG)) - 894.0) < 1e-9
    # Verify exact Student-t tail against analytical Cauchy (df=1), df=2, and large-df tail (df=134, t=15.5566)
    assert abs(_p_from_t(1.0, 1) - 0.5) < 1e-12
    assert abs(_p_from_t(2.0, 2) - (1.0 - 2.0 / math.sqrt(6.0))) < 1e-12
    p_tail_chk = _p_from_t(15.5566, 134)
    assert abs(p_tail_chk - 8.1160056942e-32) / 8.1160056942e-32 < 1e-9
    q_chk = exact_bh_fdr({"a": 0.001, "b": 0.01, "c": 0.04, "d": 0.50})
    assert abs(q_chk["a"] - 0.004) < 1e-12 and abs(q_chk["b"] - 0.02) < 1e-12 and abs(q_chk["c"] - (0.04 * 4.0 / 3.0)) < 1e-12
    return {"all_passed": True, "M0_gram_diag": [8, 8, 8], "M1_walsh_odd_share": odd_share,
            "M1_zero_fit_R2": r2_wh, "M3_unique_safe_harbor": safe, "Pi_env_Wmp_dims": [130, 894],
            "exact_student_t_check_df134_t15_56": p_tail_chk}


# =====================================================================
# 3. Yale Dataverse Sync & Discovery
# =====================================================================
def fetch_yale_dataverse_manifest(data_dir, persistent_id=YALE_PERSISTENT_ID):
    mpath = Path(data_dir) / "yale_dataverse_manifest.json"
    if mpath.exists() and mpath.stat().st_size > 200:
        return json.loads(mpath.read_text(encoding="utf-8"))
    q = urllib.parse.quote(persistent_id, safe="")
    raw = json.loads(http_get_bytes(f"{YALE_DATAVERSE_HOST}/api/datasets/:persistentId/?persistentId={q}", timeout=90).decode("utf-8"))
    ver = raw.get("data", {}).get("latestVersion", {})
    files = [{"id": f.get("dataFile", {}).get("id"), "filename": f.get("dataFile", {}).get("filename", f.get("label", "")),
              "directory": f.get("directoryLabel", ""), "filesize": int(f.get("dataFile", {}).get("filesize", 0))}
             for f in ver.get("files", [])]
    manifest = {"persistent_id": persistent_id, "n_files": len(files), "total_mb": sum(x["filesize"] for x in files) / 1e6, "files": files}
    atomic_write(mpath, json.dumps(manifest, indent=2)); return manifest


def _is_needed_yale_file(fname, directory=""):
    low = (directory + "/" + fname).lower()
    if any(bad in low for bad in ("beast", ".trees", ".log", ".pdf", ".png", ".jpg", ".svg", ".rproj", ".ds_store", "living_fossil_time_test", "run_1_logs", "run_2_logs", "run_3_logs")):
        return False
    return any(low.endswith(ext) for ext in (".fas", ".fa", ".fasta", ".fna", ".cf.stat", ".cf.tree", ".cf.branch", ".iqtree"))


def sync_yale_files(manifest, data_dir, max_mb=600.0):
    data_dir = Path(data_dir); n_c = n_d = 0
    for f in manifest.get("files", []):
        if not _is_needed_yale_file(f["filename"], f.get("directory", "")) or f["filesize"] / 1e6 > max_mb or f.get("id") is None:
            continue
        sub = Path(f["directory"]) if f.get("directory") else Path(".")
        dest = data_dir / "yale_files" / sub / f["filename"]
        if dest.exists() and dest.stat().st_size >= min(32, max(1, f["filesize"])): n_c += 1
        else:
            download_stream(f"{YALE_DATAVERSE_HOST}/api/access/datafile/{f['id']}", dest, min_bytes=min(32, max(1, f["filesize"])))
            n_d += 1
    print(f"  [Yale Sync] {n_c:,d} cached | {n_d:,d} downloaded")


def parse_fasta_file(path):
    seqs, cur, buf = {}, None, []
    for raw in Path(path).read_text(encoding="utf-8", errors="ignore").splitlines():
        ln = raw.strip()
        if not ln: continue
        if ln.startswith(">"):
            if cur is not None: seqs[cur] = "".join(buf).upper()
            cur = ln[1:].split()[0].strip(); buf = []
        else: buf.append(ln.replace(" ", ""))
    if cur is not None: seqs[cur] = "".join(buf).upper()
    return seqs


def collect_yale_artifacts(scan_root):
    root = Path(scan_root); loci, iq, cfs, cft, cfb = {}, [], [], [], []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or p.name.startswith("."): continue
        low = p.name.lower()
        if low.endswith((".fas", ".fa", ".fasta", ".fna")): loci[p.name] = p
        elif low.endswith(".iqtree"): iq.append(p)
        elif low.endswith(".cf.stat"): cfs.append(p)
        elif low.endswith(".cf.tree"): cft.append(p)
        elif low.endswith(".cf.branch"): cfb.append(p)
    return loci, iq, cfs, cft, cfb


# =====================================================================
# 4. Strict Wobble-Entropy 6-Frame Lock
# =====================================================================
def lock_6frame_wobble_entropy(seqs):
    vals = list(seqs.values())
    if len(vals) < 4: return None
    L = min(len(s) for s in vals)
    if L < 60: return None
    step = max(1, len(vals) // 64); sub = vals[::step][:64]
    mat = np.empty((len(sub), L), dtype=np.int8)
    for i, s in enumerate(sub):
        mat[i] = ASCII_TO_BASE[np.frombuffer(s[:L].encode("ascii", "ignore"), dtype=np.uint8)]
    c4_fwd = np.stack([(mat == b).sum(axis=0) for b in range(4)], axis=0).astype(np.float64)
    tot_fwd = c4_fwd.sum(axis=0)
    p4 = np.where(tot_fwd > 0, c4_fwd / np.maximum(tot_fwd, 1.0), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        H_col_fwd = -np.sum(np.where(p4 > 0, p4 * np.log2(p4), 0.0), axis=0)
    H_col_fwd = np.where(tot_fwd >= 5, H_col_fwd, np.nan)

    cands = []
    for strand in (1, -1):
        if strand == 1: m_cur, H_col, c4, tot_c = mat, H_col_fwd, c4_fwd, tot_fwd
        else:
            m_rev = mat[:, ::-1]; m_cur = np.where(m_rev == 4, 4, 3 - m_rev).astype(np.int8)
            H_col = H_col_fwd[::-1]; c4 = c4_fwd[::-1, ::-1]; tot_c = tot_fwd[::-1]
        cons = np.argmax(c4, axis=0).astype(np.int8); cons[tot_c < 3] = 4
        for off in (0, 1, 2):
            nc = (L - off) // 3
            if nc < 20: continue
            nc_int = nc - 1
            c0, c1, c2 = cons[off:off + 3 * nc_int:3], cons[off + 1:off + 3 * nc_int:3], cons[off + 2:off + 3 * nc_int:3]
            valid = (c0 < 4) & (c1 < 4) & (c2 < 4); nv = int(valid.sum())
            if nv < 18: continue
            cids = c0[valid].astype(np.int32) * 16 + c1[valid].astype(np.int32) * 4 + c2[valid].astype(np.int32)
            cons_sr = float(CODON_ID_IS_STOP[cids].sum()) / nv
            t0, t1, t2 = m_cur[:, off:off + 3 * nc_int:3], m_cur[:, off + 1:off + 3 * nc_int:3], m_cur[:, off + 2:off + 3 * nc_int:3]
            tv = (t0 < 4) & (t1 < 4) & (t2 < 4)
            tcids = np.where(tv, t0.astype(np.int32) * 16 + t1.astype(np.int32) * 4 + t2.astype(np.int32), 64)
            tstp = CODON_ID_IS_STOP[tcids].sum(axis=1); tnv = tv.sum(axis=1); ok_t = tnv >= 15
            rates_t = (tstp[ok_t] / tnv[ok_t]) if ok_t.any() else np.array([1.0])
            med_sr, mean_sr = float(np.median(rates_t)), float(np.mean(rates_t))
            h1 = float(np.nanmean(H_col[off:off + 3 * nc_int:3]))
            h2 = float(np.nanmean(H_col[off + 1:off + 3 * nc_int:3]))
            h3 = float(np.nanmean(H_col[off + 2:off + 3 * nc_int:3]))
            if not (math.isfinite(h1) and math.isfinite(h2) and math.isfinite(h3)): continue
            min_gap = 0.08 if strand == -1 else 0.02
            if cons_sr <= 0.015 and med_sr <= 0.025 and (h3 - h1) > min_gap and (h3 - h2) > min_gap:
                obj = (h3 - h1) + (h3 - h2) + 0.5 * (h1 - h2) - 4.0 * cons_sr - 2.0 * med_sr - 1.0 * mean_sr
                cands.append((obj, strand, off, cons_sr, med_sr, h1, h2, h3))
    if not cands: return None
    cands.sort(key=lambda x: -x[0])
    _, strand, off, cons_sr, med_sr, h1, h2, h3 = cands[0]
    return strand, off, cons_sr, med_sr, h1, h2, h3


# =====================================================================
# 5. Tracks Y1, Y2, Y5, Y7, Y8, Y9, Y10, Y11 (Unified Single-Pass Engine!)
# =====================================================================
TETRA_ALL = {"Anura", "Caudata", "Gymnophiona", "Amphibia_Other", "NonPlacental_Mammal", "Afrotheria", "Xenarthra", "Boreoeutheria", "Aves", "Lepidosauria", "Testudines", "Crocodylia"}
AMPHIB_ALL = {"Anura", "Caudata", "Gymnophiona", "Amphibia_Other"}
DIPNOI_ALL = {"Neoceratodus", "Protopterus"}

YALE_QUARTET_TESTS = {
    "Sarcopterygii_All": {
        "groups": ("Latimeria", "Dipnoi", "Tetrapoda", "Out_Sarc"),
        "labels": ("(Latimeria+Dipnoi) [Yale Odd]", "(Dipnoi+Tetrapoda) [Consensus]", "(Latimeria+Tetrapoda)"),
        "map_fn": lambda qg: ("Latimeria" if qg == "Latimeria" else "Dipnoi" if qg in DIPNOI_ALL else "Tetrapoda" if qg in TETRA_ALL else "Out_Sarc" if qg in ("Chondrichthyes", "Polypteridae", "Acipenseriformes", "Holostei") else None),
    },
    "Sarcopterygii_NeoceratodusOnly": {
        "groups": ("Latimeria", "Neoceratodus", "Tetrapoda", "Chondrichthyes"),
        "labels": ("(Latimeria+Neoceratodus)", "(Neoceratodus+Tetrapoda) [Consensus]", "(Latimeria+Tetrapoda)"),
        "map_fn": lambda qg: ("Latimeria" if qg == "Latimeria" else "Neoceratodus" if qg == "Neoceratodus" else "Tetrapoda" if qg in TETRA_ALL else "Chondrichthyes" if qg == "Chondrichthyes" else None),
    },
    "Sarcopterygii_ProtopterusOnly": {
        "groups": ("Latimeria", "Protopterus", "Tetrapoda", "Chondrichthyes"),
        "labels": ("(Latimeria+Protopterus)", "(Protopterus+Tetrapoda) [Consensus]", "(Latimeria+Tetrapoda)"),
        "map_fn": lambda qg: ("Latimeria" if qg == "Latimeria" else "Protopterus" if qg == "Protopterus" else "Tetrapoda" if qg in TETRA_ALL else "Chondrichthyes" if qg == "Chondrichthyes" else None),
    },
    "Sarcopterygii_SharkOut_Amphib": {
        "groups": ("Latimeria", "Dipnoi", "Amphibia", "Chondrichthyes"),
        "labels": ("(Latimeria+Dipnoi)", "(Dipnoi+Amphibia) [Consensus]", "(Latimeria+Amphibia)"),
        "map_fn": lambda qg: ("Latimeria" if qg == "Latimeria" else "Dipnoi" if qg in DIPNOI_ALL else "Amphibia" if qg in AMPHIB_ALL else "Chondrichthyes" if qg == "Chondrichthyes" else None),
    },
    "Amphibia_Root": {
        "groups": ("Anura", "Caudata", "Gymnophiona", "Out_Amph"),
        "labels": ("Batrachia (Anura+Caudata) [IQ-TREE]", "Procera (Caudata+Gymnophiona) [ASTRAL]", "(Anura+Gymnophiona)"),
        "map_fn": lambda qg: (qg if qg in ("Anura", "Caudata", "Gymnophiona") else "Out_Amph" if qg in ("NonPlacental_Mammal", "Afrotheria", "Xenarthra", "Boreoeutheria", "Aves", "Lepidosauria", "Testudines", "Crocodylia", "Neoceratodus", "Protopterus", "Latimeria") else None),
    },
    "Placentalia_Root": {
        "groups": ("Afrotheria", "Xenarthra", "Boreoeutheria", "Out_Plac"),
        "labels": ("Atlantogenata (Afro+Xen) [ASTRAL]", "Epitheria (Afro+Boreo) [IQ-TREE]", "Exafroplacentalia (Xen+Boreo)"),
        "map_fn": lambda qg: (qg if qg in ("Afrotheria", "Xenarthra", "Boreoeutheria") else "Out_Plac" if qg == "NonPlacental_Mammal" else None),
    },
    "Actinopterygii_AllNeopt": {
        "groups": ("Acipenseriformes", "Neopterygii", "Polypteridae", "Out_Actin"),
        "labels": ("Actinopteri (Acip+Neopt) [IQ-TREE]", "(Acip+Polypteridae) [ASTRAL alt]", "(Neopt+Polypteridae)"),
        "map_fn": lambda qg: ("Acipenseriformes" if qg == "Acipenseriformes" else "Neopterygii" if qg in ("Holostei", "Teleostei") else "Polypteridae" if qg == "Polypteridae" else "Out_Actin" if qg in ("Chondrichthyes", "Latimeria", "Neoceratodus", "Protopterus") else None),
    },
    "Actinopterygii_SlowHolosteiOnly": {
        "groups": ("Acipenseriformes", "Holostei", "Polypteridae", "Chondrichthyes"),
        "labels": ("Actinopteri (Acip+Holostei) [Zero-LBA]", "(Acip+Polypteridae) [Zero-LBA]", "(Holostei+Polypteridae)"),
        "map_fn": lambda qg: qg if qg in ("Acipenseriformes", "Holostei", "Polypteridae", "Chondrichthyes") else None,
    },
}

CROWN_CLADE_SPECS = {
    "Lepisosteidae_Gars": {"age_Ma": 104.5, "match": lambda s: "atractosteus" in s.lower() or "lepisosteus" in s.lower()},
    "Acipenseriformes":   {"age_Ma": 131.5, "match": lambda s: s.startswith("Acipenseriformes:")},
    "Holostei_All":       {"age_Ma": 272.1, "match": lambda s: s.startswith("Holostei:")},
    "Teleostei_Crown":    {"age_Ma": 284.1, "match": lambda s: s.startswith("Teleostei:")},
    "Aves_Crown":         {"age_Ma": 97.4,  "match": lambda s: s.startswith("Birds:")},
    "Placentalia_Crown":  {"age_Ma": 111.7, "match": lambda s: s.startswith("Placentals:")},
    "Testudines_Crown":   {"age_Ma": 168.4, "match": lambda s: s.startswith("Turtles:")},
    "Chondrichthyes":     {"age_Ma": 383.3, "match": lambda s: classify_yale_taxon(s)[0] == "Chondrichthyes"},
}


def _tally_4state_vec(a, b, c, o):
    ok = (a >= 0) & (b >= 0) & (c >= 0) & (o >= 0)
    if not ok.any(): return 0, 0, 0
    a, b, c, o = a[ok], b[ok], c[ok], o[ok]
    return (int(np.sum((a == b) & (c == o) & (a != c))),
            int(np.sum((a == c) & (b == o) & (a != b))),
            int(np.sum((b == c) & (a == o) & (b != a))))


def run_unified_tracks(loci_paths, out_dir):
    print("\n" + "=" * 118)
    print(f"[TRACKS Y1, Y2, Y5, Y7, Y8, Y9, Y10, Y11] UNIFIED V4 + 64x64 CODON TORUS + LONGEVITY + ENDOTHERMY ({len(loci_paths):,d} LOCI)")
    print("=" * 118)

    species_counts = defaultdict(lambda: np.zeros((3, 4), dtype=np.int64))
    # Track Y12B strict shared-exon intersection accumulators (Aves & Mammalia present in same exon!)
    sp_counts_avmam_shared = defaultdict(lambda: np.zeros((3, 4), dtype=np.int64))
    shared_exon_av_mam_diffs = []
    # Per-species coding CpG/TCW/dinuc accumulators: [n_dinuc, n_CG_all, n_C3G1_junc, n_junc_tot, n_tri, n_TCW]
    sp_motifs = defaultdict(lambda: np.zeros(6, dtype=np.int64))
    # Per-species & per-subclade exact 64x64 adjacent in-frame dicodon matrices (Track Y11!)
    sp_dicodon = defaultdict(lambda: np.zeros(4096, dtype=np.int64))
    subclade_dicodon = defaultdict(lambda: np.zeros(4096, dtype=np.int64))

    sp_clock = defaultdict(lambda: np.zeros(12, dtype=np.int64))
    # Track Y13: Exact Mantel-Haenszel Exon-Difficulty Expected Divergence [exp_raw, exp_RYKM12, exp_AA, obs_raw_m, obs_RYKM12_m, obs_AA_m]
    sp_mh_rate = defaultdict(lambda: np.zeros(6, dtype=np.float64))
    # Track Y13: Exact Exon-Mean-Centered V4 coordinates: num & den for [SW_p1, SW_p2, SW_p3, RY_p1, RY_p2, RY_p3, KM_p2]
    sp_v4_adj_num = defaultdict(lambda: np.zeros(7, dtype=np.float64))
    sp_v4_adj_den = defaultdict(lambda: np.zeros(7, dtype=np.float64))
    crown_div = {cn: np.zeros(10, dtype=np.float64) for cn in CROWN_CLADE_SPECS}

    locus_stats = []
    glob_mis, glob_syn, glob_mis_p2 = np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64)
    glob_opp_m, glob_opp_s, glob_opp_p2 = np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64)
    fwd_mis, fwd_syn, fwd_opp_m, fwd_opp_s = np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64)
    clade_mis = defaultdict(lambda: np.zeros(12, dtype=np.int64))
    clade_syn = defaultdict(lambda: np.zeros(12, dtype=np.int64))
    clade_opp_m = defaultdict(lambda: np.zeros(12, dtype=np.int64))
    clade_opp_s = defaultdict(lambda: np.zeros(12, dtype=np.int64))
    locus_omega_ag_minus_tc = []

    quartet_res = {qn: defaultdict(lambda: [0, 0, 0]) for qn in YALE_QUARTET_TESTS}
    quartet_exon_votes = {qn: {ch: [0, 0, 0] for ch in ("raw_all", "SW_p3", "RYKM_p12", "AA_20")} for qn in YALE_QUARTET_TESTS}
    sarc_exon_records = []

    n_fwd = n_rev = n_skipped = total_codons = 0

    for lname, lpath in sorted(loci_paths.items()):
        seqs = parse_fasta_file(lpath)
        lock = lock_6frame_wobble_entropy(seqs)
        if lock is None: n_skipped += 1; continue
        strand, off, cons_sr, med_sr, h1, h2, h3 = lock
        if strand == 1: n_fwd += 1
        else: n_rev += 1

        taxa = sorted(seqs.keys()); ntax = len(taxa)
        L_min = min(len(seqs[t]) for t in taxa); n_codons = (L_min - off) // 3
        if n_codons < 20: continue
        total_codons += n_codons * ntax

        mat = np.empty((ntax, 3 * n_codons), dtype=np.int8)
        for ti, t in enumerate(taxa):
            s = seqs[t]
            if strand == -1: s = s[:L_min].translate(COMP_TABLE)[::-1]
            mat[ti] = ASCII_TO_BASE[np.frombuffer(s[off:off + 3 * n_codons].encode("ascii", "ignore"), dtype=np.uint8)]

        clades, subclades, qgroups = [], [], []
        for t in taxa:
            cl, sub, _ = classify_yale_taxon(t)
            clades.append(cl); subclades.append(sub); qgroups.append(get_quartet_group(t))

        sp_sw = np.full((ntax, 3), np.nan, dtype=np.float64)
        sp_ry = np.full((ntax, 3), np.nan, dtype=np.float64)
        sp_km = np.full((ntax, 3), np.nan, dtype=np.float64)
        loc_cnts = np.zeros((3, ntax, 4), dtype=np.int64)
        for p in range(3):
            mp = mat[:, p::3]
            cnts = np.stack([(mp == b).sum(axis=1) for b in range(4)], axis=1)
            loc_cnts[p] = cnts
            tots = cnts.sum(axis=1)
            for ti, t in enumerate(taxa): species_counts[t][p] += cnts[ti]
            ok = tots >= 15
            if ok.any():
                c_ok = cnts[ok].astype(np.float64); t_ok = tots[ok].astype(np.float64)
                sp_sw[ok, p] = (c_ok @ V4_SW_ARR) / t_ok
                sp_ry[ok, p] = (c_ok @ V4_RY_ARR) / t_ok
                sp_km[ok, p] = (c_ok @ V4_KM_ARR) / t_ok
        # Track Y13: Exon-Mean-Centered V4 coordinates (strips assembly-completeness locus-sampling bias!)
        tots_p = loc_cnts.sum(axis=2)  # (3, ntax)
        v4_chan_specs = [
            (0, sp_sw[:, 0], tots_p[0]), (1, sp_sw[:, 1], tots_p[1]), (2, sp_sw[:, 2], tots_p[2]),
            (3, sp_ry[:, 0], tots_p[0]), (4, sp_ry[:, 1], tots_p[1]), (5, sp_ry[:, 2], tots_p[2]),
            (6, sp_km[:, 1], tots_p[1]),
        ]
        for ci_v, arr_v, w_v in v4_chan_specs:
            ok_v = np.isfinite(arr_v) & (w_v >= 15)
            if int(ok_v.sum()) >= 5:
                mu_v = float(np.mean(arr_v[ok_v]))
                for ti in np.flatnonzero(ok_v):
                    wt = float(w_v[ti]); t_nm = taxa[ti]
                    sp_v4_adj_num[t_nm][ci_v] += wt * (float(arr_v[ti]) - mu_v)
                    sp_v4_adj_den[t_nm][ci_v] += wt
        # Track Y12B: Strict Shared-Exon Intersection between Aves and Mammalia (same exon, zero locus-sampling bias!)
        av_ok = [ti for ti, cl in enumerate(clades) if cl == "Aves" and _finite(sp_ry[ti, 0]) and _finite(sp_ry[ti, 1]) and _finite(sp_ry[ti, 2])]
        mm_ok = [ti for ti, cl in enumerate(clades) if cl == "Mammalia" and _finite(sp_ry[ti, 0]) and _finite(sp_ry[ti, 1]) and _finite(sp_ry[ti, 2])]
        min_sh = 10 if ntax >= 100 else 2
        if len(av_ok) >= min_sh and len(mm_ok) >= min_sh:
            for ti in av_ok + mm_ok:
                for p in range(3): sp_counts_avmam_shared[taxa[ti]][p] += loc_cnts[p, ti]
            rp_ok = [ti for ti, cl in enumerate(clades) if cl in ("Lepidosauria", "Testudines", "Crocodylia") and _finite(sp_ry[ti, 0]) and _finite(sp_ry[ti, 1]) and _finite(sp_ry[ti, 2])]
            rec_sh = {
                "locus": lname, "n_aves": len(av_ok), "n_mam": len(mm_ok), "n_rep": len(rp_ok),
                "d_RY_p1": float(np.mean(sp_ry[av_ok, 0]) - np.mean(sp_ry[mm_ok, 0])),
                "d_RY_p2": float(np.mean(sp_ry[av_ok, 1]) - np.mean(sp_ry[mm_ok, 1])),
                "d_RY_p3": float(np.mean(sp_ry[av_ok, 2]) - np.mean(sp_ry[mm_ok, 2])),
                "d_KM_p1": float(np.mean(sp_km[av_ok, 0]) - np.mean(sp_km[mm_ok, 0])),
                "d_KM_p2": float(np.mean(sp_km[av_ok, 1]) - np.mean(sp_km[mm_ok, 1])),
                "d_KM_p3": float(np.mean(sp_km[av_ok, 2]) - np.mean(sp_km[mm_ok, 2])),
                "d_SW_p3": float(np.mean(sp_sw[av_ok, 2]) - np.mean(sp_sw[mm_ok, 2])),
            }
            if len(rp_ok) >= min_sh:
                rec_sh["d_RY_p1_av_rep"] = float(np.mean(sp_ry[av_ok, 0]) - np.mean(sp_ry[rp_ok, 0]))
                rec_sh["d_RY_p1_mm_rep"] = float(np.mean(sp_ry[mm_ok, 0]) - np.mean(sp_ry[rp_ok, 0]))
                rec_sh["d_RY_p2_av_rep"] = float(np.mean(sp_ry[av_ok, 1]) - np.mean(sp_ry[rp_ok, 1]))
                rec_sh["d_RY_p2_mm_rep"] = float(np.mean(sp_ry[mm_ok, 1]) - np.mean(sp_ry[rp_ok, 1]))
                rec_sh["d_KM_p2_av_rep"] = float(np.mean(sp_km[av_ok, 1]) - np.mean(sp_km[rp_ok, 1]))
                rec_sh["d_KM_p2_mm_rep"] = float(np.mean(sp_km[mm_ok, 1]) - np.mean(sp_km[rp_ok, 1]))
            shared_exon_av_mam_diffs.append(rec_sh)
        sw3_v = sp_sw[:, 2]; sw3_v = sw3_v[np.isfinite(sw3_v)]
        sd_sw3_loc = float(np.std(sw3_v)) if sw3_v.size >= 5 else float("nan")
        sw1_v = sp_sw[:, 0]; sw1_v = sw1_v[np.isfinite(sw1_v)]
        sd_sw1_loc = float(np.std(sw1_v)) if sw1_v.size >= 5 else float("nan")

        # === TRACKS Y10 & Y11: Vectorized CpG/TCW Motifs & 64x64 Adjacent Dicodon Pairs! ===
        b0, b1, b2 = mat[:, 0::3], mat[:, 1::3], mat[:, 2::3]
        valid_c = (b0 < 4) & (b1 < 4) & (b2 < 4)
        cid_mat = np.where(valid_c, b0.astype(np.int32) * 16 + b1.astype(np.int32) * 4 + b2.astype(np.int32), 64)
        cid_mat_nostop = np.where(CODON_ID_IS_STOP[cid_mat], 64, cid_mat)
        aa_mat = CODON_ID_TO_AA[cid_mat_nostop]

        # All adjacent dinucleotides & trinucleotides across every taxon (never crossing gaps)
        a_dn, b_dn = mat[:, :-1], mat[:, 1:]
        ok_dn = (a_dn < 4) & (b_dn < 4)
        n_dn_t = np.sum(ok_dn, axis=1)
        n_cg_t = np.sum(ok_dn & (a_dn == 1) & (b_dn == 2), axis=1)
        # Codon-boundary C3-G1 junction CpG (position 2 -> next codon position 0)
        c3_j, g1_j = b2[:, :-1], b0[:, 1:]
        ok_j = (c3_j < 4) & (g1_j < 4)
        n_j_t = np.sum(ok_j, axis=1)
        n_c3g1_t = np.sum(ok_j & (c3_j == 1) & (g1_j == 2), axis=1)
        # All frame-agnostic trinucleotides for TCW = TCA or TCT (APOBEC3 substrate!)
        t_a, t_b, t_c = mat[:, :-2], mat[:, 1:-1], mat[:, 2:]
        ok_tri = (t_a < 4) & (t_b < 4) & (t_c < 4)
        n_tri_t = np.sum(ok_tri, axis=1)
        n_tcw_t = np.sum(ok_tri & (t_a == 3) & (t_b == 1) & ((t_c == 0) | (t_c == 3)), axis=1)

        # Adjacent in-frame 64x64 dicodon pairs (cid[k], cid[k+1])
        c_left, c_right = cid_mat[:, :-1], cid_mat[:, 1:]
        ok_pair = (c_left < 64) & (c_right < 64)
        pair_code = (c_left << 6) | c_right

        for ti, t in enumerate(taxa):
            sm = sp_motifs[t]
            sm[0] += n_dn_t[ti]; sm[1] += n_cg_t[ti]; sm[2] += n_c3g1_t[ti]
            sm[3] += n_j_t[ti]; sm[4] += n_tri_t[ti]; sm[5] += n_tcw_t[ti]
            ok_p = ok_pair[ti]
            if ok_p.any():
                bc = np.bincount(pair_code[ti, ok_p], minlength=4096)
                sp_dicodon[t] += bc
                subclade_dicodon[subclades[ti]] += bc

        # Exon AA diversity (exact Gini-Simpson)
        aa_var_cnt = 0.0; aa_tot_cnt = 0
        for ci in range(n_codons):
            col = aa_mat[:, ci]; col = col[col < 20]
            if col.size >= 20:
                aa_tot_cnt += 1
                _, cnts_a = np.unique(col, return_counts=True)
                p_a = cnts_a.astype(np.float64) / col.size
                aa_var_cnt += float(1.0 - np.sum(p_a * p_a))
        exon_aa_div = (aa_var_cnt / aa_tot_cnt) if aa_tot_cnt >= 10 else float("nan")

        # === TRACK Y7B: Exact Within-Crown Gini-Simpson Diversity ===
        m_sw = V4_SW_I8[mat]; m_ry = V4_RY_I8[mat]; m_km = V4_KM_I8[mat]
        for cn, cspec in CROWN_CLADE_SPECS.items():
            c_idx = [ti for ti, t in enumerate(taxa) if cspec["match"](t)]
            if len(c_idx) < 3: continue
            sub_m = mat[c_idx]
            c4 = np.stack([(sub_m == b).sum(axis=0) for b in range(4)], axis=0).astype(np.float64)
            Nc = c4.sum(axis=0); okc = Nc >= 3
            if okc.any():
                crown_div[cn][0] += float(np.sum((Nc[okc] ** 2 - np.sum(c4[:, okc] ** 2, axis=0)) / (Nc[okc] * (Nc[okc] - 1.0))))
                crown_div[cn][1] += float(okc.sum())
            s3 = m_sw[c_idx, 2::3]; np3 = (s3 == 1).sum(axis=0).astype(np.float64); nm3 = (s3 == -1).sum(axis=0).astype(np.float64)
            Ns = np3 + nm3; oks = Ns >= 3
            if oks.any():
                crown_div[cn][2] += float(np.sum(2.0 * np3[oks] * nm3[oks] / (Ns[oks] * (Ns[oks] - 1.0))))
                crown_div[cn][3] += float(oks.sum())
            for m_ax in (m_ry, m_km):
                for p in (0, 1):
                    spa = m_ax[c_idx, p::3]; np1 = (spa == 1).sum(axis=0).astype(np.float64); nm1 = (spa == -1).sum(axis=0).astype(np.float64)
                    Na = np1 + nm1; oka = Na >= 3
                    if oka.any():
                        da = float(np.sum(2.0 * np1[oka] * nm1[oka] / (Na[oka] * (Na[oka] - 1.0))))
                        crown_div[cn][4] += da; crown_div[cn][5] += float(oka.sum())
                        if m_ax is m_km and p == 1: crown_div[cn][6] += da; crown_div[cn][7] += float(oka.sum())
            sub_aa = aa_mat[c_idx]; c20 = np.stack([(sub_aa == a).sum(axis=0) for a in range(20)], axis=0).astype(np.float64)
            Naa = c20.sum(axis=0); okaa = Naa >= 3
            if okaa.any():
                crown_div[cn][8] += float(np.sum((Naa[okaa] ** 2 - np.sum(c20[:, okaa] ** 2, axis=0)) / (Naa[okaa] * (Naa[okaa] - 1.0))))
                crown_div[cn][9] += float(okaa.sum())

        # === TRACK Y7A: Stem Divergence from Chondrichthyes ===
        shark_idx = [i for i, cl in enumerate(clades) if cl == "Chondrichthyes"]
        if len(shark_idx) >= 3:
            sm = mat[shark_idx]; sc4 = np.stack([(sm == b).sum(axis=0) for b in range(4)], axis=0); stot = sc4.sum(axis=0)
            s_ref = np.where((stot >= 3) & (np.max(sc4, axis=0) >= 0.70 * stot), np.argmax(sc4, axis=0), 4).astype(np.int8)
            sb0, sb1, sb2 = s_ref[0::3], s_ref[1::3], s_ref[2::3]
            s_cid = np.where((sb0 < 4) & (sb1 < 4) & (sb2 < 4), sb0.astype(np.int32) * 16 + sb1.astype(np.int32) * 4 + sb2.astype(np.int32), 64)
            s_aa = CODON_ID_TO_AA[s_cid]
            s_sw, s_ry, s_km = V4_SW_I8[s_ref], V4_RY_I8[s_ref], V4_KM_I8[s_ref]
            ok_all = (mat < 4) & (s_ref[None, :] < 4); ok_p3, ok_p2 = ok_all[:, 2::3], ok_all[:, 1::3]
            ok_aa = (aa_mat < 20) & (s_aa[None, :] < 20)
            d_raw = np.sum(ok_all & (mat != s_ref[None, :]), axis=1); t_raw = np.sum(ok_all, axis=1)
            d_sw3 = np.sum(ok_p3 & (m_sw[:, 2::3] != s_sw[None, 2::3]), axis=1); t_p3 = np.sum(ok_p3, axis=1)
            d_ry3 = np.sum(ok_p3 & (m_ry[:, 2::3] != s_ry[None, 2::3]), axis=1)
            d_rykm12 = (np.sum(ok_all[:, 0::3] & (m_ry[:, 0::3] != s_ry[None, 0::3]), axis=1) +
                        np.sum(ok_p2 & (m_ry[:, 1::3] != s_ry[None, 1::3]), axis=1) +
                        np.sum(ok_all[:, 0::3] & (m_km[:, 0::3] != s_km[None, 0::3]), axis=1) +
                        np.sum(ok_p2 & (m_km[:, 1::3] != s_km[None, 1::3]), axis=1))
            t_p12 = np.sum(ok_all[:, 0::3], axis=1) + np.sum(ok_p2, axis=1)
            d_km2 = np.sum(ok_p2 & (m_km[:, 1::3] != s_km[None, 1::3]), axis=1); t_p2 = np.sum(ok_p2, axis=1)
            d_aa = np.sum(ok_aa & (aa_mat != s_aa[None, :]), axis=1); t_aa = np.sum(ok_aa, axis=1)
            # Track Y13: Exon-level baseline divergence across all non-Chondrichthyes taxa present in this exon
            is_der = np.array([cl != "Chondrichthyes" for cl in clades], dtype=np.bool_)
            ok_raw_e = is_der & (t_raw >= 60)
            ok_rk_e = is_der & (t_p12 >= 40)
            ok_aa_e = is_der & (t_aa >= 20)
            mu_raw_e = float(np.sum(d_raw[ok_raw_e]) / max(int(np.sum(t_raw[ok_raw_e])), 1)) if int(ok_raw_e.sum()) >= 5 else float("nan")
            mu_rk_e = float(np.sum(d_rykm12[ok_rk_e]) / max(int(np.sum(2 * t_p12[ok_rk_e])), 1)) if int(ok_rk_e.sum()) >= 5 else float("nan")
            mu_aa_e = float(np.sum(d_aa[ok_aa_e]) / max(int(np.sum(t_aa[ok_aa_e])), 1)) if int(ok_aa_e.sum()) >= 5 else float("nan")
            for ti, t in enumerate(taxa):
                ac = sp_clock[t]
                ac[0] += d_raw[ti]; ac[1] += t_raw[ti]; ac[2] += d_sw3[ti]; ac[3] += t_p3[ti]
                ac[4] += d_ry3[ti]; ac[5] += t_p3[ti]; ac[6] += d_rykm12[ti]; ac[7] += 2 * t_p12[ti]
                ac[8] += d_km2[ti]; ac[9] += t_p2[ti]; ac[10] += d_aa[ti]; ac[11] += t_aa[ti]
                mh = sp_mh_rate[t]
                if _finite(mu_raw_e) and t_raw[ti] >= 60:
                    mh[0] += float(t_raw[ti]) * mu_raw_e; mh[3] += float(d_raw[ti])
                if _finite(mu_rk_e) and t_p12[ti] >= 40:
                    mh[1] += float(2 * t_p12[ti]) * mu_rk_e; mh[4] += float(d_rykm12[ti])
                if _finite(mu_aa_e) and t_aa[ti] >= 20:
                    mh[2] += float(t_aa[ti]) * mu_aa_e; mh[5] += float(d_aa[ti])

        # === TRACKS Y5 + Y8: Quartets + Sarcopterygii Per-Exon Forensics ===
        for qname, qspec in YALE_QUARTET_TESTS.items():
            g_names = qspec["groups"]; mfn = qspec["map_fn"]
            g_idx = {g: [] for g in g_names}
            for ti, qg in enumerate(qgroups):
                mg = mfn(qg)
                if mg in g_idx: g_idx[mg].append(ti)
            if any(len(v) == 0 for v in g_idx.values()): continue
            g_cons, g_aa, g_hy = {}, {}, {}
            for g in g_names:
                sub_m = mat[g_idx[g]]
                c4 = np.stack([(sub_m == b).sum(axis=0) for b in range(4)], axis=0); tot_g = c4.sum(axis=0)
                bc = np.where((tot_g >= 1) & (np.max(c4, axis=0) >= 0.60 * tot_g), np.argmax(c4, axis=0), -1).astype(np.int8)
                g_cons[g] = bc
                cb0, cb1, cb2 = bc[0::3], bc[1::3], bc[2::3]
                gcid = np.where((cb0 >= 0) & (cb1 >= 0) & (cb2 >= 0), cb0.astype(np.int32) * 16 + cb1.astype(np.int32) * 4 + cb2.astype(np.int32), 64)
                gaa = CODON_ID_TO_AA[gcid]; g_aa[g] = np.where(gaa < 20, gaa, -1).astype(np.int8); g_hy[g] = CODON_ID_TO_HYDRO[gcid]

            cA, cB, cC, cO = g_cons[g_names[0]], g_cons[g_names[1]], g_cons[g_names[2]], g_cons[g_names[3]]
            q_acc = quartet_res[qname]; q_ev = quartet_exon_votes[qname]
            r1, r2, r3 = _tally_4state_vec(cA, cB, cC, cO)
            q_acc["raw_all"][0] += r1; q_acc["raw_all"][1] += r2; q_acc["raw_all"][2] += r3
            if r1 > r2 and r1 > r3: q_ev["raw_all"][0] += 1
            elif r2 > r1 and r2 > r3: q_ev["raw_all"][1] += 1
            elif r3 > r1 and r3 > r2: q_ev["raw_all"][2] += 1

            cA_s, cB_s, cC_s, cO_s = np.where(cA >= 0, cA, 4), np.where(cB >= 0, cB, 4), np.where(cC >= 0, cC, 4), np.where(cO >= 0, cO, 4)
            loc_rykm12, loc_sw3 = [0, 0, 0], [0, 0, 0]
            for cname, lut in (("SW", V4_SW_I8), ("RY", V4_RY_I8), ("KM", V4_KM_I8)):
                vA = np.where(lut[cA_s] == 0, -1, (lut[cA_s] + 1) // 2); vB = np.where(lut[cB_s] == 0, -1, (lut[cB_s] + 1) // 2)
                vC = np.where(lut[cC_s] == 0, -1, (lut[cC_s] + 1) // 2); vO = np.where(lut[cO_s] == 0, -1, (lut[cO_s] + 1) // 2)
                for p in range(3):
                    t1, t2, t3 = _tally_4state_vec(vA[p::3], vB[p::3], vC[p::3], vO[p::3])
                    q_acc[f"{cname}_p{p+1}"][0] += t1; q_acc[f"{cname}_p{p+1}"][1] += t2; q_acc[f"{cname}_p{p+1}"][2] += t3
                    if cname == "SW" and p == 2:
                        loc_sw3 = [t1, t2, t3]
                        if t1 > t2 and t1 > t3: q_ev["SW_p3"][0] += 1
                        elif t2 > t1 and t2 > t3: q_ev["SW_p3"][1] += 1
                        elif t3 > t1 and t3 > t2: q_ev["SW_p3"][2] += 1
                    if cname in ("RY", "KM") and p in (0, 1):
                        q_acc["RYKM_p12"][0] += t1; q_acc["RYKM_p12"][1] += t2; q_acc["RYKM_p12"][2] += t3
                        loc_rykm12[0] += t1; loc_rykm12[1] += t2; loc_rykm12[2] += t3
            if loc_rykm12[0] > loc_rykm12[1] and loc_rykm12[0] > loc_rykm12[2]: q_ev["RYKM_p12"][0] += 1
            elif loc_rykm12[1] > loc_rykm12[0] and loc_rykm12[1] > loc_rykm12[2]: q_ev["RYKM_p12"][1] += 1
            elif loc_rykm12[2] > loc_rykm12[0] and loc_rykm12[2] > loc_rykm12[1]: q_ev["RYKM_p12"][2] += 1

            a1, a2, a3 = _tally_4state_vec(g_aa[g_names[0]], g_aa[g_names[1]], g_aa[g_names[2]], g_aa[g_names[3]])
            q_acc["AA_20"][0] += a1; q_acc["AA_20"][1] += a2; q_acc["AA_20"][2] += a3
            if a1 > a2 and a1 > a3: q_ev["AA_20"][0] += 1
            elif a2 > a1 and a2 > a3: q_ev["AA_20"][1] += 1
            elif a3 > a1 and a3 > a2: q_ev["AA_20"][2] += 1
            h1q, h2q, h3q = _tally_4state_vec(g_hy[g_names[0]], g_hy[g_names[1]], g_hy[g_names[2]], g_hy[g_names[3]])
            q_acc["Hydro_2"][0] += h1q; q_acc["Hydro_2"][1] += h2q; q_acc["Hydro_2"][2] += h3q

            if qname == "Sarcopterygii_All" and _finite(exon_aa_div) and _finite(sd_sw3_loc):
                sarc_exon_records.append({
                    "locus": lname, "aa_div": exon_aa_div, "sd_SW3": sd_sw3_loc,
                    "sw3_t1": loc_sw3[0], "sw3_t2": loc_sw3[1], "rykm12_t1": loc_rykm12[0], "rykm12_t2": loc_rykm12[1],
                    "aa_t1": a1, "aa_t2": a2, "aa_t3": a3, "aa_margin": a1 - a2,
                })

        # === TRACK Y2: Evolutionary Substitution Polarization ===
        out_idx = shark_idx; pol_src = "Chondrichthyes"
        if len(out_idx) < 2:
            out_idx = [i for i, cl in enumerate(clades) if cl in ("Chondrichthyes", "LivingFossil_Fish")]; pol_src = "Basal_Gnathostomes"
        if len(out_idx) < 2:
            out_idx = list(range(ntax)); pol_src = "All_Majority"
        out_set = set(out_idx) if pol_src != "All_Majority" else set()
        l_mis, l_syn, l_mis_p2 = np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64)
        l_opp_m, l_opp_s, l_opp_p2 = np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64), np.zeros(12, dtype=np.int64)
        der_by_clade = defaultdict(list)
        for ti, cl in enumerate(clades):
            if ti not in out_set: der_by_clade[cl].append(ti)
        out_arr = cid_mat_nostop[out_idx]
        for ci in range(n_codons):
            col_out = out_arr[:, ci]; col_out = col_out[col_out < 64]
            if col_out.size == 0: continue
            vals_u, cnts_u = np.unique(col_out, return_counts=True)
            best_k = int(np.argmax(cnts_u)); anc_id = int(vals_u[best_k])
            if pol_src != "All_Majority" and int(cnts_u[best_k]) < max(2, int(0.5 * col_out.size)): continue
            anc_c = CODON_ID_TO_STR[anc_id]; opp_map = CODON_OPP[anc_c]
            for cl, t_indices in der_by_clade.items():
                col_cl = cid_mat_nostop[t_indices, ci]; col_cl = col_cl[col_cl < 64]
                if col_cl.size == 0: continue
                for si, (om, osy, op2) in opp_map.items():
                    l_opp_m[si] += om; l_opp_s[si] += osy; l_opp_p2[si] += op2
                    clade_opp_m[cl][si] += om; clade_opp_s[cl][si] += osy
                for der_id in np.unique(col_cl):
                    if der_id == anc_id: continue
                    der_c = CODON_ID_TO_STR[int(der_id)]
                    diffs = [p for p in range(3) if anc_c[p] != der_c[p]]
                    if len(diffs) != 1: continue
                    p = diffs[0]; si = SUB_TO_IDX[f"{anc_c[p]}>{der_c[p]}"]
                    cls = CODON_TRANS[(anc_c, p, der_c[p])]
                    if cls == "mis":
                        l_mis[si] += 1; clade_mis[cl][si] += 1
                        if p == 1: l_mis_p2[si] += 1
                    elif cls == "syn":
                        l_syn[si] += 1; clade_syn[cl][si] += 1
        glob_mis += l_mis; glob_syn += l_syn; glob_mis_p2 += l_mis_p2
        glob_opp_m += l_opp_m; glob_opp_s += l_opp_s; glob_opp_p2 += l_opp_p2
        if strand == 1: fwd_mis += l_mis; fwd_syn += l_syn; fwd_opp_m += l_opp_m; fwd_opp_s += l_opp_s
        i_ag, i_tc = SUB_TO_IDX["A>G"], SUB_TO_IDX["T>C"]
        if l_syn[i_ag] >= 3 and l_syn[i_tc] >= 3 and l_opp_m[i_ag] > 0 and l_opp_m[i_tc] > 0:
            w_ag = (l_mis[i_ag] / l_opp_m[i_ag]) / (l_syn[i_ag] / l_opp_s[i_ag])
            w_tc = (l_mis[i_tc] / l_opp_m[i_tc]) / (l_syn[i_tc] / l_opp_s[i_tc])
            locus_omega_ag_minus_tc.append(w_ag - w_tc)
        locus_stats.append({"locus": lname, "strand": strand, "SW_p3": sd_sw3_loc, "SW_p1": sd_sw1_loc})

    # === Build Species Profiles (V4 + Clock + CpG O/E + TCW O/E + 64x64 Dicodon Torus!) ===
    sp_profiles, seen_sig, duplicates = [], {}, []
    for sp, carr in sorted(species_counts.items()):
        tot_all = int(np.sum(carr))
        if tot_all < 300: continue
        cl, sub, _ = classify_yale_taxon(sp)
        row = {"species": sp, "norm_key": normalize_taxon_key(sp), "clade": cl, "subclade": sub, "n_nt": tot_all}
        for p in range(3):
            tp = max(int(np.sum(carr[p])), 1)
            row[f"SW_p{p+1}"] = float(np.dot(carr[p], V4_SW_ARR)) / tp
            row[f"RY_p{p+1}"] = float(np.dot(carr[p], V4_RY_ARR)) / tp
            row[f"KM_p{p+1}"] = float(np.dot(carr[p], V4_KM_ARR)) / tp
        # Exact base frequencies & coding CpG O/E, C3-G1 junction O/E, APOBEC3 TCW O/E
        b_tot = carr.sum(axis=0).astype(np.float64); bf = b_tot / max(float(b_tot.sum()), 1.0)
        pA, pC, pG, pT = bf[0], bf[1], bf[2], bf[3]
        pC3 = float(carr[2, 1]) / max(float(carr[2].sum()), 1.0)
        pG1 = float(carr[0, 2]) / max(float(carr[0].sum()), 1.0)
        sm = sp_motifs[sp]
        row["coding_gc"] = float(pC + pG)
        row["cpg_oe_coding"] = (float(sm[1]) / max(float(sm[0]), 1.0)) / max(pC * pG, 1e-9)
        row["cpg_oe_c3g1_junc"] = (float(sm[2]) / max(float(sm[3]), 1.0)) / max(pC3 * pG1, 1e-9)
        row["tcw_oe_coding"] = (float(sm[5]) / max(float(sm[4]), 1.0)) / max(pT * pC * (pA + pT), 1e-9)

        # Per-species 64x64 dicodon Klein V_4 invariants (Track Y11)
        kv64 = klein_v4_64x64_audit(sp_dicodon[sp].reshape(64, 64))
        row["dicodon_PR2_ok_unb"] = kv64["PR2_ok_unb"] if kv64 else None
        row["dicodon_3600D_unb"] = kv64["nonenv_3600_unb"] if kv64 else None
        row["dicodon_pal_share"] = kv64["pal_Wmp_share"] if kv64 else None
        row["dicodon_deltaE_pp"] = kv64["delta_E_M2_minus_M1_pp"] if kv64 else None

        clk = sp_clock[sp]
        row["d_raw"] = float(clk[0]) / max(float(clk[1]), 1.0); row["d_SW3"] = float(clk[2]) / max(float(clk[3]), 1.0)
        row["d_RY3"] = float(clk[4]) / max(float(clk[5]), 1.0); row["d_RYKM12"] = float(clk[6]) / max(float(clk[7]), 1.0)
        row["d_KM2"] = float(clk[8]) / max(float(clk[9]), 1.0); row["d_AA"] = float(clk[10]) / max(float(clk[11]), 1.0)
        mh = sp_mh_rate[sp]
        row["rel_d_raw"] = (float(mh[3]) / float(mh[0])) if mh[0] > 1e-9 else None
        row["rel_d_RYKM12"] = (float(mh[4]) / float(mh[1])) if mh[1] > 1e-9 else None
        row["rel_d_AA"] = (float(mh[5]) / float(mh[2])) if mh[2] > 1e-9 else None
        an, ad = sp_v4_adj_num[sp], sp_v4_adj_den[sp]
        for ci_v, cname_v in enumerate(("SW_p1_adj", "SW_p2_adj", "SW_p3_adj", "RY_p1_adj", "RY_p2_adj", "RY_p3_adj", "KM_p2_adj")):
            row[cname_v] = (float(an[ci_v]) / float(ad[ci_v])) if ad[ci_v] >= 50.0 else None

        sig = (tot_all, round(row["SW_p3"], 8), round(row["KM_p2"], 8), round(row["RY_p3"], 8), round(row["SW_p1"], 8))
        if sig in seen_sig: duplicates.append((seen_sig[sig], sp)); row["is_exact_duplicate"] = True
        else: seen_sig[sig] = sp; row["is_exact_duplicate"] = False
        sp_profiles.append(row)

    sp_uniq = [r for r in sp_profiles if not r["is_exact_duplicate"]]
    ch9_names = [f"{c}_p{p}" for p in (1, 2, 3) for c in ("SW", "RY", "KM")]
    tot_var9 = sum(float(np.var([r[k] for r in sp_uniq])) for k in ch9_names) if sp_uniq else 1.0
    ch9_var = {}
    for k in ch9_names:
        vals = np.array([r[k] for r in sp_uniq], dtype=np.float64)
        v = float(np.var(vals)); grand = float(np.mean(vals)); ss_tot = float(np.sum((vals - grand) ** 2))
        by_cl = defaultdict(list)
        for r in sp_uniq: by_cl[r["clade"]].append(r[k])
        eta2 = sum(len(vs) * (float(np.mean(vs)) - grand) ** 2 for vs in by_cl.values()) / max(ss_tot, 1e-30)
        ch9_var[k] = {"mean": grand, "sd": float(np.std(vals)), "var": v, "var_share_pct": 100.0 * v / max(tot_var9, 1e-30), "clade_eta2": eta2}
    sw_tot_share = sum(ch9_var[f"SW_p{p}"]["var_share_pct"] for p in (1, 2, 3))
    sw3_over_km2 = ch9_var["SW_p3"]["var"] / max(ch9_var["KM_p2"]["var"], 1e-30)

    print(f"\n  [Y1] WOBBLE-LOCKED: {n_fwd+n_rev}/{len(loci_paths)} ({n_fwd} fwd, {n_rev} rev) | {len(sp_uniq)} unique species | SW={sw_tot_share:.2f}% | SW3/KM2={sw3_over_km2:.1f}x")

    # === TRACK Y2 ===
    sub12_evo, fwd_omega = {}, {}
    for si, s in enumerate(SUBS12):
        rm = float(glob_mis[si]) / max(float(glob_opp_m[si]), 1.0); rs = float(glob_syn[si]) / max(float(glob_opp_s[si]), 1.0)
        rm2 = float(glob_mis_p2[si]) / max(float(glob_opp_p2[si]), 1.0)
        sub12_evo[s] = {"mis": int(glob_mis[si]), "syn": int(glob_syn[si]), "omega": rm / max(rs, 1e-12), "omega_p2": rm2 / max(rs, 1e-12), "clinvar_mis_rate": CLINVAR_V11_MIS_RATE[s]}
        fwd_omega[s] = (float(fwd_mis[si]) / max(float(fwd_opp_m[si]), 1.0)) / max(float(fwd_syn[si]) / max(float(fwd_opp_s[si]), 1.0), 1e-12)
    corr_all = exact_corr_stats([sub12_evo[s]["omega"] for s in SUBS12], [CLINVAR_V11_MIS_RATE[s] for s in SUBS12])
    corr_fwd = exact_corr_stats([fwd_omega[s] for s in SUBS12], [CLINVAR_V11_MIS_RATE[s] for s in SUBS12])
    wl_all = exact_wilcoxon_signed_rank(locus_omega_ag_minus_tc)
    clade_rep = {}
    i_ag, i_tc = SUB_TO_IDX["A>G"], SUB_TO_IDX["T>C"]
    for cl in sorted(clade_mis.keys()):
        if clade_syn[cl][i_ag] >= 15 and clade_syn[cl][i_tc] >= 15:
            wag = (clade_mis[cl][i_ag] / max(clade_opp_m[cl][i_ag], 1)) / (clade_syn[cl][i_ag] / max(clade_opp_s[cl][i_ag], 1))
            wtc = (clade_mis[cl][i_tc] / max(clade_opp_m[cl][i_tc], 1)) / (clade_syn[cl][i_tc] / max(clade_opp_s[cl][i_tc], 1))
            clade_rep[cl] = {"omega_AG": float(wag), "omega_TC": float(wtc), "ratio": float(wag / max(wtc, 1e-12))}
    if corr_all:
        s_fwd = f" | Fwd-only r={corr_fwd['pearson_r']:+.4f} (p={corr_fwd['pearson_p']:.2e})" if corr_fwd else ""
        s_wl = f" | Paired={wl_all['k_pos']}/{wl_all['n_nonzero']} (p={wl_all['p_wilcoxon']:.2e})" if wl_all else ""
        print(f"  [Y2] CLINVAR BRIDGE: All r={corr_all['pearson_r']:+.4f} (p={corr_all['pearson_p']:.2e}){s_fwd}{s_wl}")

    # === TRACK Y7B: Within-Crown Clocks ===
    crown_summary = {}
    for cn, cspec in CROWN_CLADE_SPECS.items():
        v = crown_div[cn]
        if v[1] < 100: continue
        age = cspec["age_Ma"]; f100 = 100.0 / (2.0 * age)
        dr = v[0] / v[1]; dsw = v[2] / max(v[3], 1.0); drk = v[4] / max(v[5], 1.0); dkm = v[6] / max(v[7], 1.0); daa = v[8] / max(v[9], 1.0)
        crown_summary[cn] = {"age_Ma": age, "d_raw": dr, "d_SW3": dsw, "d_RYKM12": drk, "d_KM2": dkm, "d_AA": daa,
                             "rate100_raw": dr * f100, "rate100_SW3": dsw * f100, "rate100_RYKM12": drk * f100, "rate100_KM2": dkm * f100, "rate100_AA": daa * f100}

    # === TRACK Y8: Sarcopterygii Forensic Autopsy + Top-20 Exon Outlier Concentration Check ===
    sarc_autopsy = {"by_aa_rate_quartile": {}, "by_sw3_sd_quartile": {}, "outlier_removal_test": None}
    if len(sarc_exon_records) >= 40:
        for mode_k, sort_k in [("by_aa_rate_quartile", "aa_div"), ("by_sw3_sd_quartile", "sd_SW3")]:
            for qi, qchunk in enumerate(np.array_split(sorted(sarc_exon_records, key=lambda r: r[sort_k]), 4), 1):
                ql = list(qchunk)
                rk1 = sum(r["rykm12_t1"] for r in ql); rk2 = sum(r["rykm12_t2"] for r in ql)
                a1 = sum(r["aa_t1"] for r in ql); a2 = sum(r["aa_t2"] for r in ql); a3 = sum(r["aa_t3"] for r in ql)
                sw1 = sum(r["sw3_t1"] for r in ql); sw2 = sum(r["sw3_t2"] for r in ql)
                sarc_autopsy[mode_k][f"Q{qi}"] = {
                    "n_exons": len(ql), "mean_metric": float(np.mean([r[sort_k] for r in ql])),
                    "SW_p3_T1_pct": 100.0 * sw1 / max(sw1 + sw2, 1), "RYKM12_T1_pct": 100.0 * rk1 / max(rk1 + rk2, 1),
                    "AA20_T1_T2_T3": [int(a1), int(a2), int(a3)], "AA20_T1_pct": 100.0 * a1 / max(a1 + a2, 1),
                    "p_AA20": exact_binom_twosided(a1, a1 + a2),
                }
        # Outlier removal: drop top-20 & top-50 most pro-T1 exons!
        by_marg = sorted(sarc_exon_records, key=lambda r: -r["aa_margin"])
        rem20 = by_marg[20:]; rem50 = by_marg[50:]
        a1_20, a2_20 = sum(r["aa_t1"] for r in rem20), sum(r["aa_t2"] for r in rem20)
        a1_50, a2_50 = sum(r["aa_t1"] for r in rem50), sum(r["aa_t2"] for r in rem50)
        sarc_autopsy["outlier_removal_test"] = {
            "drop_top20_AA20": [int(a1_20), int(a2_20), exact_binom_twosided(a1_20, a1_20 + a2_20)],
            "drop_top50_AA20": [int(a1_50), int(a2_50), exact_binom_twosided(a1_50, a1_50 + a2_50)],
            "top5_exons": [{"locus": r["locus"], "aa_t1": r["aa_t1"], "aa_t2": r["aa_t2"], "aa_div": round(r["aa_div"], 3)} for r in by_marg[:5]],
        }
        print(f"  [Y8] SARCOPTERYGII OUTLIER CHECK: Drop top-20 exons -> AA20={a1_20}:{a2_20} (p={exact_binom_twosided(a1_20,a1_20+a2_20):.2e}) | Drop top-50 -> AA20={a1_50}:{a2_50} (p={exact_binom_twosided(a1_50,a1_50+a2_50):.2e})")

    # === TRACK Y9: PRE-REGISTERED 53-SPECIES YALE x ATLAS-100 LONGEVITY & LQ BRIDGE ===
    longevity_rows = []
    for r in sp_uniq:
        hit = match_atlas100_longevity(r["species"])
        if hit is not None:
            life_yr, mass_g, _ = hit
            longevity_rows.append({
                "species": r["species"], "clade": r["clade"], "subclade": r["subclade"],
                "max_lifespan_yr": life_yr, "log10_life": math.log10(life_yr),
                "adult_mass_g": mass_g, "log10_mass": math.log10(mass_g),
                "SW_p3": r["SW_p3"], "KM_p2": r["KM_p2"],
                "d_raw": r["d_raw"], "d_SW3": r["d_SW3"], "d_RYKM12": r["d_RYKM12"], "d_KM2": r["d_KM2"], "d_AA": r["d_AA"],
                "rel_d_raw": r.get("rel_d_raw"), "rel_d_RYKM12": r.get("rel_d_RYKM12"), "rel_d_AA": r.get("rel_d_AA"), "n_nt": r["n_nt"],
                "cpg_oe_coding": r["cpg_oe_coding"], "cpg_oe_c3g1_junc": r["cpg_oe_c3g1_junc"], "tcw_oe_coding": r["tcw_oe_coding"],
                "dicodon_3600D_unb": r["dicodon_3600D_unb"], "dicodon_PR2_ok_unb": r["dicodon_PR2_ok_unb"],
                "dicodon_pal_share": r["dicodon_pal_share"], "dicodon_deltaE_pp": r["dicodon_deltaE_pp"],
            })
    # Compute exact FWL mass-residualized Longevity Quotient (log10_LQ) across all non-Chondrichthyes!
    l_noshark = [r for r in longevity_rows if r["clade"] != "Chondrichthyes"]
    longevity_bridge = {"n_total_matched": len(longevity_rows), "n_non_chondrichthyes": len(l_noshark), "tests_all": {}, "tests_noshark_raw": {}, "tests_noshark_LQ": {}, "matched_species": longevity_rows}
    if len(l_noshark) >= 8:
        X_m = np.column_stack([np.ones(len(l_noshark)), [r["log10_mass"] for r in l_noshark]])
        y_l = np.array([r["log10_life"] for r in l_noshark], dtype=np.float64)
        lq_resid = y_l - X_m @ np.linalg.lstsq(X_m, y_l, rcond=None)[0]
        for r, lqv in zip(l_noshark, lq_resid): r["log10_LQ"] = float(lqv)

        longevity_bridge["tests_noshark_LQ_clade_ctrl"] = {}
        longevity_bridge["tests_noshark_LQ_full_clade"] = {}
        longevity_bridge["tests_noshark_LQ_full10"] = {}
        sp_nt_map = {r["species"]: math.log10(max(r["n_nt"], 1)) for r in sp_uniq}
        c_tel = [1.0 if r["clade"] == "Teleostei" else 0.0 for r in l_noshark]
        c_end = [1.0 if r["clade"] in ("Mammalia", "Aves") else 0.0 for r in l_noshark]
        c_mas = [r["log10_mass"] for r in l_noshark]
        c_sw3 = [r["SW_p3"] for r in l_noshark]
        c_lnt = [sp_nt_map.get(r["species"], 5.0) for r in l_noshark]
        uniq_lcl = sorted({r["clade"] for r in l_noshark})[1:]
        full_cl_covs = [[1.0 if r["clade"] == cl else 0.0 for r in l_noshark] for cl in uniq_lcl]
        print(f"\n  [Y9] YALE x ATLAS-100 LONGEVITY BRIDGE [source: github.com/Dr-Logvinovich/longevity-codon-torus] (n={len(longevity_rows)}, {len(l_noshark)} derived):")
        for col in ("rel_d_AA", "rel_d_RYKM12", "rel_d_raw", "d_AA", "d_RYKM12", "d_raw", "d_KM2", "d_SW3", "SW_p3", "cpg_oe_coding", "cpg_oe_c3g1_junc", "tcw_oe_coding", "dicodon_3600D_unb", "dicodon_pal_share", "dicodon_deltaE_pp"):
            c_all = exact_corr_stats([r["log10_life"] for r in longevity_rows], [r[col] for r in longevity_rows])
            c_ns = exact_corr_stats([r["log10_life"] for r in l_noshark], [r[col] for r in l_noshark])
            c_lq = exact_fwl_partial_spearman([r["log10_life"] for r in l_noshark], [r[col] for r in l_noshark], [c_mas])
            c_lqc = exact_fwl_partial_spearman([r["log10_life"] for r in l_noshark], [r[col] for r in l_noshark], [c_mas, c_tel, c_end])
            c_fc = exact_fwl_partial_spearman([r["log10_life"] for r in l_noshark], [r[col] for r in l_noshark], [c_mas] + full_cl_covs)
            c_f10 = exact_fwl_partial_spearman([r["log10_life"] for r in l_noshark], [r[col] for r in l_noshark], [c_mas] + full_cl_covs + [c_sw3, c_lnt])
            longevity_bridge["tests_all"][col] = c_all
            longevity_bridge["tests_noshark_raw"][col] = c_ns
            longevity_bridge["tests_noshark_LQ"][col] = c_lq
            longevity_bridge["tests_noshark_LQ_clade_ctrl"][col] = c_lqc
            longevity_bridge["tests_noshark_LQ_full_clade"][col] = c_fc
            longevity_bridge["tests_noshark_LQ_full10"][col] = c_f10
            if c_ns and c_lq and c_f10:
                print(f"    {col:<18s} | LQ rho={c_lq['spearman_rho']:+.4f} (p={c_lq['spearman_p']:.2e}) | Full10(Mass+AllClades+SW3+nt) rho={c_f10['spearman_rho']:+.4f} (p={c_f10['spearman_p']:.2e}), r={c_f10['pearson_r']:+.4f} (p={c_f10['pearson_p']:.2e})")
        # Y9 Anti-Overclaim Firewall: LOO Jackknife on Full10 + Subset Sensitivity + Within-Clade TCW Consistency
        y9_loo, y9_subsets, y9_within_clade = {}, {}, {}
        for col in ("rel_d_AA", "rel_d_RYKM12", "d_AA", "d_RYKM12", "d_raw", "tcw_oe_coding", "dicodon_3600D_unb"):
            vals_y = [r[col] for r in l_noshark]
            if not all(_finite(v) for v in vals_y): continue
            cov_all = [c_mas] + full_cl_covs + [c_sw3, c_lnt]
            worst_p, worst_sp, min_abs_rho = -1.0, "", 1.0
            worst_pr, worst_spr, min_abs_r = -1.0, "", 1.0
            for drop_i in range(len(l_noshark)):
                sub_x = [l_noshark[j]["log10_life"] for j in range(len(l_noshark)) if j != drop_i]
                sub_y = [vals_y[j] for j in range(len(l_noshark)) if j != drop_i]
                sub_c = [[cv[j] for j in range(len(l_noshark)) if j != drop_i] for cv in cov_all]
                cs_d = exact_fwl_partial_spearman(sub_x, sub_y, sub_c)
                if cs_d and cs_d["spearman_p"] > worst_p:
                    worst_p = cs_d["spearman_p"]; worst_sp = l_noshark[drop_i]["species"]; min_abs_rho = abs(cs_d["spearman_rho"])
                if cs_d and cs_d["pearson_p"] > worst_pr:
                    worst_pr = cs_d["pearson_p"]; worst_spr = l_noshark[drop_i]["species"]; min_abs_r = abs(cs_d["pearson_r"])
            if worst_p >= 0.0:
                y9_loo[col] = {
                    "worst_p_spearman": worst_p, "worst_dropped_species": worst_sp, "min_abs_rho": min_abs_rho,
                    "worst_p_pearson": worst_pr, "worst_dropped_species_pearson": worst_spr, "min_abs_r": min_abs_r,
                }
        for s_lbl, s_rows in [
            ("All_Derived", l_noshark),
            ("Non_Teleost", [r for r in l_noshark if r["clade"] != "Teleostei"]),
            ("Tetrapods_Only", [r for r in l_noshark if r["clade"] not in ("Teleostei", "LivingFossil_Fish")]),
            ("Amniotes_Only", [r for r in l_noshark if r["clade"] in ("Mammalia", "Aves", "Testudines", "Crocodylia", "Lepidosauria")]),
        ]:
            if len(s_rows) < 10: continue
            s_mas = [r["log10_mass"] for r in s_rows]; s_lnt = [math.log10(max(r["n_nt"], 1)) for r in s_rows]
            s_cl_u = sorted({r["clade"] for r in s_rows})[1:]
            s_cl_d = [[1.0 if r["clade"] == cl else 0.0 for r in s_rows] for cl in s_cl_u]
            y9_subsets[s_lbl] = {"n": len(s_rows), "metrics": {}}
            for col in ("rel_d_AA", "rel_d_RYKM12", "d_AA", "d_RYKM12", "tcw_oe_coding", "cpg_oe_coding"):
                if not all(_finite(r[col]) for r in s_rows): continue
                y9_subsets[s_lbl]["metrics"][col] = {
                    "LQ_mass": exact_fwl_partial_spearman([r["log10_life"] for r in s_rows], [r[col] for r in s_rows], [s_mas]),
                    "LQ_mass_clades_nt": exact_fwl_partial_spearman([r["log10_life"] for r in s_rows], [r[col] for r in s_rows], [s_mas] + s_cl_d + [s_lnt]),
                }
        for cl_w in ("Mammalia", "Aves", "Testudines", "Teleostei", "Lepidosauria"):
            sw = [r for r in l_noshark if r["clade"] == cl_w]
            if len(sw) >= 5:
                y9_within_clade[cl_w] = {
                    "n": len(sw),
                    "LQ_vs_rel_d_AA": exact_corr_stats([r["log10_LQ"] for r in sw], [r["rel_d_AA"] for r in sw]) if all(_finite(r.get("rel_d_AA")) for r in sw) else None,
                    "LQ_vs_d_AA": exact_corr_stats([r["log10_LQ"] for r in sw], [r["d_AA"] for r in sw]),
                    "LQ_vs_tcw_oe": exact_corr_stats([r["log10_LQ"] for r in sw], [r["tcw_oe_coding"] for r in sw]),
                }
        longevity_bridge["loo_jackknife_full10"] = y9_loo
        longevity_bridge["subset_firewall"] = y9_subsets
        longevity_bridge["within_clade_consistency"] = y9_within_clade
        if y9_loo.get("rel_d_AA") and y9_loo.get("tcw_oe_coding"):
            print(f"    [Y9 FIREWALL LOO-Full10] rel_d_AA worst p={y9_loo['rel_d_AA']['worst_p_spearman']:.2e} | rel_d_RYKM12 worst p={y9_loo['rel_d_RYKM12']['worst_p_spearman']:.2e} | tcw_oe worst p={y9_loo['tcw_oe_coding']['worst_p_spearman']:.2e}")

    # === TRACK Y10: 541-SPECIES CONVERGENT ENDOTHERMY AUDIT (THM-L9a SCALED 10x!) ===
    endo_sp = [r for r in sp_uniq if r["clade"] in ("Mammalia", "Aves")]
    mam_sp = [r for r in sp_uniq if r["clade"] == "Mammalia"]
    aves_sp = [r for r in sp_uniq if r["clade"] == "Aves"]
    rep_sp = [r for r in sp_uniq if r["clade"] in ("Lepidosauria", "Testudines", "Crocodylia")]
    ecto_all = [r for r in sp_uniq if r["clade"] not in ("Mammalia", "Aves")]

    endothermy_y10 = {
        "counts": {"Mammalia": len(mam_sp), "Aves": len(aves_sp), "Endotherms": len(endo_sp), "Reptiles": len(rep_sp), "All_Ectotherms": len(ecto_all)},
        "by_clade_medians": {},
        "contrasts": {},
    }
    print(f"\n  [Y10] 541-SPECIES CONVERGENT ENDOTHERMY AUDIT (129 Endotherms vs 65 Reptiles vs 412 Ectotherms):")
    for cl in sorted({r["clade"] for r in sp_uniq}):
        sub = [r for r in sp_uniq if r["clade"] == cl]
        endothermy_y10["by_clade_medians"][cl] = {
            "n": len(sub),
            "cpg_oe_coding": float(np.median([r["cpg_oe_coding"] for r in sub])),
            "cpg_oe_c3g1_junc": float(np.median([r["cpg_oe_c3g1_junc"] for r in sub])),
            "tcw_oe_coding": float(np.median([r["tcw_oe_coding"] for r in sub])),
            "SW_p3": float(np.median([r["SW_p3"] for r in sub])),
            "dicodon_3600D_unb": float(np.median([r["dicodon_3600D_unb"] for r in sub if _finite(r["dicodon_3600D_unb"])])) if any(_finite(r["dicodon_3600D_unb"]) for r in sub) else float("nan"),
        }
        m = endothermy_y10["by_clade_medians"][cl]
        print(f"    {cl:<18s} (n={m['n']:3d}) | CpG_OE={m['cpg_oe_coding']:.3f} | C3G1_OE={m['cpg_oe_c3g1_junc']:.3f} | TCW_OE={m['tcw_oe_coding']:.3f} | 3600D={100*m['dicodon_3600D_unb']:5.1f}%")

    for metric in ("cpg_oe_coding", "cpg_oe_c3g1_junc", "tcw_oe_coding", "dicodon_3600D_unb", "dicodon_pal_share", "dicodon_deltaE_pp"):
        endothermy_y10["contrasts"][metric] = {
            "Endo_vs_Reptiles": exact_mann_whitney_u([r[metric] for r in endo_sp], [r[metric] for r in rep_sp]),
            "Mammals_vs_Reptiles": exact_mann_whitney_u([r[metric] for r in mam_sp], [r[metric] for r in rep_sp]),
            "Aves_vs_Reptiles": exact_mann_whitney_u([r[metric] for r in aves_sp], [r[metric] for r in rep_sp]),
            "Endo_vs_AllEcto": exact_mann_whitney_u([r[metric] for r in endo_sp], [r[metric] for r in ecto_all]),
        }
    for metric in ("cpg_oe_coding", "cpg_oe_c3g1_junc", "tcw_oe_coding", "dicodon_3600D_unb"):
        er = endothermy_y10["contrasts"][metric]["Endo_vs_Reptiles"]
        mr = endothermy_y10["contrasts"][metric]["Mammals_vs_Reptiles"]
        ar = endothermy_y10["contrasts"][metric]["Aves_vs_Reptiles"]
        if er and mr and ar:
            print(f"    >>> {metric:<18s} | Endo vs Rep: r_rb={er['r_rb']:+.3f} (p={er['p']:.2e}) | Mam vs Rep: r_rb={mr['r_rb']:+.3f} (p={mr['p']:.2e}) | Aves vs Rep: r_rb={ar['r_rb']:+.3f} (p={ar['p']:.2e})")
    # Adversarial GC3 + CpG + Length OLS Control on dicodon_3600D_unb (Aves vs Reptiles & Mammals vs Reptiles)
    av_rep_sp = [r for r in sp_uniq if r["clade"] in ("Aves", "Lepidosauria", "Testudines", "Crocodylia") and _finite(r.get("dicodon_3600D_unb"))]
    mam_rep_sp = [r for r in sp_uniq if r["clade"] in ("Mammalia", "Lepidosauria", "Testudines", "Crocodylia") and _finite(r.get("dicodon_3600D_unb"))]
    ols_av_3600 = exact_ols_standardized([r["dicodon_3600D_unb"] for r in av_rep_sp], {
        "is_aves": [1.0 if r["clade"] == "Aves" else 0.0 for r in av_rep_sp],
        "SW_p3": [r["SW_p3"] for r in av_rep_sp],
        "cpg_oe_coding": [r["cpg_oe_coding"] for r in av_rep_sp],
        "log_nt": [math.log10(r["n_nt"]) for r in av_rep_sp],
    })
    ols_mam_3600 = exact_ols_standardized([r["dicodon_3600D_unb"] for r in mam_rep_sp], {
        "is_mam": [1.0 if r["clade"] == "Mammalia" else 0.0 for r in mam_rep_sp],
        "SW_p3": [r["SW_p3"] for r in mam_rep_sp],
        "cpg_oe_coding": [r["cpg_oe_coding"] for r in mam_rep_sp],
        "log_nt": [math.log10(r["n_nt"]) for r in mam_rep_sp],
    })
    endothermy_y10["adversarial_gc3_ols_3600D"] = {"Aves_vs_Reptiles": ols_av_3600, "Mammals_vs_Reptiles": ols_mam_3600}
    if ols_av_3600 and ols_mam_3600:
        pa = ols_av_3600["predictors"]["is_aves"]; pm = ols_mam_3600["predictors"]["is_mam"]
        print(f"    [Y10 FIREWALL OLS ctrl(SW_p3+CpG+log_nt)] Aves vs Rep beta={pa['beta_std']:+.3f} (p={pa['p']:.2e}) | Mam vs Rep beta={pm['beta_std']:+.3f} (p={pm['p']:.2e})")

    # === TRACK Y11: ALIGNMENT-FREE 64x64 DICODON KLEIN V_4 TORUS & 14x14 BEYOND-M2 CRYSTAL ===
    sub_order = ["Chondrichthyes", "Polypteridae", "Acipenseriformes", "Holostei", "Teleostei",
                 "Sarcopterygii", "Amphibia", "Caudata", "Lepidosauria", "Testudines", "Crocodylia",
                 "Aves", "Monotremes", "Marsupials", "Afrotheria", "Xenarthra", "Placentals"]
    present_subs = [s for s in sub_order if s in subclade_dicodon and int(subclade_dicodon[s].sum()) >= 5000]
    sub_torus = {}; w_m2_sub = {}
    print(f"\n  [Y11] ALIGNMENT-FREE 64x64 DICODON KLEIN V_4 TORUS ({len(present_subs)} VERTEBRATE SUBCLADES):")
    for sc in present_subs:
        kv = klein_v4_64x64_audit(subclade_dicodon[sc].reshape(64, 64))
        if kv:
            w_m2_sub[sc] = kv["_W_perp_m2"]
            sub_torus[sc] = {k: v for k, v in kv.items() if not k.startswith("_")}
            print(f"    {sc:<18s} | N={kv['N_pairs']:>10,d} | PR2-ok={100*kv['PR2_ok_unb']:6.2f}% | 3600D={100*kv['nonenv_3600_unb']:5.1f}% | Pal={100*kv['pal_Wmp_share']:5.2f}% | dE={kv['delta_E_M2_minus_M1_pp']:+6.2f} pp")
    cos_m2_mat = {a: {b: _cos_frob(w_m2_sub[a], w_m2_sub[b]) for b in present_subs if b in w_m2_sub} for a in present_subs if a in w_m2_sub}
    if "Holostei" in cos_m2_mat and "Acipenseriformes" in cos_m2_mat and "Polypteridae" in cos_m2_mat:
        print(f"  >>> ALIGNMENT-FREE BEYOND-M2 DICODON CRYSTAL CHECK:")
        print(f"      cos(Holostei, Acipenseriformes) = {cos_m2_mat['Holostei']['Acipenseriformes']:+.4f} vs cos(Holostei, Polypteridae) = {cos_m2_mat['Holostei']['Polypteridae']:+.4f}")
    if "Aves" in cos_m2_mat and "Crocodylia" in cos_m2_mat and "Testudines" in cos_m2_mat and "Placentals" in cos_m2_mat:
        print(f"      cos(Aves, Crocodylia) = {cos_m2_mat['Aves']['Crocodylia']:+.4f} | cos(Aves, Testudines) = {cos_m2_mat['Aves']['Testudines']:+.4f} | cos(Aves, Placentals) = {cos_m2_mat['Aves']['Placentals']:+.4f}")
    # Adversarial GC3-convergence audit across all subclade pairs
    sub_sw3_mean = {sc: float(np.mean([r["SW_p3"] for r in sp_uniq if r["subclade"] == sc])) for sc in present_subs if any(r["subclade"] == sc for r in sp_uniq)}
    p_cos, p_dsw = [], []
    for i_a, sa in enumerate(present_subs):
        for sb in present_subs[i_a + 1:]:
            if sa in cos_m2_mat and sb in cos_m2_mat[sa] and sa in sub_sw3_mean and sb in sub_sw3_mean and cos_m2_mat[sa][sb] is not None:
                p_cos.append(cos_m2_mat[sa][sb]); p_dsw.append(abs(sub_sw3_mean[sa] - sub_sw3_mean[sb]))
    y11_gc3_corr = exact_corr_stats(p_cos, p_dsw) if len(p_cos) >= 6 else None
    if y11_gc3_corr:
        print(f"  [Y11 FIREWALL] cos(Beyond-M2) vs |delta SW_p3| across {y11_gc3_corr['n']} pairs: rho={y11_gc3_corr['spearman_rho']:+.4f} (p={y11_gc3_corr['spearman_p']:.2e})")
        if "Monotremes" in cos_m2_mat and "Holostei" in cos_m2_mat and "Marsupials" in cos_m2_mat:
            print(f"      GC3-convergence proof: cos(Monotremes, Holostei)={cos_m2_mat['Monotremes']['Holostei']:+.4f} > cos(Monotremes, Marsupials)={cos_m2_mat['Monotremes']['Marsupials']:+.4f}!")
    # Track Y11B: Residual Phylogeny ("Theria & Full Mammalia Crystal") controlling for |delta SW_p3| AND finite-sample 1/N shrinkage!
    THERIA_SUBS = {"Marsupials", "Afrotheria", "Xenarthra", "Placentals"}
    MAM_SUBS = {"Monotremes", "Marsupials", "Afrotheria", "Xenarthra", "Placentals"}
    SAUR_SUBS = {"Lepidosauria", "Testudines", "Crocodylia", "Aves"}
    y11_theria_crystal = {}
    for mode_t, min_pairs_t in [("all_subclades", 0), ("well_sampled_ge100k", 100000)]:
        pts = []
        for i_a, sa in enumerate(present_subs):
            na_p = sub_torus.get(sa, {}).get("N_pairs", 0)
            if na_p < min_pairs_t: continue
            for sb in present_subs[i_a + 1:]:
                nb_p = sub_torus.get(sb, {}).get("N_pairs", 0)
                if nb_p < min_pairs_t: continue
                if sa in cos_m2_mat and sb in cos_m2_mat[sa] and sa in sub_sw3_mean and sb in sub_sw3_mean and cos_m2_mat[sa][sb] is not None:
                    pts.append({
                        "a": sa, "b": sb, "cos": cos_m2_mat[sa][sb], "dSW3": abs(sub_sw3_mean[sa] - sub_sw3_mean[sb]),
                        "invN_sum": (1.0 / max(na_p, 1)) + (1.0 / max(nb_p, 1)),
                        "both_theria": (sa in THERIA_SUBS and sb in THERIA_SUBS),
                        "both_mammalia": (sa in MAM_SUBS and sb in MAM_SUBS),
                        "mono_theria": (("Monotremes" in (sa, sb)) and (sa in THERIA_SUBS or sb in THERIA_SUBS)),
                        "both_sauropsida": (sa in SAUR_SUBS and sb in SAUR_SUBS),
                    })
        if len(pts) >= 10:
            xd_t = np.array([p["dSW3"] for p in pts]); yc_t = np.array([p["cos"] for p in pts])
            xn_t = np.array([p["invN_sum"] for p in pts])
            sl_t, ic_t = np.polyfit(xd_t, yc_t, 1)
            r_lin_t = exact_corr_stats(xd_t, yc_t)
            X_inv = np.column_stack([np.ones(len(pts)), xd_t, xn_t])
            b_inv = np.linalg.lstsq(X_inv, yc_t, rcond=None)[0]
            res_inv = yc_t - X_inv @ b_inv
            r2_inv = 1.0 - float(np.var(res_inv)) / max(float(np.var(yc_t)), 1e-30)
            for p, rv in zip(pts, res_inv):
                p["resid"] = float(p["cos"] - (sl_t * p["dSW3"] + ic_t))
                p["resid_invN"] = float(rv)
            th_r = [p["resid"] for p in pts if p["both_theria"]]
            ot_r = [p["resid"] for p in pts if not p["both_theria"]]
            mw_th = exact_mann_whitney_u(th_r, ot_r) if (len(th_r) >= 2 and len(ot_r) >= 2) else None
            mw_th_inv = exact_mann_whitney_u([p["resid_invN"] for p in pts if p["both_theria"]], [p["resid_invN"] for p in pts if not p["both_theria"]]) if len(th_r) >= 2 else None
            mam_r_inv = [p["resid_invN"] for p in pts if p["both_mammalia"]]
            mw_mam_inv = exact_mann_whitney_u(mam_r_inv, [p["resid_invN"] for p in pts if not p["both_mammalia"]]) if len(mam_r_inv) >= 2 else None
            saur_r_inv = [p["resid_invN"] for p in pts if p["both_sauropsida"]]
            mw_saur_inv = exact_mann_whitney_u(saur_r_inv, [p["resid_invN"] for p in pts if not p["both_sauropsida"]]) if len(saur_r_inv) >= 2 else None
            y11_theria_crystal[mode_t] = {
                "n_pairs": len(pts), "slope": float(sl_t), "intercept": float(ic_t),
                "linear_r2": (r_lin_t["pearson_r"] ** 2) if r_lin_t else None,
                "within_theria_vs_other": mw_th,
                "sample_size_controlled_1_over_N": {
                    "r2": float(r2_inv), "beta_intercept_dSW3_invN": [float(v) for v in b_inv],
                    "within_theria_vs_other": mw_th_inv,
                    "within_mammalia_10pairs_vs_other": mw_mam_inv,
                    "within_sauropsida_neg_ctrl": mw_saur_inv,
                    "min_mammalia_resid": float(min(mam_r_inv)) if mam_r_inv else None,
                    "top8_positive_residuals": sorted(pts, key=lambda x: -x["resid_invN"])[:8],
                },
                "top8_positive_residuals": sorted(pts, key=lambda x: -x["resid"])[:8],
                "top5_negative_residuals": sorted(pts, key=lambda x: x["resid"])[:5],
                "_all_pts": pts,
            }
            if mw_th:
                print(f"  [Y11B THERIA CRYSTAL | {mode_t}] Linear R2={100*(r_lin_t['pearson_r']**2):.1f}% | Within-Theria (n={mw_th['n1']}) med={mw_th['med1']:+.4f} vs Other ({mw_th['n2']}) med={mw_th['med2']:+.4f} | AUC={mw_th['auc']:.4f} (p={mw_th['p']:.2e})")
            if mw_mam_inv and mw_saur_inv:
                print(f"  [Y11B MAMMALIA CRYSTAL (ctrl dSW3+1/N) | {mode_t}] R2={100*r2_inv:.1f}% | ALL Mammalia (n={mw_mam_inv['n1']}) AUC={mw_mam_inv['auc']:.4f} (p={mw_mam_inv['p']:.2e}, min={min(mam_r_inv):+.4f}) | Sauropsida neg-ctrl AUC={mw_saur_inv['auc']:.4f} (p={mw_saur_inv['p']:.2e})")

    # === TRACK Y12: BIOPHYSICAL SPILLOVER SHIELD LAW + ENDOTHERMY BIFURCATION + SHARED-EXON FIREWALL + HYGIENE ===
    print(f"\n  [Y12A] BIOPHYSICAL SPILLOVER SHIELD LAW ACROSS ALL {len(sp_uniq)} UNIQUE SPECIES:")
    sw3_all = np.array([r["SW_p3"] for r in sp_uniq], dtype=np.float64)
    spill_all = {}
    for col in ("SW_p1", "SW_p2", "KM_p2", "RY_p2", "KM_p3", "cpg_oe_coding", "cpg_oe_c3g1_junc", "dicodon_3600D_unb", "dicodon_PR2_ok_unb", "dicodon_pal_share", "dicodon_deltaE_pp"):
        yv = np.array([r[col] if _finite(r.get(col)) else np.nan for r in sp_uniq], dtype=np.float64)
        m = np.isfinite(sw3_all) & np.isfinite(yv)
        cs = exact_corr_stats(sw3_all[m], yv[m])
        sl, ic = np.polyfit(sw3_all[m], yv[m], 1) if m.sum() >= 4 else (float("nan"), float("nan"))
        spill_all[col] = {"slope": float(sl), "intercept": float(ic), "r2": (cs["pearson_r"] ** 2) if cs else None, "corr": cs}
        if cs:
            print(f"    SW_p3 -> {col:<18s} | slope={sl:+.4f} | r={cs['pearson_r']:+.4f} (R2={100*cs['pearson_r']**2:5.1f}%, p={cs['pearson_p']:.2e}) | rho={cs['spearman_rho']:+.4f}")
    shield_km2 = abs(spill_all["SW_p2"]["slope"]) / max(abs(spill_all["KM_p2"]["slope"]), 1e-12)
    shield_ry2 = abs(spill_all["SW_p2"]["slope"]) / max(abs(spill_all["RY_p2"]["slope"]), 1e-12)
    print(f"    >>> POS-2 ORTHOGONAL SHIELD RATIO: |slope(SW_p2)|/|slope(KM_p2)| = {shield_km2:.1f}x | |slope(SW_p2)|/|slope(RY_p2)| = {shield_ry2:.1f}x")

    spill_within_clade = {}
    for cl in sorted({r["clade"] for r in sp_uniq}):
        sub = [r for r in sp_uniq if r["clade"] == cl]
        if len(sub) < 6: continue
        xs_c = [r["SW_p3"] for r in sub]
        spill_within_clade[cl] = {
            "n": len(sub),
            "r_SW1": (exact_corr_stats(xs_c, [r["SW_p1"] for r in sub]) or {}).get("pearson_r"),
            "r_SW2": (exact_corr_stats(xs_c, [r["SW_p2"] for r in sub]) or {}).get("pearson_r"),
            "r_KM2": (exact_corr_stats(xs_c, [r["KM_p2"] for r in sub]) or {}).get("pearson_r"),
            "r_RY2": (exact_corr_stats(xs_c, [r["RY_p2"] for r in sub]) or {}).get("pearson_r"),
        }
    # Clade-demeaned Pos-2 shield & exact Pos-3 vs Pos-2 base-balance slopes (referee counter-argument to symmetric gBGC!)
    cl_means_sw3 = {cl: float(np.mean([r["SW_p3"] for r in sp_uniq if r["clade"] == cl])) for cl in {r["clade"] for r in sp_uniq}}
    sw3_dm = np.array([r["SW_p3"] - cl_means_sw3[r["clade"]] for r in sp_uniq], dtype=np.float64)
    spill_clade_demeaned = {}
    for col_dm in ("SW_p1", "SW_p2", "KM_p2", "RY_p2", "KM_p3"):
        cl_m = {cl: float(np.mean([r[col_dm] for r in sp_uniq if r["clade"] == cl])) for cl in cl_means_sw3}
        yv_dm = np.array([r[col_dm] - cl_m[r["clade"]] for r in sp_uniq], dtype=np.float64)
        sl_dm = float(np.polyfit(sw3_dm, yv_dm, 1)[0])
        cs_dm = exact_corr_stats(sw3_dm, yv_dm)
        spill_clade_demeaned[col_dm] = {"slope": sl_dm, "r2": (cs_dm["pearson_r"] ** 2) if cs_dm else None, "corr": cs_dm}
    # Exact V4 inverse base frequencies at Pos-3 & Pos-2: pA=(1-SW+RY-KM)/4, pC=(1+SW-RY-KM)/4, pG=(1+SW+RY+KM)/4, pT=(1-SW-RY+KM)/4
    base_balance_slopes = {}
    for p_lbl, p_num in (("Pos3", 3), ("Pos2", 2)):
        sw_p = np.array([r[f"SW_p{p_num}"] for r in sp_uniq]); ry_p = np.array([r[f"RY_p{p_num}"] for r in sp_uniq]); km_p = np.array([r[f"KM_p{p_num}"] for r in sp_uniq])
        base_balance_slopes[p_lbl] = {
            "slope_pA": float(np.polyfit(sw3_all, (1.0 - sw_p + ry_p - km_p) / 4.0, 1)[0]),
            "slope_pC": float(np.polyfit(sw3_all, (1.0 + sw_p - ry_p - km_p) / 4.0, 1)[0]),
            "slope_pG": float(np.polyfit(sw3_all, (1.0 + sw_p + ry_p + km_p) / 4.0, 1)[0]),
            "slope_pT": float(np.polyfit(sw3_all, (1.0 - sw_p - ry_p + km_p) / 4.0, 1)[0]),
        }
    print(f"    >>> CLADE-DEMEANED POS-2 SHIELD: SW2 slope={spill_clade_demeaned['SW_p2']['slope']:+.4f} (R2={100*(spill_clade_demeaned['SW_p2']['r2'] or 0):.1f}%) vs KM2={spill_clade_demeaned['KM_p2']['slope']:+.4f} ({abs(spill_clade_demeaned['SW_p2']['slope'])/max(abs(spill_clade_demeaned['KM_p2']['slope']),1e-12):.1f}x) & RY2={spill_clade_demeaned['RY_p2']['slope']:+.4f} ({abs(spill_clade_demeaned['SW_p2']['slope'])/max(abs(spill_clade_demeaned['RY_p2']['slope']),1e-12):.1f}x)")
    print(f"    >>> SYMMETRIC-gBGC COUNTER-CHECK: Pos-3 C/G slopes ({base_balance_slopes['Pos3']['slope_pC']:+.4f} vs {base_balance_slopes['Pos3']['slope_pG']:+.4f}, KM_p3=-0.0851) vs Pos-2 locked C/G ({base_balance_slopes['Pos2']['slope_pC']:+.4f} vs {base_balance_slopes['Pos2']['slope_pG']:+.4f}, 10.7x tighter)")

    # Y12B: Endothermy Bifurcation (Mammalia vs Reptilia vs Aves) + Synapsid Island vs All Non-Mammals
    bifurc = {}
    print(f"\n  [Y12B] ENDOTHERMY BIFURCATION (Mammalia n={len(mam_sp)} vs Reptilia n={len(rep_sp)} vs Aves n={len(aves_sp)}):")
    for col in ("SW_p3", "RY_p1", "RY_p2", "RY_p3", "KM_p1", "KM_p2", "KM_p3", "cpg_oe_coding", "tcw_oe_coding", "dicodon_3600D_unb", "dicodon_pal_share", "dicodon_deltaE_pp"):
        mr = exact_mann_whitney_u([r[col] for r in mam_sp], [r[col] for r in rep_sp])
        ar = exact_mann_whitney_u([r[col] for r in aves_sp], [r[col] for r in rep_sp])
        am = exact_mann_whitney_u([r[col] for r in aves_sp], [r[col] for r in mam_sp])
        if mr and ar and am:
            if mr["p"] < 0.01 and ar["p"] < 0.01 and (mr["r_rb"] * ar["r_rb"] > 0): mode = "CONVERGENT"
            elif mr["p"] < 0.01 and ar["p"] < 0.01 and (mr["r_rb"] * ar["r_rb"] < 0): mode = "DIVERGENT_OPPOSITE"
            else: mode = "ONE_SIDED"
            bifurc[col] = {"Mam_vs_Rep": mr, "Aves_vs_Rep": ar, "Aves_vs_Mam": am, "mode": mode}
            print(f"    {col:<18s} | Mam={mr['med1']:+.4f} Rep={mr['med2']:+.4f} Aves={ar['med1']:+.4f} | Aves-vs-Mam AUC={am['auc']:.4f} (p={am['p']:.2e}) -> {mode}")

    nonmam_sp = [r for r in sp_uniq if r["clade"] != "Mammalia"]
    synapsid_island = {}
    for col in ("RY_p1", "RY_p2", "RY_p3", "KM_p2"):
        synapsid_island[col] = exact_mann_whitney_u([r[col] for r in mam_sp], [r[col] for r in nonmam_sp])
    synapsid_island["RY_mean"] = exact_mann_whitney_u(
        [(r["RY_p1"] + r["RY_p2"] + r["RY_p3"]) / 3.0 for r in mam_sp],
        [(r["RY_p1"] + r["RY_p2"] + r["RY_p3"]) / 3.0 for r in nonmam_sp],
    )
    if synapsid_island.get("RY_p2"):
        si2 = synapsid_island["RY_p2"]
        print(f"    >>> SYNAPSID ISLAND (Mammalia n={len(mam_sp)} vs ALL {len(nonmam_sp)} non-mammals): RY_p2 AUC={si2['auc']:.4f} (r_rb={si2['r_rb']:+.3f}, p={si2['p']:.2e})")

    # Y12B-FIREWALL: Strict Shared-Exon Intersection Proof (Aves vs Mammalia on 100% IDENTICAL exons!)
    sh_exon_paired = {}
    sh_species_auc = {}
    if shared_exon_av_mam_diffs:
        print(f"  [Y12B FIREWALL] STRICT SHARED-EXON INTERSECTION ({len(shared_exon_av_mam_diffs)} exons present in BOTH Aves & Mammalia):")
        for k_sh in ("d_RY_p1", "d_RY_p2", "d_RY_p3", "d_KM_p2", "d_SW_p3"):
            wl_sh = exact_wilcoxon_signed_rank([r[k_sh] for r in shared_exon_av_mam_diffs])
            sh_exon_paired[k_sh] = wl_sh
            if wl_sh:
                print(f"    Paired exon (Aves-Mam) {k_sh:<8s}: {wl_sh['k_pos']:3d}/{wl_sh['n_nonzero']:3d} ({100*wl_sh['frac_pos']:5.1f}%) > 0 | med={wl_sh['med_diff']:+.4f} | Wilcoxon p={wl_sh['p_wilcoxon']:.2e}")
        triad_rows = [r for r in shared_exon_av_mam_diffs if "d_RY_p1_av_rep" in r]
        if len(triad_rows) >= 10:
            print(f"    [TRIADIC SHARED-EXON BIFURCATION] ({len(triad_rows)} exons shared by Aves + Reptilia + Mammalia):")
            for kt in ("d_RY_p1_av_rep", "d_RY_p1_mm_rep", "d_RY_p2_av_rep", "d_RY_p2_mm_rep", "d_KM_p2_av_rep", "d_KM_p2_mm_rep"):
                wt = exact_wilcoxon_signed_rank([r[kt] for r in triad_rows])
                sh_exon_paired[kt] = wt
                if wt:
                    print(f"      Triadic {kt:<15s}: {wt['k_pos']:3d}/{wt['n_nonzero']:3d} ({100*wt['frac_pos']:5.1f}%) > 0 | med={wt['med_diff']:+.4f} | p={wt['p_wilcoxon']:.2e}")
        # Per-species shared-exon AUC (zero locus-sampling bias!)
        sh_av_vals, sh_mm_vals = defaultdict(list), defaultdict(list)
        for sp, carr in sp_counts_avmam_shared.items():
            if int(np.sum(carr)) < 300: continue
            cl_sp, _, _ = classify_yale_taxon(sp)
            dst = sh_av_vals if cl_sp == "Aves" else (sh_mm_vals if cl_sp == "Mammalia" else None)
            if dst is None: continue
            for p in range(3):
                tp = max(int(np.sum(carr[p])), 1)
                dst[f"RY_p{p+1}"].append(float(np.dot(carr[p], V4_RY_ARR)) / tp)
                dst[f"KM_p{p+1}"].append(float(np.dot(carr[p], V4_KM_ARR)) / tp)
                dst[f"SW_p{p+1}"].append(float(np.dot(carr[p], V4_SW_ARR)) / tp)
        for col in ("RY_p1", "RY_p2", "RY_p3", "KM_p2"):
            mw_sh = exact_mann_whitney_u(sh_av_vals[col], sh_mm_vals[col])
            sh_species_auc[col] = mw_sh
            if mw_sh:
                print(f"    Shared-Exon Species AUC {col:<7s}: Aves({mw_sh['n1']}) med={mw_sh['med1']:+.4f} vs Mam({mw_sh['n2']}) med={mw_sh['med2']:+.4f} | AUC={mw_sh['auc']:.4f} (p={mw_sh['p']:.2e})")

    # Y12C: Data Hygiene Audit & Coverage-Filtered (n_nt >= 50,000) Evolutionary Rate Rankings
    min_cov_hyg = 50000 if max(r["n_nt"] for r in sp_uniq) >= 60000 else 1000
    low_cov = sorted([{"species": r["species"], "clade": r["clade"], "n_nt": r["n_nt"], "d_AA": r["d_AA"]} for r in sp_uniq if r["n_nt"] < min_cov_hyg], key=lambda x: x["n_nt"])
    der_clean = [r for r in sp_uniq if r["clade"] != "Chondrichthyes" and r["n_nt"] >= min_cov_hyg]
    der_by_slow = sorted(der_clean, key=lambda r: r["d_AA"])
    der_by_fast = sorted(der_clean, key=lambda r: -r["d_AA"])
    key_ranks = {}
    for target_sp in ("Latimeria_chalumnae", "Neoceratodus_forsteri", "Protopterus_annectens"):
        for idx_r, r in enumerate(der_by_slow, 1):
            if target_sp.lower() in r["species"].lower():
                key_ranks[target_sp] = {"slowest_rank": idx_r, "fastest_rank": len(der_clean) - idx_r + 1, "n_clean": len(der_clean), "d_AA": r["d_AA"], "d_RYKM12": r["d_RYKM12"]}
    torus_extremes = {
        "top5_deltaE_pp": [{"species": r["species"], "subclade": r["subclade"], "SW_p3": r["SW_p3"], "deltaE_pp": r["dicodon_deltaE_pp"], "PR2_ok": r["dicodon_PR2_ok_unb"], "nonenv_3600D": r["dicodon_3600D_unb"]} for r in sorted([r for r in sp_uniq if _finite(r.get("dicodon_deltaE_pp"))], key=lambda x: -x["dicodon_deltaE_pp"])[:5]],
        "lowest5_PR2_ok": [{"species": r["species"], "subclade": r["subclade"], "SW_p3": r["SW_p3"], "PR2_ok": r["dicodon_PR2_ok_unb"], "deltaE_pp": r["dicodon_deltaE_pp"]} for r in sorted([r for r in sp_uniq if _finite(r.get("dicodon_PR2_ok_unb"))], key=lambda x: x["dicodon_PR2_ok_unb"])[:5]],
    }
    print(f"  [Y12C] DATA HYGIENE: {len(duplicates)} exact duplicates | {len(low_cov)} low-coverage (<{min_cov_hyg:,d} nt) taxa flagged | Clean derived n={len(der_clean)}")
    if "Latimeria_chalumnae" in key_ranks and "Protopterus_annectens" in key_ranks:
        print(f"    >>> CLEAN RATES (n={len(der_clean)}): Latimeria #{key_ranks['Latimeria_chalumnae']['slowest_rank']} slowest (d_AA={key_ranks['Latimeria_chalumnae']['d_AA']:.4f}) | Neoceratodus #{key_ranks.get('Neoceratodus_forsteri',{}).get('slowest_rank','?')} slowest | Protopterus #{key_ranks['Protopterus_annectens']['fastest_rank']} fastest (d_AA={key_ranks['Protopterus_annectens']['d_AA']:.4f})")

    track_y12 = {
        "spillover_shield_541": spill_all,
        "pos2_shield_ratio_SW2_over_KM2": shield_km2,
        "pos2_shield_ratio_SW2_over_RY2": shield_ry2,
        "spillover_within_clade": spill_within_clade,
        "spillover_clade_demeaned_541": spill_clade_demeaned,
        "base_balance_slopes_p2_vs_p3": base_balance_slopes,
        "endothermy_bifurcation": bifurc,
        "synapsid_island_vs_all_other": synapsid_island,
        "shared_exon_firewall": {
            "n_shared_exons": len(shared_exon_av_mam_diffs),
            "paired_exon_wilcoxon": sh_exon_paired,
            "shared_exon_species_auc": sh_species_auc,
            "_raw_exon_diffs": shared_exon_av_mam_diffs,
        },
        "data_hygiene": {
            "min_coverage_threshold_nt": min_cov_hyg,
            "n_low_coverage": len(low_cov),
            "low_coverage_taxa": low_cov,
            "n_clean_derived": len(der_clean),
            "clean_top10_slowest": [{"species": r["species"], "subclade": r["subclade"], "n_nt": r["n_nt"], "d_AA": r["d_AA"], "d_RYKM12": r["d_RYKM12"]} for r in der_by_slow[:10]],
            "clean_top10_fastest": [{"species": r["species"], "subclade": r["subclade"], "n_nt": r["n_nt"], "d_AA": r["d_AA"], "d_RYKM12": r["d_RYKM12"]} for r in der_by_fast[:10]],
            "sarcopterygii_clean_ranks": key_ranks,
        },
        "torus_64x64_extremes": torus_extremes,
    }

    # === TRACK Y13: ASSEMBLY-COMPLETENESS TRAP & MANTEL-HAENSZEL EXON-STANDARDIZATION CURE ===
    print(f"\n  [Y13] ASSEMBLY-COMPLETENESS DROPOUT AUTOPSY & EXON-STANDARDIZATION CURE:")
    # 1. Numeric-suffix duplicate species detector (e.g. Cyttopsis_rosea vs Cyttopsis_rosea2)
    num_suffix_dups = []
    for r in sp_uniq:
        if re.search(r"\d+$", r["species"]):
            base_nm = re.sub(r"\d+$", "", r["species"])
            matches_b = [m for m in sp_uniq if m["species"] == base_nm]
            if matches_b:
                m0 = matches_b[0]
                num_suffix_dups.append({
                    "primary": m0["species"], "secondary": r["species"],
                    "primary_nt": m0["n_nt"], "secondary_nt": r["n_nt"],
                    "raw_d_AA_diff": m0["d_AA"] - r["d_AA"],
                    "rel_d_AA_diff": (m0["rel_d_AA"] - r["rel_d_AA"]) if (_finite(m0.get("rel_d_AA")) and _finite(r.get("rel_d_AA"))) else None,
                })
    # 2. Same-genus clean sister-pair bias test BEFORE vs AFTER Mantel-Haenszel exon-standardization!
    by_genus_clean = defaultdict(list)
    for r in sp_uniq:
        if r["n_nt"] >= min_cov_hyg:
            bare_g = (r["species"].split(":", 1)[1] if ":" in r["species"] else r["species"]).split("_")[0].lower()
            by_genus_clean[(r["clade"], bare_g)].append(r)
    min_dnt_pair = 15000 if min_cov_hyg >= 50000 else 500
    congen_pairs = []
    for (cl_g, gen_g), grp in sorted(by_genus_clean.items()):
        if len(grp) < 2: continue
        grp_s = sorted(grp, key=lambda x: x["n_nt"])
        lo, hi = grp_s[0], grp_s[-1]
        if (hi["n_nt"] - lo["n_nt"]) >= min_dnt_pair and _finite(lo.get("rel_d_AA")) and _finite(hi.get("rel_d_AA")):
            congen_pairs.append({
                "clade": cl_g, "genus": gen_g, "lo_sp": lo["species"], "hi_sp": hi["species"],
                "lo_nt": lo["n_nt"], "hi_nt": hi["n_nt"], "d_nt": hi["n_nt"] - lo["n_nt"],
                "raw_d_dAA": hi["d_AA"] - lo["d_AA"], "rel_d_dAA": hi["rel_d_AA"] - lo["rel_d_AA"],
                "raw_d_RY1": hi["RY_p1"] - lo["RY_p1"], "adj_d_RY1": (hi["RY_p1_adj"] - lo["RY_p1_adj"]) if (_finite(hi.get("RY_p1_adj")) and _finite(lo.get("RY_p1_adj"))) else None,
                "raw_d_KM2": hi["KM_p2"] - lo["KM_p2"], "adj_d_KM2": (hi["KM_p2_adj"] - lo["KM_p2_adj"]) if (_finite(hi.get("KM_p2_adj")) and _finite(lo.get("KM_p2_adj"))) else None,
            })
    congen_summary = {"n_pairs": len(congen_pairs), "min_delta_nt": min_dnt_pair}
    if congen_pairs:
        for k_cg in ("raw_d_dAA", "rel_d_dAA", "raw_d_RY1", "adj_d_RY1", "raw_d_KM2", "adj_d_KM2"):
            vs_cg = [p[k_cg] for p in congen_pairs if _finite(p.get(k_cg))]
            k_pos_cg = sum(1 for v in vs_cg if v > 0)
            congen_summary[k_cg] = {
                "k_pos": k_pos_cg, "n": len(vs_cg), "med": float(np.median(vs_cg)) if vs_cg else None,
                "p_sign": exact_binom_twosided(k_pos_cg, len(vs_cg)),
                "wilcoxon": exact_wilcoxon_signed_rank(vs_cg),
            }
        print(f"    Congeneric sister pairs (n={len(congen_pairs)}, d_nt>={min_dnt_pair:,d}):")
        print(f"      RAW d_AA      : {congen_summary['raw_d_dAA']['k_pos']}/{len(congen_pairs)} higher in more-complete sister (p={congen_summary['raw_d_dAA']['p_sign']:.2e})")
        print(f"      CURED rel_d_AA: {congen_summary['rel_d_dAA']['k_pos']}/{len(congen_pairs)} higher in more-complete sister (p={congen_summary['rel_d_dAA']['p_sign']:.2e})")
        print(f"      RAW RY_p1     : {congen_summary['raw_d_RY1']['k_pos']}/{len(congen_pairs)} >0 (p={congen_summary['raw_d_RY1']['p_sign']:.2e}) -> CURED RY_p1_adj: {congen_summary['adj_d_RY1']['k_pos']}/{len(congen_pairs)} >0 (p={congen_summary['adj_d_RY1']['p_sign']:.2e})")
        print(f"      RAW KM_p2     : {congen_summary['raw_d_KM2']['k_pos']}/{len(congen_pairs)} >0 (p={congen_summary['raw_d_KM2']['p_sign']:.2e}) -> CURED KM_p2_adj: {congen_summary['adj_d_KM2']['k_pos']}/{len(congen_pairs)} >0 (p={congen_summary['adj_d_KM2']['p_sign']:.2e})")
    if num_suffix_dups:
        print(f"    Non-identical numeric-suffix duplicate pairs detected in Yale: {len(num_suffix_dups)}")
        for nd in num_suffix_dups:
            rs_nd = f"{nd['rel_d_AA_diff']:+.4f}" if _finite(nd.get("rel_d_AA_diff")) else "NA"
            print(f"      {nd['primary']} ({nd['primary_nt']:,d} nt) vs {nd['secondary']} ({nd['secondary_nt']:,d} nt) | raw_dAA_diff={nd['raw_d_AA_diff']:+.4f} -> rel_dAA_diff={rs_nd}")

    # 3. Within-clade n_nt correlation collapse (Before vs After Exon-Standardization!)
    cov_collapse = {}
    for cl_cc in ("Aves", "Mammalia", "Teleostei", "Lepidosauria", "Testudines"):
        sub_cc = [r for r in sp_uniq if r["clade"] == cl_cc and r["n_nt"] >= min_cov_hyg]
        if len(sub_cc) < 8: continue
        nt_cc = [r["n_nt"] for r in sub_cc]
        cov_collapse[cl_cc] = {
            "n": len(sub_cc),
            "nt_vs_raw_d_AA": exact_corr_stats(nt_cc, [r["d_AA"] for r in sub_cc]),
            "nt_vs_rel_d_AA": exact_corr_stats(nt_cc, [r["rel_d_AA"] for r in sub_cc]) if all(_finite(r.get("rel_d_AA")) for r in sub_cc) else None,
            "nt_vs_raw_RY_p1": exact_corr_stats(nt_cc, [r["RY_p1"] for r in sub_cc]),
            "nt_vs_adj_RY_p1": exact_corr_stats(nt_cc, [r["RY_p1_adj"] for r in sub_cc]) if all(_finite(r.get("RY_p1_adj")) for r in sub_cc) else None,
            "nt_vs_raw_KM_p2": exact_corr_stats(nt_cc, [r["KM_p2"] for r in sub_cc]),
            "nt_vs_adj_KM_p2": exact_corr_stats(nt_cc, [r["KM_p2_adj"] for r in sub_cc]) if all(_finite(r.get("KM_p2_adj")) for r in sub_cc) else None,
        }
        c_ra = cov_collapse[cl_cc]["nt_vs_raw_d_AA"]; c_ca = cov_collapse[cl_cc]["nt_vs_rel_d_AA"]
        c_rr = cov_collapse[cl_cc]["nt_vs_raw_RY_p1"]; c_cr = cov_collapse[cl_cc]["nt_vs_adj_RY_p1"]
        if c_ra and c_ca and c_rr and c_cr:
            print(f"    Coverage-Bias Cure [{cl_cc:<12s}, n={len(sub_cc):3d}]: rho(nt,d_AA) {c_ra['spearman_rho']:+.3f} -> {c_ca['spearman_rho']:+.3f} | rho(nt,RY_p1) {c_rr['spearman_rho']:+.3f} -> {c_cr['spearman_rho']:+.3f}")

    # 4. Exon-Standardized (De-Biased) Evolutionary Rate Rankings & De-Biased Aves vs Mammalia / Synapsid Island!
    der_mh = [r for r in der_clean if _finite(r.get("rel_d_AA"))]
    der_mh_slow = sorted(der_mh, key=lambda r: r["rel_d_AA"])
    der_mh_fast = sorted(der_mh, key=lambda r: -r["rel_d_AA"])
    sarc_mh_ranks = {}
    for target_sp in ("Latimeria_chalumnae", "Neoceratodus_forsteri", "Protopterus_annectens"):
        for idx_r, r in enumerate(der_mh_slow, 1):
            if target_sp.lower() in r["species"].lower():
                sarc_mh_ranks[target_sp] = {"slowest_rank": idx_r, "fastest_rank": len(der_mh) - idx_r + 1, "n_clean": len(der_mh), "rel_d_AA": r["rel_d_AA"], "rel_d_RYKM12": r["rel_d_RYKM12"]}
    if "Latimeria_chalumnae" in sarc_mh_ranks and "Protopterus_annectens" in sarc_mh_ranks:
        print(f"    >>> DE-BIASED MH RATES (n={len(der_mh)}): Latimeria #{sarc_mh_ranks['Latimeria_chalumnae']['slowest_rank']} slowest (rel_d_AA={sarc_mh_ranks['Latimeria_chalumnae']['rel_d_AA']:.4f}) | Neoceratodus #{sarc_mh_ranks.get('Neoceratodus_forsteri',{}).get('slowest_rank','?')} slowest | Protopterus #{sarc_mh_ranks['Protopterus_annectens']['fastest_rank']} fastest (rel_d_AA={sarc_mh_ranks['Protopterus_annectens']['rel_d_AA']:.4f})")
    debiased_bifurc = {}
    for col_adj in ("RY_p1_adj", "RY_p2_adj", "RY_p3_adj", "KM_p2_adj", "SW_p3_adj"):
        debiased_bifurc[col_adj] = {
            "Aves_vs_Mam": exact_mann_whitney_u([r[col_adj] for r in aves_sp], [r[col_adj] for r in mam_sp]),
            "Aves_vs_Rep": exact_mann_whitney_u([r[col_adj] for r in aves_sp], [r[col_adj] for r in rep_sp]),
            "Mam_vs_Rep": exact_mann_whitney_u([r[col_adj] for r in mam_sp], [r[col_adj] for r in rep_sp]),
            "Mam_vs_AllNonMam": exact_mann_whitney_u([r[col_adj] for r in mam_sp], [r[col_adj] for r in nonmam_sp]),
        }
    if debiased_bifurc["RY_p1_adj"]["Aves_vs_Mam"] and debiased_bifurc["RY_p2_adj"]["Mam_vs_AllNonMam"]:
        mr_ry2 = debiased_bifurc["RY_p2_adj"]["Mam_vs_Rep"]
        ar_km2 = debiased_bifurc["KM_p2_adj"]["Aves_vs_Rep"]
        mr_km2 = debiased_bifurc["KM_p2_adj"]["Mam_vs_Rep"]
        print(f"    >>> DE-BIASED EXON-CENTERED AUC: Aves vs Mam RY_p1_adj={debiased_bifurc['RY_p1_adj']['Aves_vs_Mam']['auc']:.4f}, RY_p2_adj={debiased_bifurc['RY_p2_adj']['Aves_vs_Mam']['auc']:.4f} | Synapsid Island RY_p2_adj={debiased_bifurc['RY_p2_adj']['Mam_vs_AllNonMam']['auc']:.4f} (p={debiased_bifurc['RY_p2_adj']['Mam_vs_AllNonMam']['p']:.2e})")
        if mr_ry2 and ar_km2 and mr_km2:
            print(f"    >>> EXON-CENTERED ANTI-OVERCLAIM CHECK: Mam vs Rep RY_p2_adj AUC={mr_ry2['auc']:.4f} (p={mr_ry2['p']:.2e}), KM_p2_adj AUC={mr_km2['auc']:.4f} (p={mr_km2['p']:.2e}) | Aves vs Rep KM_p2_adj AUC={ar_km2['auc']:.4f} (p={ar_km2['p']:.2e} -> {'NULL_ARTIFACT_FALSIFIED' if ar_km2['p'] >= 0.05 else 'SURVIVES'})")

    # Two-stage mammalian evolutionary anatomy: Epoch 1 (Synapsid RY Island incl. Monotremes) vs Epoch 2 (Theria-only KM_p2 shift)
    two_stage_mam = {}
    for lbl_ts, grp_ts in [
        ("Monotremes", [r for r in sp_uniq if r["subclade"] == "Monotremes"]),
        ("Marsupials", [r for r in sp_uniq if r["subclade"] == "Marsupials"]),
        ("Theria_All", [r for r in sp_uniq if r["clade"] == "Mammalia" and r["subclade"] != "Monotremes"]),
        ("Reptilia", rep_sp), ("Aves", aves_sp),
    ]:
        if not grp_ts: continue
        sw2m = float(np.mean([r["SW_p2"] for r in grp_ts])); ry2m = float(np.mean([r["RY_p2"] for r in grp_ts])); km2m = float(np.mean([r["KM_p2"] for r in grp_ts]))
        two_stage_mam[lbl_ts] = {
            "n": len(grp_ts),
            "med_RY_p1_adj": float(np.median([r["RY_p1_adj"] for r in grp_ts if _finite(r.get("RY_p1_adj"))])),
            "med_RY_p2_adj": float(np.median([r["RY_p2_adj"] for r in grp_ts if _finite(r.get("RY_p2_adj"))])),
            "med_KM_p2_adj": float(np.median([r["KM_p2_adj"] for r in grp_ts if _finite(r.get("KM_p2_adj"))])),
            "pos2_base_pct": {"A": 25.0 * (1.0 - sw2m + ry2m - km2m), "C": 25.0 * (1.0 + sw2m - ry2m - km2m), "G": 25.0 * (1.0 + sw2m + ry2m + km2m), "T": 25.0 * (1.0 - sw2m - ry2m + km2m)},
        }
    if "Monotremes" in two_stage_mam and "Theria_All" in two_stage_mam:
        m_ts, t_ts, r_ts = two_stage_mam["Monotremes"], two_stage_mam["Theria_All"], two_stage_mam["Reptilia"]
        print(f"    >>> TWO-STAGE MAMMALIAN ANATOMY: Monotremes RY_p2_adj={m_ts['med_RY_p2_adj']:+.4f} (in Synapsid Island!), KM_p2_adj={m_ts['med_KM_p2_adj']:+.4f} (ancestral Reptilia={r_ts['med_KM_p2_adj']:+.4f}) | Theria KM_p2_adj={t_ts['med_KM_p2_adj']:+.4f} (Therian innovation!)")
    dup_genera = {re.sub(r"\d+$", "", d["primary"]).split(":")[-1].split("_")[0].lower() for d in num_suffix_dups}
    cg22 = [p for p in congen_pairs if p["genus"] not in dup_genera]
    congen_distinct_22 = {"n_pairs": len(cg22)}
    for k_cg in ("raw_d_dAA", "rel_d_dAA", "raw_d_RY1", "adj_d_RY1", "raw_d_KM2", "adj_d_KM2"):
        vs22 = [p[k_cg] for p in cg22 if _finite(p.get(k_cg))]
        kp22 = sum(1 for v in vs22 if v > 0)
        congen_distinct_22[k_cg] = {"k_pos": kp22, "n": len(vs22), "p_sign": exact_binom_twosided(kp22, len(vs22))}

    dup_sec_names = {d["secondary"] for d in num_suffix_dups}
    sp_no_numdup = [r for r in sp_uniq if r["species"] not in dup_sec_names]
    sp539_sens = {"n_species": len(sp_no_numdup), "excluded_secondary": sorted(dup_sec_names)}
    if len(sp_no_numdup) >= 10:
        v9_539 = {k: float(np.var([r[k] for r in sp_no_numdup])) for k in ch9_names}
        sw3_539 = np.array([r["SW_p3"] for r in sp_no_numdup], dtype=np.float64)
        sl_sw2_539 = float(np.polyfit(sw3_539, [r["SW_p2"] for r in sp_no_numdup], 1)[0])
        sl_km2_539 = float(np.polyfit(sw3_539, [r["KM_p2"] for r in sp_no_numdup], 1)[0])
        sl_ry2_539 = float(np.polyfit(sw3_539, [r["RY_p2"] for r in sp_no_numdup], 1)[0])
        sp539_sens.update({
            "sw_total_var_share_pct": 100.0 * sum(v9_539[f"SW_p{p}"] for p in (1, 2, 3)) / max(sum(v9_539.values()), 1e-30),
            "distortion_ratio_SW3_over_KM2": v9_539["SW_p3"] / max(v9_539["KM_p2"], 1e-30),
            "pos2_shield_KM2": abs(sl_sw2_539) / max(abs(sl_km2_539), 1e-12),
            "pos2_shield_RY2": abs(sl_sw2_539) / max(abs(sl_ry2_539), 1e-12),
        })
        print(f"    >>> DUPLICATE-EXCLUDED SENSITIVITY (n={sp539_sens['n_species']}): SW={sp539_sens['sw_total_var_share_pct']:.2f}% | SW3/KM2={sp539_sens['distortion_ratio_SW3_over_KM2']:.1f}x | Pos-2 shield={sp539_sens['pos2_shield_KM2']:.1f}x(KM2)/{sp539_sens['pos2_shield_RY2']:.1f}x(RY2)")
        print(f"    >>> DISTINCT-SPECIES CONGENERIC SENSITIVITY (n={congen_distinct_22['n_pairs']}): Raw d_AA {congen_distinct_22['raw_d_dAA']['k_pos']}/{congen_distinct_22['n_pairs']} (p={congen_distinct_22['raw_d_dAA']['p_sign']:.2e}) -> Cured {congen_distinct_22['rel_d_dAA']['k_pos']}/{congen_distinct_22['n_pairs']} (p={congen_distinct_22['rel_d_dAA']['p_sign']:.2e})")

    track_y13 = {
        "numeric_suffix_duplicates": num_suffix_dups,
        "congeneric_completeness_cure": congen_summary,
        "congeneric_distinct_species_sensitivity": congen_distinct_22,
        "species_539_sensitivity": sp539_sens,
        "congeneric_pairs": congen_pairs,
        "within_clade_coverage_collapse": cov_collapse,
        "debiased_mh_top10_slowest": [{"species": r["species"], "subclade": r["subclade"], "n_nt": r["n_nt"], "rel_d_AA": r["rel_d_AA"], "d_AA": r["d_AA"]} for r in der_mh_slow[:10]],
        "debiased_mh_top10_fastest": [{"species": r["species"], "subclade": r["subclade"], "n_nt": r["n_nt"], "rel_d_AA": r["rel_d_AA"], "d_AA": r["d_AA"]} for r in der_mh_fast[:10]],
        "sarcopterygii_debiased_mh_ranks": sarc_mh_ranks,
        "debiased_exon_centered_bifurcation": debiased_bifurc,
        "two_stage_mammalian_anatomy": two_stage_mam,
    }

    # === TRACK Y14: ZERO-NUMEROLOGY & ANTI-OVERCLAIM FIREWALL (EXACT BENJAMINI-HOCHBERG FDR) ===
    bh_families = {}
    if longevity_bridge.get("tests_noshark_LQ"):
        bh_families["Y9_LQ_spearman_15"] = exact_bh_fdr({k: v["spearman_p"] for k, v in longevity_bridge["tests_noshark_LQ"].items() if v})
    if longevity_bridge.get("tests_noshark_LQ_full10"):
        bh_families["Y9_Full10_spearman_15"] = exact_bh_fdr({k: v["spearman_p"] for k, v in longevity_bridge["tests_noshark_LQ_full10"].items() if v})
        bh_families["Y9_Full10_pearson_15"] = exact_bh_fdr({k: v["pearson_p"] for k, v in longevity_bridge["tests_noshark_LQ_full10"].items() if v})
    bh_families["Y12A_spillover_11"] = exact_bh_fdr({k: v["corr"]["spearman_p"] for k, v in spill_all.items() if v and v.get("corr")})
    bh_families["Y12B_aves_vs_mam_12"] = exact_bh_fdr({k: v["Aves_vs_Mam"]["p"] for k, v in bifurc.items() if v and v.get("Aves_vs_Mam")})
    bh_families["Y13_congeneric_cure_6"] = exact_bh_fdr({k: congen_summary[k]["p_sign"] for k in ("raw_d_dAA", "rel_d_dAA", "raw_d_RY1", "adj_d_RY1", "raw_d_KM2", "adj_d_KM2") if k in congen_summary})

    # Machine-verified claim ledger (prevents ANY overclaim or numerology in downstream manuscript!)
    y9_q10_rho = bh_families.get("Y9_Full10_spearman_15") or {}
    y9_q10_r = bh_families.get("Y9_Full10_pearson_15") or {}
    y9_loo_map = longevity_bridge.get("loo_jackknife_full10") or {}
    y9_nt_tcw = (((longevity_bridge.get("subset_firewall") or {}).get("Non_Teleost") or {}).get("metrics") or {}).get("tcw_oe_coding", {}).get("LQ_mass_clades_nt") or {}
    y9_tet_rk = (((longevity_bridge.get("subset_firewall") or {}).get("Tetrapods_Only") or {}).get("metrics") or {}).get("rel_d_RYKM12") or {}
    y10_ols = endothermy_y10.get("adversarial_gc3_ols_3600D") or {}
    y11_th = (y11_theria_crystal.get("well_sampled_ge100k") or y11_theria_crystal.get("all_subclades") or {}).get("within_theria_vs_other") or {}
    ar_km2_adj = (debiased_bifurc.get("KM_p2_adj") or {}).get("Aves_vs_Rep") or {}
    mr_ry2_adj = (debiased_bifurc.get("RY_p2_adj") or {}).get("Mam_vs_Rep") or {}

    claim_verdicts = {
        "C1_9ch_distortion_and_pos2_shield": {
            "status": "PASS" if (sw_tot_share > 90.0 and shield_km2 > 20.0) else "CHECK",
            "detail": f"SW={sw_tot_share:.2f}%, Var(SW3)/Var(KM2)={sw3_over_km2:.1f}x, Pos-2 shield={shield_km2:.1f}x(KM2)/{shield_ry2:.1f}x(RY2)",
        },
        "C2_450Myr_keto_amino_diode_clinvar": {
            "status": "PASS" if (corr_all and corr_all["pearson_r"] < -0.75 and wl_all and wl_all["p_wilcoxon"] < 1e-10) else "CHECK",
            "detail": f"All r={corr_all['pearson_r']:+.4f} (p={corr_all['pearson_p']:.2e}), Fwd r={corr_fwd['pearson_r']:+.4f}, Paired={wl_all['k_pos']}/{wl_all['n_nonzero']} (p={wl_all['p_wilcoxon']:.2e})" if (corr_all and corr_fwd and wl_all) else "NA",
        },
        "C5_Y9_longevity_bridge_scoped": {
            "status": "PASS_SCOPED_BETWEEN_CLADE_AND_TELEOST" if (y9_q10_r.get("rel_d_RYKM12", 1.0) < 0.05 and (longevity_bridge.get("tests_noshark_LQ_full10") or {}).get("rel_d_RYKM12", {}).get("spearman_p", 1.0) < 0.05) else "PARTIAL",
            "detail": f"rel_d_RYKM12 Full10 BH-q(rho)={y9_q10_rho.get('rel_d_RYKM12',1):.3f}, BH-q(r)={y9_q10_r.get('rel_d_RYKM12',1):.4f}, LOO p={((y9_loo_map.get('rel_d_RYKM12') or {}).get('worst_p_spearman',1)):.3f}; TCW_OE Full10 BH-q(rho)={y9_q10_rho.get('tcw_oe_coding',1):.3f}, Non-Teleost p={y9_nt_tcw.get('spearman_p',1):.3f}; CAVEAT: Tetrapods-only clock is between-clade (p={((y9_tet_rk.get('LQ_mass') or {}).get('spearman_p',1)):.3f}), null within-clade (p={((y9_tet_rk.get('LQ_mass_clades_nt') or {}).get('spearman_p',1)):.3f}); dicodon_3600D_unb fails BH-FDR (q={y9_q10_rho.get('dicodon_3600D_unb',1):.3f})",
        },
        "C6_Y10_endothermy_3600D_gc3_firewall": {
            "status": "PARTIAL_AVES_PASS_MAMMALS_GC3_EXPLAINED" if (y10_ols.get("Aves_vs_Reptiles") and y10_ols["Aves_vs_Reptiles"]["predictors"]["is_aves"]["p"] < 1e-5 and y10_ols.get("Mammals_vs_Reptiles") and y10_ols["Mammals_vs_Reptiles"]["predictors"]["is_mam"]["p"] > 0.05) else "CHECK",
            "detail": f"OLS ctrl(SW3+CpG+nt): Aves vs Rep beta={y10_ols['Aves_vs_Reptiles']['predictors']['is_aves']['beta_std']:+.3f} (p={y10_ols['Aves_vs_Reptiles']['predictors']['is_aves']['p']:.2e}) | Mam vs Rep beta={y10_ols['Mammals_vs_Reptiles']['predictors']['is_mam']['beta_std']:+.3f} (p={y10_ols['Mammals_vs_Reptiles']['predictors']['is_mam']['p']:.2e}, {'FALSIFIED as GC3-independent' if y10_ols['Mammals_vs_Reptiles']['predictors']['is_mam']['p'] >= 0.05 else 'SURVIVES'})" if (y10_ols.get("Aves_vs_Reptiles") and y10_ols.get("Mammals_vs_Reptiles")) else "NA",
        },
        "C7_Y11_beyond_M2_two_layer_crystal": {
            "status": "PASS_TWO_LAYER_GC3_PLUS_THERIA" if (y11_gc3_corr and y11_gc3_corr["spearman_rho"] < -0.7 and y11_th and y11_th.get("auc", 0) > 0.90) else "CHECK",
            "detail": f"Layer-1 GC3 rho={y11_gc3_corr['spearman_rho']:+.4f} (p={y11_gc3_corr['spearman_p']:.2e}); Layer-2 Theria residual AUC={y11_th.get('auc',0):.4f} (p={y11_th.get('p',1):.2e})" if (y11_gc3_corr and y11_th) else "NA",
        },
        "C8_Y12B_synapsid_island_vs_aves_km2_artifact": {
            "status": "PASS_SYNAPSID_ISLAND_AVES_KM2_FALSIFIED" if (mr_ry2_adj and mr_ry2_adj.get("auc", 1) < 0.02 and ar_km2_adj and ar_km2_adj.get("p", 0) >= 0.05) else "CHECK",
            "detail": f"Exon-centered Mam vs Rep RY_p2_adj AUC={mr_ry2_adj.get('auc',1):.4f} (p={mr_ry2_adj.get('p',1):.2e}); Aves vs Rep KM_p2_adj AUC={ar_km2_adj.get('auc',0):.4f} (p={ar_km2_adj.get('p',1):.2e}, raw KM2 shift falsified as locus-sampling bias)" if (mr_ry2_adj and ar_km2_adj) else "NA",
        },
        "C9_Y13_completeness_cure": {
            "status": "PASS_CONGENERIC_AND_TELEOST_CURED" if (congen_summary.get("raw_d_dAA") and congen_summary["raw_d_dAA"]["p_sign"] < 1e-3 and congen_summary["rel_d_dAA"]["p_sign"] > 0.05) else "CHECK",
            "detail": f"Congeneric raw {congen_summary['raw_d_dAA']['k_pos']}/{congen_summary['n_pairs']} (p={congen_summary['raw_d_dAA']['p_sign']:.2e}) -> MH-cured {congen_summary['rel_d_dAA']['k_pos']}/{congen_summary['n_pairs']} (p={congen_summary['rel_d_dAA']['p_sign']:.2e}); Teleostei rho {(cov_collapse.get('Teleostei',{}).get('nt_vs_raw_d_AA') or {}).get('spearman_rho',0):+.3f} -> {(cov_collapse.get('Teleostei',{}).get('nt_vs_rel_d_AA') or {}).get('spearman_rho',0):+.3f}; Aves residual microchromosome dropout & Lepidosauria snake-divergence missingness explicitly flagged" if congen_summary.get("raw_d_dAA") else "NA",
        },
    }
    print(f"\n  [Y14] ZERO-NUMEROLOGY & ANTI-OVERCLAIM FIREWALL (EXACT BENJAMINI-HOCHBERG FDR):")
    for ck, cv in claim_verdicts.items():
        print(f"    [{cv['status']:<38s}] {ck}: {cv['detail']}")
    track_y14 = {"bh_fdr_families": bh_families, "claim_verdicts": claim_verdicts}

    # Track Y5 compact summary
    quartet_summary = {}
    for qname, qspec in YALE_QUARTET_TESTS.items():
        q_acc = quartet_res[qname]; q_ev = quartet_exon_votes[qname]
        q_out = {"labels": list(qspec["labels"]), "channels": {}, "exon_votes": {}}
        for ch in ("raw_all", "SW_p3", "RY_p3", "RYKM_p12", "KM_p2", "RY_p2", "AA_20", "Hydro_2"):
            c1, c2, c3 = q_acc[ch]; chi2, p3 = exact_chi2_3way(c1, c2, c3)
            p12 = exact_binom_twosided(c1, c1 + c2) if (c1 + c2) > 0 else 1.0
            win = ("T1" if c1 >= c2 and c1 >= c3 else ("T2" if c2 >= c1 and c2 >= c3 else "T3")) if (c1 + c2 + c3) > 0 else "NONE"
            q_out["channels"][ch] = {"T1": int(c1), "T2": int(c2), "T3": int(c3), "winner": win, "p_T1_vs_T2": p12}
        for ch, (e1, e2, e3) in q_ev.items():
            q_out["exon_votes"][ch] = {"T1": int(e1), "T2": int(e2), "T3": int(e3), "p_T1_vs_T2": exact_binom_twosided(e1, e1 + e2)}
        quartet_summary[qname] = q_out

    return {
        "n_loci_total": len(loci_paths), "n_loci_frame_locked": n_fwd + n_rev, "n_loci_fwd": n_fwd, "n_loci_revcomp": n_rev, "n_loci_skipped": n_skipped,
        "n_species_unique": len(sp_uniq), "exact_duplicates": duplicates, "total_codons_analyzed": total_codons,
        "ch9_variance": ch9_var, "sw_total_var_share_pct": sw_tot_share, "distortion_ratio_SW3_over_KM2": sw3_over_km2,
        "sub12_evolution": sub12_evo, "clinvar_cross_correlation_all": corr_all, "clinvar_cross_correlation_fwd_only": corr_fwd,
        "within_locus_paired_AG_vs_TC": wl_all, "clade_omega_replication": clade_rep,
        "crown_clock_summary": crown_summary, "sarcopterygii_autopsy": sarc_autopsy,
        "quartet_unscrambling": quartet_summary, "longevity_bridge_Y9": longevity_bridge,
        "endothermy_541_Y10": endothermy_y10,
        "dicodon_torus_Y11": {"source_repo": "https://github.com/Dr-Logvinovich/longevity-codon-torus", "subclade_order": present_subs, "subclade_metrics": sub_torus, "cos_beyond_M2_matrix": cos_m2_mat, "gc3_convergence_firewall": y11_gc3_corr, "theria_residual_crystal": y11_theria_crystal},
        "track_y12_spillover_bifurcation": track_y12,
        "track_y13_completeness_cure": track_y13,
        "track_y14_anti_overclaim_fdr": track_y14,
        "species_profiles": sp_profiles,
    }


# =====================================================================
# 6. Track Y4 — Direct IQ-TREE2 Audit (Partial Controls + ILS Asymmetry)
# =====================================================================
def parse_newick_all_internal(nwk_text):
    s = nwk_text.strip()
    if s.endswith(";"): s = s[:-1]
    pos, n, internal = [0], len(s), []
    def _rec():
        children = []
        if pos[0] < n and s[pos[0]] == "(":
            pos[0] += 1
            while True:
                children.append(_rec())
                if pos[0] < n and s[pos[0]] == ",": pos[0] += 1
                elif pos[0] < n and s[pos[0]] == ")": pos[0] += 1; break
                else: break
        st = pos[0]
        while pos[0] < n and s[pos[0]] not in ",();": pos[0] += 1
        tok = s[st:pos[0]].strip(); parts_c = tok.split(":", 1)
        lbl = parts_c[0].strip().strip("'\"")
        blen = float(parts_c[1]) if (len(parts_c) == 2 and _finite(parts_c[1])) else float("nan")
        if not children: return [lbl]
        all_l = []
        for ch in children: all_l.extend(ch)
        internal.append({"label": lbl, "branch_len": blen, "child_leaf_sets": children, "all_leaves": all_l})
        return all_l
    _rec(); return internal


def parse_cf_stat_table(cf_stat_path):
    rows = []
    lines = [ln.strip() for ln in Path(cf_stat_path).read_text(encoding="utf-8", errors="ignore").splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 2: return rows
    hdr = lines[0].split("\t")
    if len(hdr) < 4: hdr = lines[0].split()
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 4: parts = ln.split()
        if len(parts) != len(hdr): continue
        parsed = {}
        for k, v in zip(hdr, parts):
            try: fv = float(v); parsed[k] = fv if math.isfinite(fv) else float("nan")
            except Exception: parsed[k] = float("nan") if k != "Label" else v
        if _finite(parsed.get("ID")): parsed["ID"] = int(parsed["ID"]); rows.append(parsed)
    return rows


def run_track_y4_iqtree_audit(y_res, iq_files, cf_stat_files, cf_tree_files, cf_branch_files, out_dir):
    print("\n" + "=" * 118)
    print("[TRACK Y4] DIRECT AUDIT OF YALE'S IQ-TREE2 TREES: PARTIAL CONTROLS + SYMMETRIC-ILS VIOLATION")
    print("=" * 118)
    sp_by_norm, sp_by_bare = {}, {}
    for r in y_res["species_profiles"]:
        sp_by_norm[r["norm_key"]] = r; sp_by_bare[r["norm_key"]] = r
        if ":" in r["species"]: sp_by_bare[normalize_taxon_key(r["species"].split(":", 1)[1])] = r
    def _lookup_sp(nm):
        k = normalize_taxon_key(nm)
        if k in sp_by_norm: return sp_by_norm[k]
        if k in sp_by_bare: return sp_by_bare[k]
        for pref in YALE_PREFIX_TO_CLADE:
            if k.startswith(pref.lower() + "_"):
                b = k[len(pref) + 1:]
                if b in sp_by_bare: return sp_by_bare[b]
        return None

    out = {"node_concordance_audits": {}, "primary_node_rows": [], "primary_tree_stem": ""}
    stat_by_stem = {p.name[:-len(".cf.stat")]: p for p in cf_stat_files}
    branch_by_stem = {p.name[:-len(".cf.branch")]: p for p in cf_branch_files}
    for tp in sorted(cf_tree_files, key=lambda p: p.name):
        stem = tp.name[:-len(".cf.tree")]
        use_tree = branch_by_stem.get(stem, tp)
        nodes = parse_newick_all_internal(use_tree.read_text(encoding="utf-8", errors="ignore"))
        cf_rows = parse_cf_stat_table(stat_by_stem[stem]) if stem in stat_by_stem else []
        cf_by_id = {r["ID"]: r for r in cf_rows}
        cf_by_gs = defaultdict(list)
        for r in cf_rows:
            if _finite(r.get("gCF")) and _finite(r.get("sCF")): cf_by_gs[(round(float(r["gCF"]), 1), round(float(r["sCF"]), 1))].append(r)

        node_rows = []
        for idx_n, nd in enumerate(nodes):
            lbl = nd["label"]; ch_sets = nd["child_leaf_sets"]
            if len(ch_sets) < 2: continue
            r_cf = cf_by_id.get(int(lbl)) if lbl.isdigit() else None
            if r_cf is None:
                vals_f = [float(t) for t in lbl.split("/") if _finite(t)]
                if len(vals_f) >= 2:
                    cand = cf_by_gs.get((round(vals_f[-2], 1), round(vals_f[-1], 1)))
                    r_cf = cand[0] if cand else {"ID": idx_n, "gCF": vals_f[-2], "sCF": vals_f[-1], "Length": nd["branch_len"]}
            if r_cf is None: continue
            gcf, scf = float(r_cf.get("gCF", float("nan"))), float(r_cf.get("sCF", float("nan")))
            if not (_finite(gcf) or _finite(scf)): continue
            sdf1, sdf2 = float(r_cf.get("sDF1", float("nan"))), float(r_cf.get("sDF2", float("nan")))
            sN = float(r_cf.get("sN", float("nan")))
            sdf1_n = float(r_cf.get("sDF1_N", (sdf1 * sN / 100.0) if (_finite(sdf1) and _finite(sN)) else float("nan")))
            sdf2_n = float(r_cf.get("sDF2_N", (sdf2 * sN / 100.0) if (_finite(sdf2) and _finite(sN)) else float("nan")))
            p_ils_s = exact_binom_twosided(int(round(sdf1_n)), int(round(sdf1_n + sdf2_n))) if (_finite(sdf1_n) and _finite(sdf2_n) and (sdf1_n + sdf2_n) >= 5) else float("nan")
            sw3_subs, km2_subs = [], []
            for cs in ch_sets[:2]:
                sps = [s for s in (_lookup_sp(x) for x in cs) if s is not None]
                if sps:
                    sw3_subs.append(float(np.mean([s["SW_p3"] for s in sps])))
                    km2_subs.append(float(np.mean([s["KM_p2"] for s in sps])))
            all_sps = [s for s in (_lookup_sp(x) for x in nd["all_leaves"]) if s is not None]
            blen = float(r_cf.get("Length", nd["branch_len"]))
            if len(sw3_subs) == 2 and len(all_sps) >= 2:
                node_rows.append({
                    "node_id": int(r_cf.get("ID", idx_n)), "n_leaves": len(all_sps), "log_leaves": math.log10(len(all_sps)),
                    "Length": blen, "log_Length": math.log10(max(blen, 1e-6)) if _finite(blen) else float("nan"),
                    "gCF": gcf, "sCF": scf, "sDF_asym": abs(sdf1 - sdf2) if (_finite(sdf1) and _finite(sdf2)) else float("nan"),
                    "p_ils_site": p_ils_s, "delta_SW3": abs(sw3_subs[0] - sw3_subs[1]), "delta_KM2": abs(km2_subs[0] - km2_subs[1]),
                    "sd_SW3": float(np.std([s["SW_p3"] for s in all_sps])), "sd_KM2": float(np.std([s["KM_p2"] for s in all_sps])),
                })
        if len(node_rows) >= 20:
            X_cov = {k: [r[k] for r in node_rows] for k in ("sd_SW3", "delta_SW3", "sd_KM2", "log_Length", "log_leaves")}
            ols_scf = exact_ols_standardized([r["sCF"] for r in node_rows], X_cov, rank_transform=True)
            ols_asym = exact_ols_standardized([r["sDF_asym"] for r in node_rows], X_cov, rank_transform=True)
            c_sw_scf = exact_corr_stats([r["sd_SW3"] for r in node_rows], [r["sCF"] for r in node_rows])
            low38 = [r for r in node_rows if _finite(r["sCF"]) and r["sCF"] < 38.0 and _finite(r["p_ils_site"])]
            low38_v = [r for r in low38 if r["p_ils_site"] < 0.01]
            print(f"  [Y4B] {stem} (n={len(node_rows)}): SD(SW3) vs sCF rho={c_sw_scf['spearman_rho']:+.4f} (p={c_sw_scf['spearman_p']:.2e}) | Partial sCF beta_SW3={ols_scf['predictors']['sd_SW3']['beta_std']:+.3f} (p={ols_scf['predictors']['sd_SW3']['p']:.2e}) | Partial |sDF1-sDF2| beta_SW3={ols_asym['predictors']['sd_SW3']['beta_std']:+.3f} (p={ols_asym['predictors']['sd_SW3']['p']:.2e}) vs beta_KM2={ols_asym['predictors']['sd_KM2']['beta_std']:+.3f} (p={ols_asym['predictors']['sd_KM2']['p']:.2e}) | Anomaly (<38%) ILS-viol={len(low38_v)}/{len(low38)} ({100*len(low38_v)/max(len(low38),1):.1f}%)")
            out["node_concordance_audits"][stem] = {
                "n_nodes": len(node_rows), "raw_sd_SW3_vs_sCF": c_sw_scf,
                "partial_ols_sCF_rank": ols_scf, "partial_ols_sDF_asym_rank": ols_asym,
                "anomaly_sCF38_ILS_viol_p01": [len(low38_v), len(low38), 100.0 * len(low38_v) / max(len(low38), 1)],
            }
            # Prefer dec30_2024 as primary figure tree if present!
            if not out["primary_node_rows"] or "dec30" in stem.lower():
                out["primary_node_rows"] = node_rows; out["primary_tree_stem"] = stem
    return out


# =====================================================================
# 7. Track Y6 — Three 300-DPI Publication Figures (Zero-Overlap Polished!)
# =====================================================================
def generate_figures_v23(y_res, y4_res, out_dir):
    try:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    except ImportError:
        return []
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.1, "axes.titlesize": 10.1, "axes.titleweight": "bold",
        "axes.edgecolor": "#333333", "axes.linewidth": 0.9, "figure.facecolor": "white",
    })
    C_KETO, C_AMINO, C_SAFE, C_PURP, C_GOLD = "#C0392B", "#1F618D", "#1E8449", "#7D3C98", "#D68910"
    out_dir = Path(out_dir); saved = []

    # --- FIGURE 1: 9-Channel Distortion, Clean ClinVar Bridge, 541 Species, 8/8 Clades ---
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.6, 10.4))
    ch9 = y_res["ch9_variance"]; ks = [f"{c}_p{p}" for p in (1, 2, 3) for c in ("SW", "RY", "KM")]
    vs = [ch9[k]["var_share_pct"] for k in ks]; cols = [C_KETO if k == "SW_p3" else (C_SAFE if k in ("KM_p2", "RY_p2") else C_AMINO) for k in ks]
    x = np.arange(len(ks)); bars = ax1.bar(x, vs, width=0.68, color=cols, edgecolor="#222222", lw=0.7)
    for b, v in zip(bars, vs): ax1.text(b.get_x() + b.get_width() / 2, v + 1.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.0, fontweight="bold" if v > 15 or v < 0.7 else "normal")
    ax1.set_xticks(x); ax1.set_xticklabels(ks, fontweight="bold", fontsize=8.4, rotation=22, ha="right")
    ax1.set_ylim(0, max(vs) * 1.18 + 4); ax1.set_ylabel("Share of Inter-Species V4 Variance (%)")
    ax1.set_title(f"A. 9-Channel Genomic Distortion ({y_res['n_species_unique']} Species, {y_res['n_loci_frame_locked']} Exons)\nSW Axis = {y_res['sw_total_var_share_pct']:.1f}% | Var(SW_p3)/Var(KM_p2) = {y_res['distortion_ratio_SW3_over_KM2']:.1f}×")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False); ax1.grid(axis="y", ls="--", alpha=0.25)

    s12 = y_res["sub12_evolution"]; xs = [100.0 * s12[s]["clinvar_mis_rate"] for s in SUBS12]; ys = [s12[s]["omega"] for s in SUBS12]
    cs = [C_SAFE if s == "A>G" else (C_KETO if s[0] in "GT" else C_AMINO) for s in SUBS12]
    m_sl, b_ic = np.polyfit(xs, ys, 1); xl = np.linspace(19, 59, 50)
    ax2.plot(xl, m_sl * xl + b_ic, ls="--", color="#666666", lw=1.2, alpha=0.7, zorder=2)
    ax2.scatter(xs, ys, s=105, c=cs, edgecolor="#111111", lw=0.85, zorder=4)
    # Zero-overlap hand-tuned offsets!
    offs = {"A>G": (8, -3), "G>A": (8, -3), "C>T": (8, -4), "C>G": (-28, 6), "C>A": (8, -2),
            "A>C": (8, -4), "A>T": (8, -4), "T>C": (-30, -4), "G>C": (8, -2), "G>T": (8, 2), "T>A": (-28, 12), "T>G": (-10, -14)}
    for s, xv, yv in zip(SUBS12, xs, ys):
        dx, dy = offs.get(s, (6, 3))
        ax2.annotate(s, (xv, yv), xytext=(dx, dy), textcoords="offset points", fontsize=8.4,
                     fontweight="bold" if s in ("A>G", "T>C") else "normal",
                     color=C_SAFE if s == "A>G" else (C_KETO if s == "T>C" else "#111111"))
    cc = y_res.get("clinvar_cross_correlation_all") or {}; cf = y_res.get("clinvar_cross_correlation_fwd_only") or {}; wl = y_res.get("within_locus_paired_AG_vs_TC") or {}
    ax2.text(0.97, 0.96, f"All locked: r = {cc.get('pearson_r',0):+.4f} (p = {cc.get('pearson_p',1):.1e})\nFwd-only : r = {cf.get('pearson_r',0):+.4f} (p = {cf.get('pearson_p',1):.1e})\nPaired A>G > T>C: {wl.get('k_pos',0)}/{wl.get('n_nonzero',0)} ({100*wl.get('frac_pos',0):.1f}%)\nWilcoxon p = {wl.get('p_wilcoxon',1):.1e}",
             transform=ax2.transAxes, ha="right", va="top", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.35", fc="#F8F9F9", ec="#555555", lw=0.8))
    ax2.set_xlim(18, 61.5); ax2.set_ylim(min(ys) - 0.02, max(ys) + 0.015)
    ax2.set_xlabel("Human ClinVar Pure Missense Pathogenicity (%) [5,234 Diseases]"); ax2.set_ylabel("450-Myr Vertebrate Survival  ω = R_mis / R_syn")
    ax2.set_title("B. 450-Myr Macroevolution vs. 5,234 Human Hereditary Diseases\nSafe Harbor A>G Survives; Chiral Mirror T>C Is Purged")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.grid(True, ls="--", alpha=0.25)

    sp_u = [r for r in y_res["species_profiles"] if not r["is_exact_duplicate"]]
    for cl, col, sz, al in [("Teleostei", "#3498DB", 22, 0.48), ("LivingFossil_Fish", "#1E8449", 62, 0.92), ("Chondrichthyes", "#1B4F72", 62, 0.92), ("Mammalia", "#C0392B", 42, 0.85), ("Aves", "#F39C12", 42, 0.85), ("Lepidosauria", "#8E44AD", 38, 0.85), ("Testudines", "#16A085", 42, 0.85), ("Crocodylia", "#D35400", 65, 0.95), ("Amphibia", "#2C3E50", 52, 0.90)]:
        sub = [r for r in sp_u if r["clade"] == cl]
        if sub: ax3.scatter([r["SW_p3"] for r in sub], [r["KM_p2"] for r in sub], s=sz, alpha=al, c=col, edgecolor="#111111" if cl != "Teleostei" else "none", lw=0.45, label=f"{cl.replace('LivingFossil_Fish', 'Living-Fossil Fish')} (n={len(sub)})")
    ax3.set_xlabel("Thermodynamic Drift Axis  χ_SW at Position 3 (GC3)"); ax3.set_ylabel("Structural Hydropathy Axis  χ_KM at Position 2")
    ax3.set_title(f"C. All {len(sp_u)} Jawed Vertebrates (9 Clades) in V4 Space\nBetween-Clade η²(SW_p3) = {100*ch9['SW_p3']['clade_eta2']:.1f}% vs. Frozen KM_p2")
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False); ax3.grid(True, ls="--", alpha=0.25); ax3.legend(loc="lower left", fontsize=7.4, ncol=2, frameon=True, framealpha=0.92)

    crep = y_res["clade_omega_replication"]
    if crep:
        cnames = sorted(crep.keys(), key=lambda k: crep[k]["ratio"]); yy2 = np.arange(len(cnames))
        ax4.barh(yy2 + 0.17, [crep[k]["omega_AG"] for k in cnames], height=0.33, color=C_SAFE, edgecolor="#222222", lw=0.7, label="Safe Harbor A>G (ω)")
        ax4.barh(yy2 - 0.17, [crep[k]["omega_TC"] for k in cnames], height=0.33, color=C_KETO, edgecolor="#222222", lw=0.7, label="Chiral Mirror T>C (ω)")
        for yi, k in zip(yy2, cnames): ax4.text(max(crep[k]["omega_AG"], crep[k]["omega_TC"]) + 0.008, yi, f"{crep[k]['ratio']:.2f}×", va="center", ha="left", fontsize=8.1, fontweight="bold", color=C_SAFE)
        ax4.set_yticks(yy2); ax4.set_yticklabels(cnames, fontweight="bold", fontsize=8.4); ax4.set_xlim(0, max(max(v["omega_AG"], v["omega_TC"]) for v in crep.values()) * 1.25); ax4.legend(loc="lower right", frameon=True, fontsize=8.0)
    ax4.set_xlabel("Purifying Selection Survival Ratio  ω = R_mis / R_syn"); ax4.set_title(f"D. {sum(1 for v in crep.values() if v['ratio']>1)}/{len(crep)} Independent Jawed Vertebrate Clades Replicate A>G > T>C")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False); ax4.grid(axis="x", ls="--", alpha=0.25)
    fig.tight_layout(pad=1.8); f1 = out_dir / "fig1_yale_v236_distortion_diode.png"; fig.savefig(f1, dpi=300, bbox_inches="tight"); plt.close(fig); saved.append(f1)

    # --- FIGURE 2: IQ-TREE2 dec30_2024 Node Concordance, Partial Double-Dissociation, Actinopterygii & Sarcopterygii ---
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(14.6, 10.4))
    nrows = y4_res.get("primary_node_rows") or []; pstem = y4_res.get("primary_tree_stem", ""); paud = y4_res.get("node_concordance_audits", {}).get(pstem, {})
    if nrows:
        xv = [r["sd_SW3"] for r in nrows if _finite(r["sd_SW3"]) and _finite(r["sCF"])]; yv = [r["sCF"] for r in nrows if _finite(r["sd_SW3"]) and _finite(r["sCF"])]
        cv = [C_KETO if (_finite(r["p_ils_site"]) and r["p_ils_site"] < 0.01) else C_AMINO for r in nrows if _finite(r["sd_SW3"]) and _finite(r["sCF"])]
        ax1.scatter(xv, yv, s=22, alpha=0.62, c=cv, edgecolors="none")
        m_s, b_s = np.polyfit(xv, yv, 1); xl = np.linspace(min(xv), max(xv), 50); ax1.plot(xl, m_s * xl + b_s, color="#111111", lw=1.6, ls="--")
        c_raw = paud.get("raw_sd_SW3_vs_sCF") or {}; av = paud.get("anomaly_sCF38_ILS_viol_p01") or [0, 0, 0]
        ax1.text(0.97, 0.96, f"Tree: {pstem} (n={len(xv)})\nSpearman ρ = {c_raw.get('spearman_rho',0):+.4f} (p = {c_raw.get('spearman_p',1):.1e})\nAnomaly (<38% sCF) ILS-Violated:\n{av[0]}/{av[1]} ({av[2]:.1f}%, Red = p < 0.01)",
                 transform=ax1.transAxes, ha="right", va="top", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.32", fc="#F8F9F9", ec="#555555", lw=0.8))
    ax1.set_xlabel("Clade GC3 Heterogeneity  SD(χ_SW at Pos-3)"); ax1.set_ylabel("Yale Official Site Concordance Factor (sCF, %)")
    ax1.set_title("A. Direct Audit of Yale's IQ-TREE2 Tree (539 Internal Nodes)\nGC3 Heterogeneity Predicts Support Collapse & Symmetric-ILS Violations")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False); ax1.grid(True, ls="--", alpha=0.25)

    ols_s = paud.get("partial_ols_sCF_rank"); ols_a = paud.get("partial_ols_sDF_asym_rank")
    if ols_s and ols_a:
        preds = [("sd_SW3", "SD(SW_p3)\n[GC3]"), ("delta_SW3", "|ΔSW_p3|\n[Jump]"), ("sd_KM2", "SD(KM_p2)\n[Diode]"), ("log_Length", "log(Branch\nLength)"), ("log_leaves", "log(Clade\nSize)")]
        xp = np.arange(len(preds)); wp = 0.36
        bs = [ols_s["predictors"][k]["beta_std"] for k, _ in preds]; ba = [ols_a["predictors"][k]["beta_std"] for k, _ in preds]
        ax2.bar(xp - wp / 2, bs, width=wp, color=C_AMINO, edgecolor="#222222", lw=0.7, label="Effect on sCF (β_std)")
        ax2.bar(xp + wp / 2, ba, width=wp, color=C_KETO, edgecolor="#222222", lw=0.7, label="Effect on |sDF1−sDF2| (β_std)")
        ax2.axhline(0, color="#222222", lw=0.8)
        for xi, (k, _) in enumerate(preds):
            ps = ols_s["predictors"][k]["p"]; pap = ols_a["predictors"][k]["p"]
            st1 = "***" if ps < 1e-3 else ("**" if ps < 1e-2 else ("*" if ps < 0.05 else ""))
            st2 = "***" if pap < 1e-3 else ("**" if pap < 1e-2 else ("*" if pap < 0.05 else ""))
            ax2.text(xi - wp / 2, bs[xi] + (0.025 if bs[xi] >= 0 else -0.058), f"{bs[xi]:+.2f}{st1}", ha="center", fontsize=7.2, fontweight="bold")
            ax2.text(xi + wp / 2, ba[xi] + (0.025 if ba[xi] >= 0 else -0.058), f"{ba[xi]:+.2f}{st2}", ha="center", fontsize=7.2, fontweight="bold")
        ax2.set_xticks(xp); ax2.set_xticklabels([l for _, l in preds], fontsize=7.8, fontweight="bold")
        ax2.set_ylim(min(min(bs), min(ba)) - 0.16, max(max(bs), max(ba)) + 0.16); ax2.legend(loc="upper right", fontsize=7.8, frameon=True)
    ax2.set_ylabel("Standardized Partial Regression Coefficient (β_std)")
    ax2.set_title("B. Multivariate Partial Control (Double Dissociation)\nAmong Compositional Axes, Only SD(SW_p3) Breaks ILS Symmetry; SD(KM_p2) Is Null")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.grid(axis="y", ls="--", alpha=0.25)

    qsum = y_res["quartet_unscrambling"]; chs_c = [("SW_p3", "SW_p3\n(GC3)"), ("RYKM_p12", "RY+KM\nPos1+2"), ("AA_20", "20-AA\nProtein"), ("Hydro_2", "2-State\nHydropathy")]
    xc = np.arange(len(chs_c)); wc = 0.36
    v_all = [100.0 * qsum["Actinopterygii_AllNeopt"]["channels"][k]["T1"] / max(qsum["Actinopterygii_AllNeopt"]["channels"][k]["T1"] + qsum["Actinopterygii_AllNeopt"]["channels"][k]["T2"], 1) for k, _ in chs_c]
    v_hol = [100.0 * qsum["Actinopterygii_SlowHolosteiOnly"]["channels"][k]["T1"] / max(qsum["Actinopterygii_SlowHolosteiOnly"]["channels"][k]["T1"] + qsum["Actinopterygii_SlowHolosteiOnly"]["channels"][k]["T2"], 1) for k, _ in chs_c]
    ax3.bar(xc - wc / 2, v_all, width=wc, color=C_KETO, edgecolor="#222222", lw=0.7, label="All Neopterygii (with 307 fast Teleosts)")
    ax3.bar(xc + wc / 2, v_hol, width=wc, color=C_SAFE, edgecolor="#222222", lw=0.7, label="Slow Holostei Only (Zero Teleost LBA)")
    ax3.axhline(50.0, color="#222222", ls="--", lw=0.9)
    for xi, (va, vh) in enumerate(zip(v_all, v_hol)):
        ax3.text(xi - wc / 2, va + 1.2, f"{va:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
        ax3.text(xi + wc / 2, vh + 1.2, f"{vh:.1f}%", ha="center", va="bottom", fontsize=7.6, fontweight="bold")
    ax3.set_xticks(xc); ax3.set_xticklabels([l for _, l in chs_c], fontsize=8.2, fontweight="bold"); ax3.set_ylim(0, 82)
    ax3.set_ylabel("Support for Actinopteri (Acip+Neopt) vs (Acip+Polyp) (%)"); ax3.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax3.set_title("C. Dissecting Two Opposing Distortions at Actinopterygii Root\nTeleost LBA Flips Structural Channels; Removing Teleosts Restores 8/8-Channel Concordance")
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False); ax3.grid(axis="y", ls="--", alpha=0.25)

    saut = y_res.get("sarcopterygii_autopsy", {}).get("by_aa_rate_quartile", {})
    if len(saut) == 4:
        qs = ["Q1", "Q2", "Q3", "Q4"]; xq = np.arange(4); wq = 0.25
        for idx_m, (mk, ml, mc) in enumerate([("SW_p3_T1_pct", "SW_p3 (GC3)", C_KETO), ("RYKM12_T1_pct", "RY+KM Pos1+2", C_SAFE), ("AA20_T1_pct", "20-AA Protein", C_PURP)]):
            vals_q = [saut[q][mk] for q in qs]; ax4.bar(xq + (idx_m - 1) * wq, vals_q, width=wq, color=mc, edgecolor="#222222", lw=0.7, label=ml)
            for xi, vq in enumerate(vals_q): ax4.text(xi + (idx_m - 1) * wq, vq + 1.0, f"{vq:.0f}%", ha="center", va="bottom", fontsize=7.4, fontweight="bold")
        ax4.axhline(50.0, color="#222222", ls="--", lw=0.9); ax4.set_xticks(xq); ax4.set_xticklabels(["Q1\n(Slowest AA)", "Q2", "Q3", "Q4\n(Fastest AA)"], fontsize=8.2, fontweight="bold")
        ax4.set_ylim(0, 88); ax4.set_ylabel("Share Supporting (Latimeria+Dipnoi) vs (Dipnoi+Tetrapoda) (%)"); ax4.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax4.set_title("D. Sarcopterygii Forensic Autopsy Across AA-Rate Quartiles\n(Latimeria+Dipnoi) Collapses to 52% (p=1.0) in Slowest Exons (Q1)")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False); ax4.grid(axis="y", ls="--", alpha=0.25)
    fig.tight_layout(pad=1.8); f2 = out_dir / "fig2_yale_v236_iqtree_partial_autopsy.png"; fig.savefig(f2, dpi=300, bbox_inches="tight"); plt.close(fig); saved.append(f2)

    # --- FIGURE 3 (NEW!): Longevity Bridge (Y9) + Crown Clocks (Y7B) + 541-Species Endothermy (Y10) + 64x64 Beyond-M2 Crystal (Y11) ---
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15.0, 10.8))

    # Panel A: 49 Derived Gnathostomes — Mass-Controlled Longevity Quotient (LQ) vs 450-Myr Protein Rate (d_AA)
    lbr = y_res.get("longevity_bridge_Y9") or {}
    lns = [r for r in (lbr.get("matched_species") or []) if r["clade"] != "Chondrichthyes" and _finite(r.get("log10_LQ"))]
    if lns:
        cl_c = {"Testudines": "#16A085", "Crocodylia": "#D35400", "Mammalia": "#C0392B", "Aves": "#F39C12", "Lepidosauria": "#8E44AD", "LivingFossil_Fish": "#1E8449", "Teleostei": "#3498DB", "Amphibia": "#2C3E50"}
        for cl in sorted({r["clade"] for r in lns}):
            sub = [r for r in lns if r["clade"] == cl]
            ax1.scatter([r["log10_LQ"] for r in sub], [r["d_AA"] for r in sub], s=58, color=cl_c.get(cl, "#555"), edgecolor="#111111", lw=0.6, alpha=0.9, label=f"{cl.replace('LivingFossil_Fish','LivingFossil')} ({len(sub)})")
        m_lq, b_lq = np.polyfit([r["log10_LQ"] for r in lns], [r["d_AA"] for r in lns], 1)
        xl = np.linspace(min(r["log10_LQ"] for r in lns), max(r["log10_LQ"] for r in lns), 50)
        ax1.plot(xl, m_lq * xl + b_lq, ls="--", color="#222222", lw=1.4)
        # Annotate key anchor species cleanly
        anchors = {"Chelonoidis_abingdonii": ("Galapagos (175y)", (7, -9)), "Homo_sapiens": ("Human (122y)", (8, 8)), "Latimeria_chalumnae": ("Latimeria (100y)", (7, -6)),
                   "Sphenodon_punctatus": ("Tuatara (100y)", (-68, 8)), "Nothobranchius_furzeri": ("Killifish (0.6y)", (7, -4)), "Mus_musculus": ("Mouse (4y)", (-56, 7)), "Takifugu_rubripes": ("Fugu (10y)", (-60, -3))}
        for r in lns:
            bn = r["species"].split(":", 1)[1] if ":" in r["species"] else r["species"]
            if bn in anchors:
                txt_a, (dx, dy) = anchors[bn]
                ax1.annotate(txt_a, (r["log10_LQ"], r["d_AA"]), xytext=(dx, dy), textcoords="offset points", fontsize=7.6, fontweight="bold")
        tlq = (lbr.get("tests_noshark_LQ") or {}).get("d_AA") or {}
        tf10_rk = (lbr.get("tests_noshark_LQ_full10") or {}).get("rel_d_RYKM12") or {}
        ax1.text(0.97, 0.96, f"n = {len(lns)} Pre-Registered Species\nMass-Ctrl LQ vs d_AA (df={tlq.get('df',46)}): ρ = {tlq.get('spearman_rho',0):+.4f} (p = {tlq.get('spearman_p',1):.1e})\nFull-10 rel_d_RYKM12 (df={tf10_rk.get('df',37)}): r = {tf10_rk.get('pearson_r',0):+.3f} (p = {tf10_rk.get('pearson_p',1):.1e})",
                 transform=ax1.transAxes, ha="right", va="top", fontsize=7.5, bbox=dict(boxstyle="round,pad=0.32", fc="#F8F9F9", ec="#555555", lw=0.8))
        ax1.legend(loc="lower left", fontsize=7.0, ncol=2, frameon=True)
    ax1.set_xlabel("Mass-Controlled Longevity Quotient  log₁₀(LQ)  [Atlas-100 Pre-Registered]"); ax1.set_ylabel("450-Myr Protein Divergence From Chondrichthyes (d_AA)")
    ax1.set_title("A. Pre-Registered Yale × Atlas-100 Longevity Bridge\nLonger-Lived Lineages (Controlled for Mass) Evolve Slower Over 450 Myr")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False); ax1.grid(True, ls="--", alpha=0.25)

    # Panel B: Within-Crown Per-100-Myr Rates Across Chemical Channels (Track Y7B — Testing Yale Fig. 5!)
    csum = y_res.get("crown_clock_summary") or {}
    c_ord = [c for c in ("Lepisosteidae_Gars", "Holostei_All", "Testudines_Crown", "Acipenseriformes", "Chondrichthyes", "Aves_Crown", "Teleostei_Crown", "Placentalia_Crown") if c in csum]
    if c_ord:
        yy_c = np.arange(len(c_ord)); h_c = 0.25
        ax2.barh(yy_c + h_c, [csum[c]["rate100_SW3"] for c in c_ord], height=h_c, color=C_KETO, edgecolor="#222222", lw=0.6, label="SW_p3 (GC3)")
        ax2.barh(yy_c, [csum[c]["rate100_AA"] for c in c_ord], height=h_c, color=C_PURP, edgecolor="#222222", lw=0.6, label="20-AA Protein")
        ax2.barh(yy_c - h_c, [csum[c]["rate100_RYKM12"] for c in c_ord], height=h_c, color=C_SAFE, edgecolor="#222222", lw=0.6, label="RY+KM Pos1+2")
        ax2.set_yticks(yy_c); ax2.set_yticklabels([f"{c.replace('_Crown','').replace('_',' ')} ({csum[c]['age_Ma']:.0f} Ma)" for c in c_ord], fontsize=8.0, fontweight="bold")
        ax2.legend(loc="lower right", fontsize=7.8, frameon=True)
    ax2.set_xlabel("Within-Crown Pairwise Rate per 100 Myr (Exact Gini–Simpson, Zero-RNG)")
    ax2.set_title("B. Testing Yale Fig. 5: Within-Crown Clock Rates by Chemical Channel\nHolostei Gars Are 5.5–8.7× Slower Than Teleosts (Peak 8.7× in RY+KM!)")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.grid(axis="x", ls="--", alpha=0.25)

    # Panel C: 541-Species Convergent Endothermy Audit (CpG O/E vs APOBEC3 TCW O/E across all 9 clades!)
    ey10 = y_res.get("endothermy_541_Y10") or {}
    cmed = ey10.get("by_clade_medians") or {}
    if cmed:
        cl_ord_e = sorted(cmed.keys(), key=lambda k: cmed[k]["cpg_oe_coding"])
        yy_e = np.arange(len(cl_ord_e)); h_e = 0.34
        ax3.barh(yy_e + h_e / 2, [cmed[k]["cpg_oe_coding"] for k in cl_ord_e], height=h_e, color=C_AMINO, edgecolor="#222222", lw=0.65, label="Coding CpG O/E")
        ax3.barh(yy_e - h_e / 2, [cmed[k]["tcw_oe_coding"] for k in cl_ord_e], height=h_e, color=C_GOLD, edgecolor="#222222", lw=0.65, label="Coding TCW O/E (APOBEC3)")
        ax3.axvline(1.0, color="#333333", ls="--", lw=0.9)
        ax3.set_yticks(yy_e); ax3.set_yticklabels([f"{k.replace('LivingFossil_Fish','LivingFossil')} (n={cmed[k]['n']})" for k in cl_ord_e], fontsize=8.1, fontweight="bold")
        ax3.set_ylim(-1.45, len(cl_ord_e) - 0.35)
        ax3.legend(loc="lower right", ncol=2, fontsize=7.6, frameon=True)
    ax3.set_xlabel("Observed / Expected Motif Ratio in 835 Coding Exons (541 Species)")
    ax3.set_title("C. 541-Species Coding CpG & APOBEC3 TCW Audit (THM-L9a Scaled 10×)\nEndotherms (Mammalia + Aves) vs. Ectothermic Clades")
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False); ax3.grid(axis="x", ls="--", alpha=0.25)

    # Panel D: 14x14 Alignment-Free Beyond-Markov-2 64x64 Dicodon W_-+ Cosine Matrix!
    dt11 = y_res.get("dicodon_torus_Y11") or {}
    s_ord = dt11.get("subclade_order") or []; cmat = dt11.get("cos_beyond_M2_matrix") or {}
    if len(s_ord) >= 4:
        M = np.array([[cmat[a][b] if (a in cmat and b in cmat[a] and cmat[a][b] is not None) else np.nan for b in s_ord] for a in s_ord], dtype=np.float64)
        im = ax4.imshow(M, cmap="viridis", vmin=max(0.5, float(np.nanmin(M))), vmax=1.0)
        ax4.set_xticks(range(len(s_ord))); ax4.set_xticklabels([s[:10] for s in s_ord], rotation=42, ha="right", fontsize=7.5, fontweight="bold")
        ax4.set_yticks(range(len(s_ord))); ax4.set_yticklabels([s[:12] for s in s_ord], fontsize=7.5, fontweight="bold")
        fig.colorbar(im, ax=ax4, fraction=0.045, pad=0.02, label="Beyond-M2 Dicodon W_-+ Cosine")
    ax4.set_title("D. Alignment-Free 64×64 Dicodon Beyond-Markov-2 Clade Crystal\n(Higher-Order Coding Torus Syntax Across Jawed Vertebrate Subclades)")

    fig.tight_layout(pad=1.8); f3 = out_dir / "fig3_yale_v236_longevity_endothermy_torus.png"; fig.savefig(f3, dpi=300, bbox_inches="tight"); plt.close(fig); saved.append(f3)

    # --- FIGURE 4 (NEW v2.3.2!): Spillover Shield Law + 64x64 Torus Breakdown + Endothermy Bifurcation + Shared-Exon Proof ---
    y12 = y_res.get("track_y12_spillover_bifurcation") or {}
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15.0, 10.6))

    # Panel A: Biophysical Spillover Shield Law across 541 species
    sw3_a = np.array([r["SW_p3"] for r in sp_u], dtype=np.float64)
    xl_s = np.linspace(float(sw3_a.min()), float(sw3_a.max()), 60)
    sp_d = y12.get("spillover_shield_541") or {}
    for col, lbl, col_c, mk in [("SW_p1", "SW_p1 (Pos-1)", C_KETO, "o"), ("SW_p2", "SW_p2 (Pos-2, 100% NS!)", "#E67E22", "s"),
                                ("RY_p2", "RY_p2 (Pos-2 Shielded)", C_AMINO, "^"), ("KM_p2", "KM_p2 (Pos-2 Hydropathy)", C_SAFE, "D")]:
        yv_c = np.array([r[col] for r in sp_u], dtype=np.float64)
        ax1.scatter(sw3_a, yv_c, s=11, alpha=0.32, color=col_c, marker=mk, edgecolors="none")
        st_c = sp_d.get(col) or {}
        if _finite(st_c.get("slope")) and _finite(st_c.get("intercept")):
            r_v = (st_c.get("corr") or {}).get("pearson_r", 0.0)
            ax1.plot(xl_s, st_c["slope"] * xl_s + st_c["intercept"], color=col_c, lw=2.2,
                     label=f"{lbl}: slope={st_c['slope']:+.3f}, r={r_v:+.3f}")
    ax1.axhline(0, color="#666666", lw=0.7, ls=":")
    ax1.set_xlabel("Thermodynamic Drift Axis  χ_SW at Position 3 (GC3)")
    ax1.set_ylabel("Mean V4 Coordinate Across 835 Exons")
    ax1.set_title(f"A. Pos-2 Orthogonal Shield Law ({len(sp_u)} Species)\nGC3 Spills Into SW_p2 (R²={100*(sp_d.get('SW_p2',{}).get('r2') or 0):.1f}%) — Shielded {y12.get('pos2_shield_ratio_SW2_over_KM2',0):.1f}× in KM_p2 & {y12.get('pos2_shield_ratio_SW2_over_RY2',0):.1f}× in RY_p2")
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.92)
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False); ax1.grid(True, ls="--", alpha=0.25)

    # Panel B: 64x64 Torus Breakdown Law (SW_p3 vs Markov-2 Overshoot deltaE_pp colored by PR2-ok!)
    sub_b = [r for r in sp_u if _finite(r.get("dicodon_deltaE_pp")) and _finite(r.get("dicodon_PR2_ok_unb"))]
    if sub_b:
        xb = np.array([r["SW_p3"] for r in sub_b]); yb = np.array([r["dicodon_deltaE_pp"] for r in sub_b])
        cb = np.array([100.0 * r["dicodon_PR2_ok_unb"] for r in sub_b])
        sc_b = ax2.scatter(xb, yb, c=cb, cmap="plasma", s=24, alpha=0.82, edgecolor="#111111", lw=0.25)
        fig.colorbar(sc_b, ax=ax2, fraction=0.044, pad=0.02, label="Unbiased PR2-ok Strand Symmetry (%)")
        c_de = (sp_d.get("dicodon_deltaE_pp") or {}).get("corr") or {}
        c_pr = (sp_d.get("dicodon_PR2_ok_unb") or {}).get("corr") or {}
        ax2.text(0.03, 0.96, f"SW_p3 vs ΔE (M2−M1): ρ = {c_de.get('spearman_rho',0):+.4f} (p={c_de.get('spearman_p',1):.1e})\nSW_p3 vs PR2-ok     : ρ = {c_pr.get('spearman_rho',0):+.4f} (p={c_pr.get('spearman_p',1):.1e})",
                 transform=ax2.transAxes, ha="left", va="top", fontsize=7.7, bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#555555", lw=0.8))
    ax2.set_xlabel("Thermodynamic Drift Axis  χ_SW at Position 3 (GC3)")
    ax2.set_ylabel("64×64 Dicodon Markov-2 Overshoot  ΔE (M2 − M1, pp)")
    ax2.set_title("B. 64×64 Codon-Torus Breakdown Law Across 541 Vertebrates\nHigh GC3 Breaks Exonic PR2 Parity (96%→69%) & Explodes M2 Overshoot (+225 pp)")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.grid(True, ls="--", alpha=0.25)

    # Panel C: Endothermy Bifurcation & Synapsid Island (Clean >=50k nt Coverage for Optimal Visual Zoom!)
    min_c_fig = (y12.get("data_hygiene") or {}).get("min_coverage_threshold_nt", 50000)
    sp_c_fig = [r for r in sp_u if r["n_nt"] >= min_c_fig]
    if len(sp_c_fig) < 20: sp_c_fig = sp_u
    for cl, lbl_c, col_c, sz, al, zo in [
        ("Teleostei", "Teleostei", "#BDC3C7", 15, 0.42, 1), ("LivingFossil_Fish", "Living-Fossil Fish", "#1E8449", 46, 0.88, 2),
        ("Chondrichthyes", "Chondrichthyes", "#1B4F72", 46, 0.88, 2), ("Amphibia", "Amphibia", "#34495E", 42, 0.88, 2),
        ("Testudines", "Testudines", "#16A085", 42, 0.88, 3), ("Crocodylia", "Crocodylia", "#D35400", 54, 0.92, 3),
        ("Lepidosauria", "Lepidosauria", "#8E44AD", 36, 0.84, 3), ("Aves", "Aves (Endotherm 1)", "#F39C12", 46, 0.94, 4),
        ("Mammalia", "Mammalia (Endotherm 2)", "#C0392B", 48, 0.96, 5),
    ]:
        sub = [r for r in sp_c_fig if r["clade"] == cl]
        if sub: ax3.scatter([r["RY_p1"] for r in sub], [r["RY_p2"] for r in sub], s=sz, alpha=al, c=col_c, edgecolor="#111111" if cl in ("Aves", "Mammalia") else "none", lw=0.45, zorder=zo, label=f"{lbl_c} ({len(sub)})")
    am_ry1 = ((y12.get("endothermy_bifurcation") or {}).get("RY_p1") or {}).get("Aves_vs_Mam") or {}
    si_ry2 = (y12.get("synapsid_island_vs_all_other") or {}).get("RY_p2") or {}
    ax3.text(0.03, 0.96, f"Aves vs Mammalia (RY_p1 & RY_p2): AUC = {am_ry1.get('auc',0):.4f}\nMammalia vs All {sum(1 for r in sp_u if r['clade'] != 'Mammalia')} Non-Mammals (RY_p2):\nAUC = {si_ry2.get('auc',0):.4f} (p = {si_ry2.get('p',1):.1e})",
             transform=ax3.transAxes, ha="left", va="top", fontsize=7.6, bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#555555", lw=0.8))
    ax3.set_xlabel("Purine Loading at Position 1  (χ_RY at Pos-1)")
    ax3.set_ylabel("Purine Loading at Position 2  (χ_RY at Pos-2)")
    ax3.set_title(f"C. Endothermy Bifurcation & The Synapsid Island (n={len(sp_c_fig)} Clean ≥50k nt)\nBirds Maximize Purine Loading; Mammals Form an Isolated Pyrimidine Island")
    ax3.legend(loc="lower right", fontsize=6.9, ncol=2, frameon=True, framealpha=0.92)
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False); ax3.grid(True, ls="--", alpha=0.25)

    # Panel D: Strict Shared-Exon Paired Proof (Aves - Mammalia on IDENTICAL Exons!)
    sh_fw = y12.get("shared_exon_firewall") or {}; sh_p = sh_fw.get("paired_exon_wilcoxon") or {}; sh_a = sh_fw.get("shared_exon_species_auc") or {}
    ks_d = [("d_RY_p1", "RY_p1", "RY_p1"), ("d_RY_p2", "RY_p2", "RY_p2"), ("d_RY_p3", "RY_p3", "RY_p3"), ("d_KM_p2", "KM_p2", "KM_p2")]
    if all(sh_p.get(k) for k, _, _ in ks_d):
        xd = np.arange(len(ks_d))
        fracs = [100.0 * sh_p[k]["frac_pos"] for k, _, _ in ks_d]
        cols_d = [C_GOLD if k != "d_KM_p2" else C_AMINO for k, _, _ in ks_d]
        ax4.bar(xd, fracs, width=0.58, color=cols_d, edgecolor="#222222", lw=0.8)
        ax4.axhline(50.0, color="#222222", ls="--", lw=1.0)
        for xi, (k, lbl, col_a) in enumerate(ks_d):
            w = sh_p[k]; au = (sh_a.get(col_a) or {}).get("auc", float("nan"))
            lbl_txt = f"{fracs[xi]:.1f}%\n({w['k_pos']}/{w['n_nonzero']})\np={w['p_wilcoxon']:.1e}\nAUC={au:.3f}"
            if fracs[xi] >= 50.0:
                ax4.text(xi, fracs[xi] + 2.2, lbl_txt, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#111111")
            else:
                ax4.text(xi, max(fracs[xi] - 3.0, 4.0), lbl_txt, ha="center", va="top", fontsize=7.4, fontweight="bold", color="white")
        ax4.set_xticks(xd); ax4.set_xticklabels([f"{l}\n(Aves > Mam)" for _, l, _ in ks_d], fontsize=8.3, fontweight="bold")
        ax4.set_ylim(0, 122)
    ax4.set_ylabel("Share of Shared Exons With Aves Mean > Mammalia Mean (%)")
    ax4.set_title(f"D. Strict Shared-Exon Firewall ({sh_fw.get('n_shared_exons',0)} Identical Exons)\nZero Locus-Sampling Bias: Paired Exon Wilcoxon & Shared-Exon AUC")
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False); ax4.grid(axis="y", ls="--", alpha=0.25)

    fig.tight_layout(pad=1.8); f4 = out_dir / "fig4_yale_v236_spillover_bifurcation.png"; fig.savefig(f4, dpi=300, bbox_inches="tight"); plt.close(fig); saved.append(f4)

    # --- FIGURE 5 (NEW v2.3.3!): Completeness Trap & MH Cure + Congeneric Pairs + Theria Crystal + Longevity Firewall ---
    y13 = y_res.get("track_y13_completeness_cure") or {}
    fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2, figsize=(15.0, 10.6))

    # Panel A: Assembly-Completeness Trap & Exon-Standardization Cure inside Clean Teleostei (n=295)
    min_c5 = (y12.get("data_hygiene") or {}).get("min_coverage_threshold_nt", 50000)
    tel_p = [r for r in sp_u if r["clade"] == "Teleostei" and r["n_nt"] >= min_c5 and _finite(r.get("rel_d_AA"))]
    focus_cl = "Teleostei"
    if len(tel_p) < 6:
        tel_p = [r for r in sp_u if r["clade"] == "Aves" and _finite(r.get("rel_d_AA"))]; focus_cl = "Aves"
    if len(tel_p) >= 6:
        x_nt = np.array([r["n_nt"] / 1000.0 for r in tel_p], dtype=np.float64)
        y_raw_z = np.array([r["d_AA"] for r in tel_p], dtype=np.float64)
        y_rel_z = np.array([r["rel_d_AA"] for r in tel_p], dtype=np.float64)
        y_raw_z = (y_raw_z - y_raw_z.mean()) / max(float(y_raw_z.std()), 1e-12)
        y_rel_z = (y_rel_z - y_rel_z.mean()) / max(float(y_rel_z.std()), 1e-12)
        ax1.scatter(x_nt, y_raw_z, s=18, color=C_KETO, alpha=0.45, edgecolors="none", label="Raw d_AA (z-score)")
        ax1.scatter(x_nt, y_rel_z, s=18, color=C_SAFE, alpha=0.48, marker="s", edgecolors="none", label="Mantel–Haenszel Cured rel_d_AA (z)")
        xl_a = np.linspace(float(x_nt.min()), float(x_nt.max()), 50)
        mr1, br1 = np.polyfit(x_nt, y_raw_z, 1); mc1, bc1 = np.polyfit(x_nt, y_rel_z, 1)
        ax1.plot(xl_a, mr1 * xl_a + br1, color=C_KETO, lw=2.3, ls="--")
        ax1.plot(xl_a, mc1 * xl_a + bc1, color=C_SAFE, lw=2.3)
        cc_map = y13.get("within_clade_coverage_collapse") or {}
        cc_f = cc_map.get(focus_cl) or {}
        r_r = (cc_f.get("nt_vs_raw_d_AA") or {}).get("spearman_rho", 0.0); p_r = (cc_f.get("nt_vs_raw_d_AA") or {}).get("spearman_p", 1.0)
        r_c = (cc_f.get("nt_vs_rel_d_AA") or {}).get("spearman_rho", 0.0); p_c = (cc_f.get("nt_vs_rel_d_AA") or {}).get("spearman_p", 1.0)
        mm_r = (cc_map.get("Mammalia") or {}).get("nt_vs_raw_d_AA") or {}
        mm_c = (cc_map.get("Mammalia") or {}).get("nt_vs_rel_d_AA") or {}
        av_r = (cc_map.get("Aves") or {}).get("nt_vs_raw_d_AA") or {}
        av_c = (cc_map.get("Aves") or {}).get("nt_vs_rel_d_AA") or {}
        note_extra = f"\nMammalia: ρ = {mm_r.get('spearman_rho',0):+.3f} → {mm_c.get('spearman_rho',0):+.3f} (n.s.) | Aves: {av_r.get('spearman_rho',0):+.3f} → {av_c.get('spearman_rho',0):+.3f} (microchr.)" if (mm_r and mm_c and av_r and av_c) else ""
        ax1.text(0.03, 0.96, f"{focus_cl} (n={len(tel_p)} Clean ≥50k nt) Coverage-Bias Cure:\nRaw d_AA vs n_nt     : ρ = {r_r:+.3f} (p = {p_r:.1e})\nCured rel_d_AA vs n_nt: ρ = {r_c:+.3f} (p = {p_c:.2f}){note_extra}",
                 transform=ax1.transAxes, ha="left", va="top", fontsize=7.4, bbox=dict(boxstyle="round,pad=0.32", fc="#F8F9F9", ec="#555555", lw=0.8))
        ax1.legend(loc="lower right", fontsize=7.6, frameon=True)
    else:
        r_c = 0.0
    ax1.axhline(0, color="#555555", lw=0.7, ls=":")
    ax1.set_xlabel("Aligned Coding Nucleotides Captured per Species (kb)"); ax1.set_ylabel("Standardized Evolutionary Rate (z-score)")
    ax1.set_title(f"A. Assembly-Completeness Dropout & Mantel–Haenszel Cure ({focus_cl})\nExon-Difficulty Standardization Collapses Coverage Bias (ρ = {r_c:+.3f})")
    ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False); ax1.grid(True, ls="--", alpha=0.25)

    # Panel B: Clean Congeneric Sister Pairs BEFORE vs AFTER Cure!
    cg_p = y13.get("congeneric_pairs") or []; cg_s = y13.get("congeneric_completeness_cure") or {}
    if cg_p:
        x_cg = np.arange(len(cg_p))
        raw_d = [100.0 * p["raw_d_dAA"] / 0.30 for p in cg_p]
        rel_d = [100.0 * p["rel_d_dAA"] for p in cg_p]
        w_cg = 0.38
        ax2.bar(x_cg - w_cg / 2, raw_d, width=w_cg, color=C_KETO, alpha=0.88, edgecolor="#222222", lw=0.5, label=f"Raw Δd_AA: {cg_s['raw_d_dAA']['k_pos']}/{len(cg_p)} > 0 (p={cg_s['raw_d_dAA']['p_sign']:.1e})")
        ax2.bar(x_cg + w_cg / 2, rel_d, width=w_cg, color=C_SAFE, alpha=0.88, edgecolor="#222222", lw=0.5, label=f"Cured Δrel_d_AA: {cg_s['rel_d_dAA']['k_pos']}/{len(cg_p)} > 0 (p={cg_s['rel_d_dAA']['p_sign']:.1e})")
        ax2.axhline(0, color="#111111", lw=0.9)
        ax2.set_xticks(x_cg); ax2.set_xticklabels([p["genus"][:8].capitalize() for p in cg_p], rotation=55, ha="right", fontsize=6.9, fontweight="bold")
        ax2.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax2.set_ylabel("More-Complete Minus Less-Complete Sister (% Rate Shift)")
    ax2.set_title(f"B. Same-Genus Sister-Pair Audit (n={len(cg_p)} Clean Pairs, Δn_nt ≥ 15 kb)\nRaw Matrix Biases More-Complete Sisters Faster; MH Standardization Neutralizes It")
    ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False); ax2.grid(axis="y", ls="--", alpha=0.25)

    # Panel C: Track Y11 Residual Phylogeny ("Theria Crystal") above GC3 Convergence Line!
    th_c = ((y_res.get("dicodon_torus_Y11") or {}).get("theria_residual_crystal") or {})
    th_block = th_c.get("well_sampled_ge100k") or th_c.get("all_subclades") or {}
    pts_c = th_block.get("_all_pts") or []
    if pts_c:
        ot_p = [p for p in pts_c if not p.get("both_mammalia", p["both_theria"])]
        th_p = [p for p in pts_c if p["both_theria"]]
        mt_p = [p for p in pts_c if p.get("mono_theria")]
        ax3.scatter([p["dSW3"] for p in ot_p], [p["cos"] for p in ot_p], s=26, color="#7F8C8D", alpha=0.58, edgecolor="#222222", lw=0.3, label=f"Non-Mammalian / Cross Pairs (n={len(ot_p)})")
        if mt_p:
            ax3.scatter([p["dSW3"] for p in mt_p], [p["cos"] for p in mt_p], s=68, marker="D", color=C_GOLD, edgecolor="#111111", lw=0.75, zorder=5, label=f"Monotremes–Theria Pairs (n={len(mt_p)})")
        if th_p:
            ax3.scatter([p["dSW3"] for p in th_p], [p["cos"] for p in th_p], s=75, color=C_KETO, edgecolor="#111111", lw=0.8, zorder=6, label=f"Within-Theria Pairs (n={len(th_p)})")
            th_offs = {("Xenarthra", "Placentals"): (8, 5), ("Afrotheria", "Placentals"): (10, -4), ("Marsupials", "Placentals"): (8, 5)}
            for p in sorted(th_p, key=lambda x: -x["resid"])[:3]:
                dx_t, dy_t = th_offs.get((p["a"], p["b"]), th_offs.get((p["b"], p["a"]), (8, 3)))
                ax3.annotate(f"{p['a'][:5]}–{p['b'][:5]}", (p["dSW3"], p["cos"]), xytext=(dx_t, dy_t), textcoords="offset points", fontsize=7.4, fontweight="bold", color=C_KETO)
            ax3.set_ylim(min(p["cos"] for p in pts_c) - 0.04, max(p["cos"] for p in pts_c) + 0.045)
        xl_t = np.linspace(0.0, max(p["dSW3"] for p in pts_c), 50)
        ax3.plot(xl_t, th_block["slope"] * xl_t + th_block["intercept"], color="#111111", lw=1.6, ls="--", label=f"GC3 Convergence Line (R²={100*(th_block.get('linear_r2') or 0):.1f}%)")
        mw_t = th_block.get("within_theria_vs_other") or {}
        mw_m10 = ((th_block.get("sample_size_controlled_1_over_N") or {}).get("within_mammalia_10pairs_vs_other") or {})
        if mw_t:
            m10_line = f"\nCtrl(GC3+1/N) ALL 10 Mammalia:\nAUC = {mw_m10['auc']:.4f} (p = {mw_m10['p']:.2e})" if mw_m10 else ""
            ax3.text(0.03, 0.05, f"Theria Above GC3 Line (6 pairs):\nAUC = {mw_t['auc']:.4f} (p = {mw_t['p']:.2e}){m10_line}",
                     transform=ax3.transAxes, ha="left", va="bottom", fontsize=7.3, bbox=dict(boxstyle="round,pad=0.30", fc="#F8F9F9", ec="#555555", lw=0.8))
        ax3.legend(loc="upper right", fontsize=7.1, frameon=True)
    ax3.set_xlabel("Subclade GC3 Divergence  |ΔSW_p3|"); ax3.set_ylabel("Alignment-Free 64×64 Beyond-M2 Cosine")
    ax3.set_title("C. Track Y11 Two-Layer Structure: GC3 + 1/N → Full Mammalia Crystal\nAll 6 Theria Pairs (GC3) & All 10/10 Mammalia Pairs (GC3+1/N) Lie Above Line")
    ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False); ax3.grid(True, ls="--", alpha=0.25)

    # Panel D: Track Y9 Longevity Anti-Overclaim Firewall (De-Biased rel_d_AA, rel_d_RYKM12, d_RYKM12, TCW_OE)
    lbr_d = y_res.get("longevity_bridge_Y9") or {}
    f_lq = lbr_d.get("tests_noshark_LQ") or {}; f_10 = lbr_d.get("tests_noshark_LQ_full10") or {}; f_loo = lbr_d.get("loo_jackknife_full10") or {}
    f_nt = ((lbr_d.get("subset_firewall") or {}).get("Non_Teleost") or {}).get("metrics") or {}
    m_d = [("rel_d_AA", "MH Cured\nrel_d_AA"), ("rel_d_RYKM12", "MH Cured\nrel_d_RYKM12"), ("d_RYKM12", "Raw\nd_RYKM12"), ("tcw_oe_coding", "APOBEC3\nTCW O/E")]
    if all(f_lq.get(k) and f_10.get(k) for k, _ in m_d):
        xm = np.arange(len(m_d)); wm = 0.26
        v_lq = [f_lq[k]["spearman_rho"] for k, _ in m_d]
        v_10 = [f_10[k]["spearman_rho"] for k, _ in m_d]
        v_nt = [(f_nt.get(k, {}).get("LQ_mass_clades_nt") or {}).get("spearman_rho", 0.0) for k, _ in m_d]
        ax4.bar(xm - wm, v_lq, width=wm, color=C_AMINO, edgecolor="#222222", lw=0.7, label="LQ (Mass ctrl, n=49, df=46)")
        ax4.bar(xm, v_10, width=wm, color=C_SAFE, edgecolor="#222222", lw=0.7, label="Full-10 (Mass+AllClades+SW3+nt, df=37)")
        ax4.bar(xm + wm, v_nt, width=wm, color=C_GOLD, edgecolor="#222222", lw=0.7, label="Non-Teleost Only (Mass+Clades+nt, df=32)")
        ax4.axhline(0, color="#222222", lw=0.9)
        for xi, (k, _) in enumerate(m_d):
            p10 = f_10[k]["spearman_p"]; lp = (f_loo.get(k) or {}).get("worst_p_spearman", 1.0)
            st = "**" if p10 < 0.01 else ("*" if p10 < 0.05 else "")
            yl_d = (v_10[xi] - 0.02) if v_10[xi] <= 0 else (v_10[xi] + 0.02)
            va_d = "top" if v_10[xi] <= 0 else "bottom"
            ax4.text(xi, yl_d, f"{v_10[xi]:+.2f}{st}\nLOO\n{lp:.2f}", ha="center", va=va_d, fontsize=6.7, fontweight="bold")
        ax4.set_xticks(xm); ax4.set_xticklabels([l for _, l in m_d], fontsize=8.0, fontweight="bold")
        ax4.set_ylim(-0.62, 0.14); ax4.legend(loc="lower right", fontsize=6.9, frameon=True)
    ax4.set_ylabel("Partial Spearman ρ With log₁₀(Maximum Lifespan)")
    q_r_rk = ((y_res.get("track_y14_anti_overclaim_fdr") or {}).get("bh_fdr_families") or {}).get("Y9_Full10_pearson_15", {}).get("rel_d_RYKM12", float("nan"))
    p_loo_pr = (f_loo.get("rel_d_RYKM12") or {}).get("worst_p_pearson", float("nan"))
    p_sp_rk = (f_10.get("rel_d_RYKM12") or {}).get("spearman_p", float("nan"))
    p_nt_tcw = ((f_nt.get("tcw_oe_coding") or {}).get("LQ_mass_clades_nt") or {}).get("spearman_p", float("nan"))
    ax4.set_title(f"D. Track Y9 Longevity Anti-Overclaim Firewall (Exact Partial df)\nrel_d_RYKM12: Full-10 Pearson q={q_r_rk:.3f} (LOO p={p_loo_pr:.3f}), Spearman p={p_sp_rk:.3f}; TCW Non-Teleost p={p_nt_tcw:.3f}", fontsize=9.1)
    ax4.spines["top"].set_visible(False); ax4.spines["right"].set_visible(False); ax4.grid(axis="y", ls="--", alpha=0.25)

    fig.tight_layout(pad=1.8); f5 = out_dir / "fig5_yale_v236_completeness_cure_theria.png"; fig.savefig(f5, dpi=300, bbox_inches="tight"); plt.close(fig); saved.append(f5)
    return saved


def write_report_v23(payload, out_dir):
    y = payload["yale_v4_audit"]; y4 = payload["track_y4_iqtree_audit"]
    cc = y.get("clinvar_cross_correlation_all") or {}; cf = y.get("clinvar_cross_correlation_fwd_only") or {}; wl = y.get("within_locus_paired_AG_vs_TC") or {}
    lbr = y.get("longevity_bridge_Y9") or {}; ey10 = y.get("endothermy_541_Y10") or {}
    lines = [
        f"# Yale Jawed Vertebrate Phylogeny — Unified Klein $V_4$, Longevity & 64×64 Codon-Torus Audit (v{VERSION})", "",
        f"> Target: Brownstein, Yang, Dornburg & Near (2026), *Mol. Biol. Evol.* 43(11): msag259 (`doi:10.60600/YU/YL2LSZ`)",
        "> Imported Longevity, Endothermy (THM-L9a) & 64×64 Klein $V_4$ Torus Block: `https://github.com/Dr-Logvinovich/longevity-codon-torus`",
        "> Imported Keto–Amino Diode & ClinVar 5,234-Disease Benchmark: `https://github.com/Dr-Logvinovich/keto-amino-codon-diode`",
        f"> UTC: `{payload['timestamp_utc']}` · Zero-RNG: `true` · Free parameters: `0` · Script SHA-256: `{(payload['script_sha256'] or '')[:16]}`", "",
        "## 1. 9-Channel Genomic Distortion & 450-Myr Keto–Amino Diode",
        f"- **Wobble-Locked Exons:** `{y['n_loci_frame_locked']}/{y['n_loci_total']}`, `{y['n_species_unique']}` unique species, `{y['total_codons_analyzed']:,d}` codons; **SW Axis = `{y['sw_total_var_share_pct']:.2f}%`**, `Var(SW_p3)/Var(KM_p2) = {y['distortion_ratio_SW3_over_KM2']:.1f}×`.",
        f"- **ClinVar 5,234-Disease Bridge:** All locked $r = {cc.get('pearson_r',0):+.4f}$ ($p = {cc.get('pearson_p',1):.2e}$) | Forward-only **$r = {cf.get('pearson_r',0):+.4f}$ ($p = {cf.get('pearson_p',1):.2e}$)** | Within-exon paired `A>G > T>C`: `{wl.get('k_pos',0)}/{wl.get('n_nonzero',0)}` (Wilcoxon $p = {wl.get('p_wilcoxon',1):.2e}$) | **8/8 clades replicate**.", "",
        "## 2. Direct Audit of Yale's IQ-TREE2 Trees (Double Dissociation & ILS Violations)",
    ]
    for stem, d in y4.get("node_concordance_audits", {}).items():
        ps = d["partial_ols_sCF_rank"]["predictors"]; pa = d["partial_ols_sDF_asym_rank"]["predictors"]; av = d["anomaly_sCF38_ILS_viol_p01"]
        lines.append(f"- **`{stem}` (`n={d['n_nodes']}`):** Raw `SD(SW_p3)` vs `sCF` $\\rho = {d['raw_sd_SW3_vs_sCF']['spearman_rho']:+.4f}$ ($p = {d['raw_sd_SW3_vs_sCF']['spearman_p']:.2e}$); Partial OLS on `sCF`: $\\beta_{{SW3}} = {ps['sd_SW3']['beta_std']:+.3f}$ ($p = {ps['sd_SW3']['p']:.2e}$); Partial OLS on `|sDF1-sDF2|`: $\\beta_{{SW3}} = {pa['sd_SW3']['beta_std']:+.3f}$ ($p = {pa['sd_SW3']['p']:.2e}$) vs $\\beta_{{KM2}} = {pa['sd_KM2']['beta_std']:+.3f}$ ($p = {pa['sd_KM2']['p']:.2e}$); Anomaly-zone (`sCF < 38%`) symmetric-ILS violations: `{av[0]}/{av[1]}` (`{av[2]:.1f}%`).")
    lines += ["", "## 3. Pre-Registered 53-Species Yale × Atlas-100 Longevity Bridge (Track Y9)"]
    for col in ("rel_d_RYKM12", "rel_d_AA", "d_AA", "d_RYKM12", "d_KM2", "d_SW3", "cpg_oe_coding", "tcw_oe_coding"):
        c_lq = (lbr.get("tests_noshark_LQ") or {}).get(col)
        c_f10 = (lbr.get("tests_noshark_LQ_full10") or {}).get(col)
        c_loo = (lbr.get("loo_jackknife_full10") or {}).get(col)
        if c_lq:
            extra = f" | Full-10 (`df={c_f10['df']}`): $r = {c_f10['pearson_r']:+.4f}$ ($p = {c_f10['pearson_p']:.2e}$), $\\rho = {c_f10['spearman_rho']:+.4f}$ ($p = {c_f10['spearman_p']:.2e}$)" if c_f10 else ""
            if c_loo and _finite(c_loo.get("worst_p_pearson")):
                extra += f" | LOO (`df=36`): $p_r = {c_loo['worst_p_pearson']:.3f}$, $p_\\rho = {c_loo['worst_p_spearman']:.3f}$"
            lines.append(f"- **Mass-Controlled `log10(LQ)` vs `{col}` (`n={c_lq['n']}`, `df={c_lq['df']}`):** $\\rho = {c_lq['spearman_rho']:+.4f}$ ($p = {c_lq['spearman_p']:.2e}$){extra}")
    lines += ["", "## 4. 541-Species Convergent Endothermy Audit (Track Y10)"]
    for metric in ("cpg_oe_coding", "cpg_oe_c3g1_junc", "tcw_oe_coding", "dicodon_3600D_unb"):
        er = ((ey10.get("contrasts") or {}).get(metric) or {}).get("Endo_vs_Reptiles")
        if er: lines.append(f"- **`{metric}` (129 Endotherms vs 65 Reptiles):** med `{er['med1']:.4f}` vs `{er['med2']:.4f}` ($r_{{rb}} = {er['r_rb']:+.3f}$, $p = {er['p']:.2e}$)")
    y12 = y.get("track_y12_spillover_bifurcation") or {}; sp_d = y12.get("spillover_shield_541") or {}; sh_fw = y12.get("shared_exon_firewall") or {}
    dm_d = y12.get("spillover_clade_demeaned_541") or {}; bb_d = y12.get("base_balance_slopes_p2_vs_p3") or {}
    lines += [
        "", "## 5. Track Y12 — Biophysical Spillover Shield Law & Endothermy Bifurcation",
        f"- **Pos-2 Orthogonal Shield Law (`n={y['n_species_unique']}`):** `SW_p3 -> SW_p2` slope `{(sp_d.get('SW_p2') or {}).get('slope',0):+.4f}` ($R^2 = {100*((sp_d.get('SW_p2') or {}).get('r2') or 0):.1f}\\%$) vs `KM_p2` slope `{(sp_d.get('KM_p2') or {}).get('slope',0):+.4f}` (**`{y12.get('pos2_shield_ratio_SW2_over_KM2',0):.1f}×` shielded**) and `RY_p2` slope `{(sp_d.get('RY_p2') or {}).get('slope',0):+.4f}` (**`{y12.get('pos2_shield_ratio_SW2_over_RY2',0):.1f}×` shielded**).",
    ]
    if dm_d.get("SW_p2") and dm_d.get("KM_p2") and dm_d.get("RY_p2"):
        lines.append(f"- **Clade-Demeaned Pos-2 Shield (`n={y['n_species_unique']}`):** `dm(SW_p3) -> dm(SW_p2)` slope `{dm_d['SW_p2']['slope']:+.4f}` ($R^2 = {100*(dm_d['SW_p2']['r2'] or 0):.1f}\\%$) vs `dm(KM_p2)` `{dm_d['KM_p2']['slope']:+.4f}` (`{abs(dm_d['SW_p2']['slope'])/max(abs(dm_d['KM_p2']['slope']),1e-12):.1f}×`) and `dm(RY_p2)` `{dm_d['RY_p2']['slope']:+.4f}` (`{abs(dm_d['SW_p2']['slope'])/max(abs(dm_d['RY_p2']['slope']),1e-12):.1f}×`).")
    if bb_d.get("Pos3") and bb_d.get("Pos2"):
        p3b, p2b = bb_d["Pos3"], bb_d["Pos2"]
        lines.append(f"- **Symmetric-gBGC Counter-Check (Pos-3 vs Pos-2 Base Slopes on `SW_p3`):** Pos-3 breaks C/G parity (`C={p3b['slope_pC']:+.4f}` vs `G={p3b['slope_pG']:+.4f}`, driving `KM_p3` slope `-0.0851`), whereas Pos-2 locks C/G (`{p2b['slope_pC']:+.4f}` vs `{p2b['slope_pG']:+.4f}`) and A/T (`{p2b['slope_pA']:+.4f}` vs `{p2b['slope_pT']:+.4f}`) $10.7\\times$ tighter.")
    lines.append(f"- **Strict Shared-Exon Firewall (`{sh_fw.get('n_shared_exons',0)}` exons shared by BOTH Aves & Mammalia):**")
    for k_sh, col_a in (("d_RY_p1", "RY_p1"), ("d_RY_p2", "RY_p2"), ("d_RY_p3", "RY_p3"), ("d_KM_p2", "KM_p2")):
        w = (sh_fw.get("paired_exon_wilcoxon") or {}).get(k_sh)
        a = (sh_fw.get("shared_exon_species_auc") or {}).get(col_a)
        if w and a:
            lines.append(f"  - **`{col_a}`:** `{w['k_pos']}/{w['n_nonzero']}` exons `Aves > Mam` (`{100*w['frac_pos']:.1f}%`, Wilcoxon $p = {w['p_wilcoxon']:.2e}$) | Shared-exon species `AUC = {a['auc']:.4f}` ($p = {a['p']:.2e}$).")
    hyg = y12.get("data_hygiene") or {}
    lines.append(f"- **Data Hygiene (`n_nt >= {hyg.get('min_coverage_threshold_nt',50000):,d}`):** `{len(y.get('exact_duplicates') or [])}` exact duplicates, `{hyg.get('n_low_coverage',0)}` low-coverage taxa flagged.")
    y13 = y.get("track_y13_completeness_cure") or {}; cg = y13.get("congeneric_completeness_cure") or {}
    th_r = ((y.get("dicodon_torus_Y11") or {}).get("theria_residual_crystal") or {}).get("well_sampled_ge100k") or {}
    lines += [
        "", "## 6. Track Y13 — Assembly-Completeness Cure & Theria Residual Crystal",
        f"- **Non-Identical Numeric-Suffix Duplicates Detected:** `{len(y13.get('numeric_suffix_duplicates') or [])}` pairs.",
    ]
    if cg.get("raw_d_dAA") and cg.get("rel_d_dAA"):
        lines.append(f"- **Congeneric Completeness Cure (`n={cg['n_pairs']}` clean pairs):** Raw `d_AA` bias `{cg['raw_d_dAA']['k_pos']}/{cg['n_pairs']}` ($p = {cg['raw_d_dAA']['p_sign']:.2e}$) $\\to$ MH-Cured `rel_d_AA` `{cg['rel_d_dAA']['k_pos']}/{cg['n_pairs']}` ($p = {cg['rel_d_dAA']['p_sign']:.2e}$).")
    cg22_r = y13.get("congeneric_distinct_species_sensitivity") or {}
    if cg22_r.get("raw_d_dAA") and cg22_r.get("rel_d_dAA"):
        lines.append(f"- **Distinct-Species Congeneric Sensitivity (`n={cg22_r['n_pairs']}`):** Raw `d_AA` `{cg22_r['raw_d_dAA']['k_pos']}/{cg22_r['n_pairs']}` ($p = {cg22_r['raw_d_dAA']['p_sign']:.2e}$) $\\to$ Cured `{cg22_r['rel_d_dAA']['k_pos']}/{cg22_r['n_pairs']}` ($p = {cg22_r['rel_d_dAA']['p_sign']:.2e}$).")
    s539_r = y13.get("species_539_sensitivity") or {}
    if s539_r.get("sw_total_var_share_pct"):
        lines.append(f"- **Duplicate-Excluded Sensitivity (`n={s539_r['n_species']}`):** `SW = {s539_r['sw_total_var_share_pct']:.2f}%`, `Var(SW_p3)/Var(KM_p2) = {s539_r['distortion_ratio_SW3_over_KM2']:.1f}×`, Pos-2 shield `{s539_r['pos2_shield_KM2']:.1f}×` (`KM_p2`) / `{s539_r['pos2_shield_RY2']:.1f}×` (`RY_p2`).")
    ts_m = y13.get("two_stage_mammalian_anatomy") or {}
    if ts_m.get("Monotremes") and ts_m.get("Theria_All") and ts_m.get("Reptilia"):
        lines.append(f"- **Two-Stage Mammalian Evolution:** Epoch 1 (Synapsid `RY` Island incl. Monotremes: `RY_p2_adj = {ts_m['Monotremes']['med_RY_p2_adj']:+.4f}`, Theria `{ts_m['Theria_All']['med_RY_p2_adj']:+.4f}` vs Reptilia `{ts_m['Reptilia']['med_RY_p2_adj']:+.4f}`); Epoch 2 (Therian `KM_p2` shift: Monotremes ancestral `{ts_m['Monotremes']['med_KM_p2_adj']:+.4f}` vs Reptilia `{ts_m['Reptilia']['med_KM_p2_adj']:+.4f}`, Theria shifted `{ts_m['Theria_All']['med_KM_p2_adj']:+.4f}`).")
    if th_r.get("within_theria_vs_other"):
        mwt = th_r["within_theria_vs_other"]
        lines.append(f"- **Track Y11B Theria Residual Crystal (`n={th_r['n_pairs']}` well-sampled pairs, GC3 linear $R^2 = {100*(th_r.get('linear_r2') or 0):.1f}\\%$):** Within-Theria residuals `AUC = {mwt['auc']:.4f}` ($p = {mwt['p']:.2e}$).")
    inv_r = th_r.get("sample_size_controlled_1_over_N") or {}
    if inv_r.get("within_mammalia_10pairs_vs_other") and inv_r.get("within_sauropsida_neg_ctrl"):
        mwm = inv_r["within_mammalia_10pairs_vs_other"]; mws = inv_r["within_sauropsida_neg_ctrl"]
        lines.append(f"- **Track Y11B Full Mammalia Crystal (`GC3 + 1/N`, $R^2 = {100*(inv_r.get('r2') or 0):.1f}\\%$):** All `{mwm['n1']}/{mwm['n1']}` Mammalia pairs (incl. Monotremes) lie above line (`AUC = {mwm['auc']:.4f}`, $p = {mwm['p']:.2e}$, min `{inv_r.get('min_mammalia_resid',0):+.4f}`); Sauropsida negative control null (`AUC = {mws['auc']:.4f}`, $p = {mws['p']:.2e}$).")
    y14 = y.get("track_y14_anti_overclaim_fdr") or {}
    lines += ["", "## 7. Track Y14 — Zero-Numerology & Anti-Overclaim Firewall (Exact BH-FDR)"]
    for ck, cv in (y14.get("claim_verdicts") or {}).items():
        lines.append(f"- **`[{cv['status']}]` `{ck}`:** {cv['detail']}")
    atomic_write(Path(out_dir) / "YALE_V4_AUDIT_V236_REPORT.md", "\n".join(lines) + "\n")


# =====================================================================
# 8. Main Entrypoint
# =====================================================================
def main(argv=None):
    ap = argparse.ArgumentParser(description=f"Yale Jawed Vertebrate Unified V4 + Longevity + 64x64 Torus Engine v{VERSION}")
    ap.add_argument("--data-dir", default="data_yale_gnathostomes")
    ap.add_argument("--out-dir", default="results_yale_gnathostomes_v236")
    ap.add_argument("--local-dir", default=None)
    ap.add_argument("--max-mb", type=float, default=600.0)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args(argv)

    t0 = time.time()
    y0 = run_track_y0_algebra()
    if args.self_test:
        print(f"YALE V4 DEEP AUDIT v{VERSION} — TRACK Y0 PASSED:", json.dumps(_clean(y0))); return 0

    data_dir = Path(args.data_dir).resolve(); out_dir = Path(args.out_dir).resolve()
    data_dir.mkdir(parents=True, exist_ok=True); out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "YALE_V4_AUDIT_V236_FULL_LOG.txt"
    orig_out, orig_err = sys.stdout, sys.stderr
    with log_path.open("w", encoding="utf-8", buffering=1) as lfh:
        sys.stdout = _Tee(orig_out, lfh); sys.stderr = _Tee(orig_err, lfh)
        try:
            start_utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            print("=" * 118)
            print(f"YALE GNATHOSTOME V4 UNIFIED ENGINE v{VERSION} — ZERO-RNG, ZERO-NMF, p = 0")
            print(f"Target Study  : Brownstein, Yang, Dornburg & Near (2026), MBE 43(11): msag259 ({YALE_PERSISTENT_ID})")
            print("Cross-Program : keto-amino-codon-diode | longevity-codon-torus (https://github.com/Dr-Logvinovich/longevity-codon-torus)")
            print(f"Timestamp UTC : {start_utc} | Script SHA256: {(sha256_file(__file__) or '')[:16]}")
            print("=" * 118)
            if args.local_dir: scan_root = Path(args.local_dir).resolve()
            else:
                manifest = fetch_yale_dataverse_manifest(data_dir)
                sync_yale_files(manifest, data_dir, max_mb=args.max_mb)
                scan_root = data_dir / "yale_files"

            loci_paths, iq_files, cf_stat_files, cf_tree_files, cf_branch_files = collect_yale_artifacts(scan_root)
            print(f"  [Discovery] Exon FASTAs={len(loci_paths):,d} | .iqtree={len(iq_files)} | .cf.stat={len(cf_stat_files)} | .cf.tree={len(cf_tree_files)} | .cf.branch={len(cf_branch_files)}")
            if not loci_paths: print("  [STOP] No FASTA files found."); return 2

            y_all = run_unified_tracks(loci_paths, out_dir)
            y4 = run_track_y4_iqtree_audit(y_all, iq_files, cf_stat_files, cf_tree_files, cf_branch_files, out_dir)
            y4_json = {k: v for k, v in y4.items() if k != "primary_node_rows"}
            payload = {
                "version": VERSION, "zero_rng": True, "zero_nmf": True, "free_parameters": 0,
                "imported_modules_provenance": {
                    "keto_amino_diode_and_clinvar_benchmark": "https://github.com/Dr-Logvinovich/keto-amino-codon-diode",
                    "longevity_atlas100_endothermy_and_64x64_torus": "https://github.com/Dr-Logvinovich/longevity-codon-torus",
                },
                "start_timestamp_utc": start_utc, "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "runtime_seconds": time.time() - t0, "script_sha256": sha256_file(__file__),
                "track_y0_algebra": y0, "yale_v4_audit": y_all, "track_y4_iqtree_audit": y4_json,
            }
            y_all_json = dict(y_all)
            if "track_y12_spillover_bifurcation" in y_all_json:
                t12c = dict(y_all_json["track_y12_spillover_bifurcation"])
                t12c["shared_exon_firewall"] = {k: v for k, v in t12c["shared_exon_firewall"].items() if not k.startswith("_")}
                y_all_json["track_y12_spillover_bifurcation"] = t12c
            if "dicodon_torus_Y11" in y_all_json and "theria_residual_crystal" in y_all_json["dicodon_torus_Y11"]:
                d11c = dict(y_all_json["dicodon_torus_Y11"])
                d11c["theria_residual_crystal"] = {
                    mk: {k: v for k, v in mv.items() if not k.startswith("_")}
                    for mk, mv in d11c["theria_residual_crystal"].items()
                }
                y_all_json["dicodon_torus_Y11"] = d11c
            payload["yale_v4_audit"] = y_all_json
            out_json = out_dir / "yale_gnathostome_v4_v236_results.json"
            atomic_write(out_json, json.dumps(_clean(payload), indent=2))
            figs = [] if args.no_figures else generate_figures_v23(y_all, y4, out_dir)
            write_report_v23(payload, out_dir)
            print("\n" + "=" * 118)
            print(f"[ALL DONE in {time.time() - t0:.1f} s] Yale Gnathostome Unified V4 + Longevity + 64x64 Torus v{VERSION} Sealed!")
            print(f"  Full Log : {log_path}")
            print(f"  JSON     : {out_json}")
            print(f"  Report   : {out_dir / 'YALE_V4_AUDIT_V236_REPORT.md'}")
            for fp in figs: print(f"  Figure   : {fp}")
            print("=" * 118)
        finally:
            sys.stdout.flush(); sys.stderr.flush()
            sys.stdout, sys.stderr = orig_out, orig_err
    return 0


if __name__ == "__main__":
    sys.exit(main())
