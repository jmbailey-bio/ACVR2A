"""PAH-axis association scores, sequence-checked ClinVar alleles, and two GEO cohorts."""
import csv
import gzip
import json
import re
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd
from scipy import stats

from primary import CACHE, ROOT, fetch

RETRIEVED = "7 December 2026"
GENES = {
    "BMPR2": "Q13873",
    "ACVRL1": "P37023",
    "ENG": "P17813",
    "SMAD9": "O15198",
    "GDF2": "Q9UK05",
    "SOX17": "Q9H6I2",
    "TBX4": "P57082",
    "KCNK3": "O14649",
    "ACVR2A": "P27037",
    "ACVR2B": "Q13705",
    "INHBA": "P08476",
}
DISEASES = ["MONDO_0015924", "MONDO_0017148"]
PANEL = [
    "ACVR2A", "ACVR2B", "ACVR1", "BMPR2", "BMPR1A", "BMPR1B", "ACVRL1", "ENG",
    "SMAD1", "SMAD5", "SMAD9", "SMAD2", "SMAD3", "SMAD4", "INHBA", "INHBB",
    "GDF2", "GDF11", "ID1", "ID2", "ID3", "NOG", "SOX17", "TBX4", "KCNK3",
    "KDR", "PECAM1", "CDH5", "APLN", "TEK", "TGFBR1", "TGFBR2",
]
AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*",
    "Sec": "U",
}
REVIEW_RANK = {
    "practice guideline": 0,
    "reviewed by expert panel": 1,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, conflicting classifications": 3,
    "criteria provided, single submitter": 4,
    "no assertion criteria provided": 5,
    "no classification provided": 6,
}
EXACT_SIG = {
    "pathogenic",
    "likely pathogenic",
    "pathogenic/likely pathogenic",
}
STAT_COLS = [
    "mean_case", "mean_control", "difference", "ci_low", "ci_high", "test_p", "q_full",
    "rank_p", "rank_q_full", "sensitivity_difference", "sensitivity_p", "sensitivity_q_full", "q_panel",
]
FOCUS = ["ACVR2A", "BMPR2", "SOX17", "SMAD1", "INHBA", "KLF2", "KLF4", "NOS3", "ANGPT2"]
MARKERS = ["KLF4", "NOS3", "KLF2", "ANGPT2"]


def stream_series_header(acc, nn):
    dest = CACHE / "geo" / f"{acc}_series_header.txt"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest.read_text()
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{nn}/{acc}/matrix/{acc}_series_matrix.txt.gz"
    req = urllib.request.Request(url, headers={"User-Agent": "ACVR2A-research/1.0"})
    lines = []
    with urllib.request.urlopen(req, timeout=180) as resp:
        with gzip.GzipFile(fileobj=resp) as dec:
            for raw in dec:
                line = raw.decode("utf-8", errors="replace")
                if line.startswith("!series_matrix_table_begin"):
                    break
                lines.append(line)
    dest.write_text("".join(lines))
    return dest.read_text()


def parse_samples(acc, nn):
    text = stream_series_header(acc, nn)
    buckets = {}
    for line in text.splitlines():
        if not line.startswith("!Sample_"):
            continue
        parts = next(csv.reader([line], delimiter="\t"))
        buckets.setdefault(parts[0], []).append(parts[1:])
    n = len(buckets["!Sample_geo_accession"][0])
    rows = []
    for i in range(n):
        rec = {
            "series": acc,
            "gsm": buckets["!Sample_geo_accession"][0][i].strip('"'),
            "title": buckets["!Sample_title"][0][i].strip('"'),
        }
        for vals in buckets.get("!Sample_characteristics_ch1", []):
            item = vals[i].strip('"')
            if ": " in item:
                key, value = item.split(": ", 1)
                rec[key.strip().lower()] = value.strip()
        descriptions = [vals[i].strip('"') for vals in buckets.get("!Sample_description", [])]
        library = ""
        counts_file = ""
        for item in descriptions:
            if item.lower().startswith("library name:"):
                library = item.split(":", 1)[1].strip()
            elif item.lower().endswith(".tsv") or "genecount" in item.lower() or item.lower().endswith(".txt"):
                counts_file = item
            elif item.upper().startswith("LUN") or item.upper().startswith("NC"):
                rec["matrix_label"] = item
        rec["library"] = library
        rec["counts_file"] = counts_file
        rec["descriptions"] = " | ".join(descriptions)
        rows.append(rec)
    return pd.DataFrame(rows)


def estimate_size_factors(counts):
    """DESeq2 estimateSizeFactorsForMatrix median-of-ratios, without geometric-mean rescaling."""
    with np.errstate(divide="ignore"):
        log_counts = np.log(counts)
    log_geo = log_counts.mean(axis=1)
    finite = np.isfinite(log_geo)
    if not finite.any():
        raise ValueError("Every gene contains a zero; median-of-ratios size factors are undefined")
    factors = np.empty(counts.shape[1], dtype=float)
    for j in range(counts.shape[1]):
        column = counts[:, j]
        ok = finite & (column > 0)
        if not ok.any():
            raise ValueError(f"Sample {j} has no positive counts on genes with a finite geometric mean")
        factors[j] = np.exp(np.median(np.log(column[ok]) - log_geo[ok]))
    return factors


def bh(p):
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok])
    return q


def welch_ci(a, b):
    na, nb = a.shape[1], b.shape[1]
    ma, mb = a.mean(1), b.mean(1)
    va = a.var(1, ddof=1)
    vb = b.var(1, ddof=1)
    std_a = np.sqrt(va)
    std_b = np.sqrt(vb)
    se2 = va / na + vb / nb
    diff = ma - mb
    with np.errstate(divide="ignore", invalid="ignore"):
        df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
        tcrit = stats.t.ppf(0.975, df)
        se = np.sqrt(se2)
        lo = diff - tcrit * se
        hi = diff + tcrit * se
        p = stats.ttest_ind(a, b, axis=1, equal_var=False, alternative="two-sided").pvalue
    p = np.asarray(p, dtype=float)
    # Two constant vectors make ttest_ind return p = 0. That is not a test.
    undefined = ((std_a == 0) & (std_b == 0)) | ~np.isfinite(se)
    p[undefined] = np.nan
    lo[undefined] = np.nan
    hi[undefined] = np.nan
    return diff, lo, hi, p


def paired_ci(diff):
    n = diff.shape[1]
    mean = diff.mean(1)
    if n < 2:
        return mean, np.full(len(mean), np.nan), np.full(len(mean), np.nan), np.full(len(mean), np.nan)
    se = diff.std(1, ddof=1) / np.sqrt(n)
    tcrit = stats.t.ppf(0.975, n - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = stats.ttest_1samp(diff, popmean=0.0, axis=1, alternative="two-sided").pvalue
    lo = mean - tcrit * se
    hi = mean + tcrit * se
    zero = ~np.isfinite(se) | (se == 0)
    p = np.asarray(p, dtype=float)
    p[zero] = np.nan
    lo[zero] = np.nan
    hi[zero] = np.nan
    return mean, lo, hi, p


def rank_p_paired(diff):
    p = np.full(diff.shape[0], np.nan)
    keep = ~np.all(np.isclose(diff, 0.0), axis=1)
    if not keep.any():
        return p
    try:
        p[keep] = np.asarray(
            stats.wilcoxon(diff[keep], axis=1, alternative="two-sided", zero_method="wilcox").pvalue,
            dtype=float,
        )
        return p
    except ValueError:
        for i in np.flatnonzero(keep):
            try:
                p[i] = stats.wilcoxon(diff[i], alternative="two-sided", zero_method="wilcox").pvalue
            except ValueError:
                continue
        return p


def gene_table(frame, genes):
    out = pd.DataFrame({
        "ensembl": frame.index.astype(str),
        "gene": genes.reindex(frame.index).astype(str).values,
    })
    out["panel"] = out.gene.isin(PANEL)
    return out


def contrast_frame(base, difference, lo, hi, p, rank, sens_diff, sens_p, n_a, n_b, mean_a, mean_b):
    out = base.copy()
    out["n_case"] = n_a
    out["n_control"] = n_b
    out["mean_case"] = mean_a
    out["mean_control"] = mean_b
    out["difference"] = difference
    out["ci_low"] = lo
    out["ci_high"] = hi
    out["test_p"] = p
    out["q_full"] = bh(np.asarray(p, dtype=float))
    out["rank_p"] = rank
    out["rank_q_full"] = bh(np.asarray(rank, dtype=float))
    out["sensitivity_difference"] = sens_diff
    out["sensitivity_p"] = sens_p
    out["sensitivity_q_full"] = bh(np.asarray(sens_p, dtype=float))
    panel = out["panel"].to_numpy()
    out["q_panel"] = np.nan
    if panel.any() and np.isfinite(out.loc[panel, "test_p"]).any():
        qq = np.full(panel.sum(), np.nan)
        pp = out.loc[panel, "test_p"].to_numpy()
        ok = np.isfinite(pp)
        if ok.any():
            qq[ok] = stats.false_discovery_control(pp[ok])
        out.loc[panel, "q_panel"] = qq
    return out


def read_counts(path):
    table = pd.read_csv(path, sep="\t", low_memory=False)
    id_col = "GeneID" if "GeneID" in table.columns else "gene_id"
    name_col = "GeneName" if "GeneName" in table.columns else "gene_name"
    meta = {"Chr", "Start", "Stop", "GeneID", "GeneName", "CodingLength", "gene_id", "gene_name",
            "gene_chr", "gene_start", "gene_end", "gene_strand", "gene_length", "gene_biotype",
            "gene_description", "tf_family"}
    sample_cols = [c for c in table.columns if c not in meta]
    names = table.drop_duplicates(id_col).set_index(id_col)[name_col]
    mat = table.groupby(id_col, sort=False)[sample_cols].sum(min_count=1)
    names = names.reindex(mat.index)
    return mat, names


def match_columns(samples, columns):
    def norm(value):
        return re.sub(r"_S\d+$", "", str(value), flags=re.I)

    lookup = {}
    for col in columns:
        lookup.setdefault(norm(col), []).append(col)
        lookup.setdefault(norm(col).lower(), []).append(col)
    matched = {}
    for _, rec in samples.iterrows():
        library = rec["library"]
        key = norm(library) if library else ""
        hit = lookup.get(key) or lookup.get(key.lower())
        if hit:
            matched[rec["gsm"]] = hit[0]
    return matched


def log_matrix(counts, factors):
    scale = counts.to_numpy(dtype=float) / factors
    return np.log2(scale + 1.0)


def title_condition(title):
    text = str(title).lower()
    if "static" in text:
        return "static"
    flow = "HF" if "high flow" in text else "LF" if "low flow" in text else ""
    pressure = "HP" if "high pressure" in text else "LP" if "low pressure" in text else ""
    if flow and pressure:
        return f"{flow}-{pressure}"
    return ""


def clean_donor(value):
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return ""
    text = str(value).strip()
    if text == "" or text.lower() in {"nan", "none"}:
        return ""
    return str(int(float(text)))


def index_map(sub, ordered, column, code):
    hit = sub[sub[column].eq(code)]
    if hit.empty:
        return {}
    if hit["donor"].duplicated().any():
        raise ValueError(f"More than one row for {column}={code}")
    out = {}
    for rec in hit.itertuples(index=False):
        out[rec.donor] = ordered.index(rec.column)
    return out


def paired_block(norm, raw, base, left, right):
    donors = sorted(set(left) & set(right), key=lambda donor: int(donor))
    if len(donors) < 2:
        raise ValueError("Paired contrast needs at least two donors")
    ai = np.array([left[donor] for donor in donors])
    bi = np.array([right[donor] for donor in donors])
    diff = norm[:, ai] - norm[:, bi]
    sens = raw[:, ai] - raw[:, bi]
    difference, lo, hi, p = paired_ci(diff)
    sd, _, _, sp = paired_ci(sens)
    frame = contrast_frame(
        base, difference, lo, hi, p, rank_p_paired(diff), sd, sp,
        len(donors), len(donors), norm[:, ai].mean(1), norm[:, bi].mean(1),
    )
    return frame, diff, sens


def attach_meta(frame, meta):
    meta = dict(meta)
    meta["testable_m"] = int(np.isfinite(frame["test_p"]).sum())
    meta["sensitivity_testable_m"] = int(np.isfinite(frame["sensitivity_p"]).sum())
    meta["n_genes"] = int(len(frame))
    meta["n_q_lt_05"] = int((frame["q_full"] < 0.05).sum())
    finite = frame["q_full"].to_numpy(dtype=float)
    finite = finite[np.isfinite(finite)]
    meta["min_q"] = float(finite.min()) if len(finite) else np.nan
    meta["n_case"] = int(frame["n_case"].iloc[0])
    meta["n_control"] = int(frame["n_control"].iloc[0])
    return frame, meta


def prepare_counts(samples, path, matrix_name):
    mat, names = read_counts(path)
    sub = samples[samples["counts_file"].str.contains(matrix_name, case=False, na=False)].copy()
    if sub.empty:
        raise ValueError(f"No series rows point at {matrix_name}")
    matched = match_columns(sub, list(mat.columns))
    missing = sorted(set(sub["gsm"]) - set(matched))
    if missing:
        raise ValueError(f"{matrix_name} unmatched libraries: {missing[:8]}")
    sub["column"] = sub["gsm"].map(matched)
    ordered = sub["column"].tolist()
    if len(ordered) != len(set(ordered)):
        raise ValueError(f"Duplicate column assignment in {matrix_name}")
    counts = mat[ordered]
    values = counts.to_numpy(dtype=float)
    if np.isnan(values).any():
        raise ValueError(f"Missing values in {matrix_name}")
    integer = np.all(np.isclose(values, np.rint(values))) and np.all(values >= 0)
    if not integer:
        raise ValueError(f"{matrix_name} is not a raw non-negative integer matrix")
    factors = estimate_size_factors(values)
    sub["size_factor"] = factors
    sub["size_factor_geomean"] = float(np.exp(np.mean(np.log(factors))))
    sub["normalization"] = "DESeq2_median_of_ratios_no_geomean_rescale"
    sub["donor"] = sub["title"].map(lambda title: clean_donor(re.search(r"Sample (\d+)", str(title)).group(1)))
    sub["condition_from_title"] = sub["title"].map(title_condition)
    if (sub["condition_from_title"] == "").any():
        raise ValueError(f"Unparsed title in {matrix_name}")
    sub["geo_flow"] = np.where(
        sub["shear"].str.lower().eq("static"),
        "geo_static",
        np.where(
            sub["shear"].str.lower().eq("high") & sub["pressure"].str.lower().eq("low"),
            "geo_highshear_lowpressure",
            np.where(
                sub["shear"].str.lower().eq("low") & sub["pressure"].str.lower().eq("low"),
                "geo_lowshear_lowpressure",
                "geo_other",
            ),
        ),
    )
    return {
        "sub": sub,
        "ordered": ordered,
        "norm": log_matrix(counts, factors),
        "raw": np.log2(values + 1.0),
        "names": names,
        "base": gene_table(counts, names),
        "matrix": matrix_name,
    }


def static_contrast(pack, acc):
    sub = pack["sub"]
    ordered = pack["ordered"]
    static = sub[sub["condition_from_title"].eq("static")].copy()
    static["group"] = np.where(static["disease"].str.contains("Control", case=False), "control", "pah")
    static = static.drop_duplicates("donor")
    pah = static[static.group.eq("pah")]
    ctrl = static[static.group.eq("control")]
    if len(pah) < 2 or len(ctrl) < 2:
        raise ValueError(f"{pack['matrix']} static disease contrast is under-determined")
    ai = [ordered.index(col) for col in pah["column"]]
    bi = [ordered.index(col) for col in ctrl["column"]]
    norm, raw = pack["norm"], pack["raw"]
    difference, lo, hi, p = welch_ci(norm[:, ai], norm[:, bi])
    sd, _, _, sp = welch_ci(raw[:, ai], raw[:, bi])
    rank = stats.mannwhitneyu(norm[:, ai], norm[:, bi], axis=1, alternative="two-sided", method="asymptotic").pvalue
    frame = contrast_frame(
        pack["base"], difference, lo, hi, p, rank, sd, sp,
        len(ai), len(bi), norm[:, ai].mean(1), norm[:, bi].mean(1),
    )
    return attach_meta(frame, {
        "contrast_label": f"{acc} {pack['matrix']} static PAH versus failed-donor control",
        "series": acc,
        "matrix": pack["matrix"],
        "test": "welch",
        "normalization": "median_of_ratios",
        "sensitivity": "log2(count+1) without size factors",
        "primary": 0,
        "round": int(sub["round"].iloc[0]),
    })


def flow_contrasts(pack, acc):
    sub = pack["sub"]
    ordered = pack["ordered"]
    title_maps = {
        code: index_map(sub, ordered, "condition_from_title", code)
        for code in sorted(sub["condition_from_title"].unique())
    }
    geo_maps = {
        code: index_map(sub, ordered, "geo_flow", code)
        for code in sorted(sub["geo_flow"].unique())
        if code != "geo_other"
    }
    round_n = int(sub["round"].iloc[0])
    matrix = pack["matrix"]
    specs = [
        ("HF-LP", "static", f"{acc} {matrix} HF-LP versus static, title-corrected, donor-paired", 1 if round_n == 1 else 0),
        ("LF-LP", "static", f"{acc} {matrix} LF-LP versus static, title-corrected, donor-paired", 1 if round_n == 1 else 0),
        ("HF-LP", "LF-LP", f"{acc} {matrix} HF-LP versus LF-LP, title-corrected, donor-paired", 1 if round_n == 1 else 0),
    ]
    rows = []
    kept = {}
    for case, ctrl, label, primary in specs:
        frame, diff, sens = paired_block(pack["norm"], pack["raw"], pack["base"], title_maps[case], title_maps[ctrl])
        frame, meta = attach_meta(frame, {
            "contrast_label": label,
            "series": acc,
            "matrix": matrix,
            "test": "paired_t",
            "normalization": "median_of_ratios",
            "sensitivity": "log2(count+1) without size factors",
            "primary": primary,
            "round": round_n,
        })
        rows.append((frame, meta))
        kept[(case, ctrl)] = (diff, sens, frame)
    geo_case = geo_maps.get("geo_highshear_lowpressure", {})
    geo_ctrl = geo_maps.get("geo_static", {})
    same_samples = geo_case == title_maps.get("HF-LP", {}) and geo_ctrl == title_maps.get("static", {})
    swap = None
    if geo_case and geo_ctrl and not same_samples:
        frame, _, _ = paired_block(pack["norm"], pack["raw"], pack["base"], geo_case, geo_ctrl)
        frame, meta = attach_meta(frame, {
            "contrast_label": f"{acc} {matrix} GEO-characteristic high shear versus static at low pressure",
            "series": acc,
            "matrix": matrix,
            "test": "paired_t",
            "normalization": "median_of_ratios",
            "sensitivity": "log2(count+1) without size factors",
            "primary": 0,
            "round": round_n,
            "results_file": "geo_acvr2a_label_swap.csv",
        })
        swap = (frame, meta)
    return rows, kept[("HF-LP", "static")], same_samples, swap, title_maps


def marker_table(pack):
    sub = pack["sub"]
    ordered = pack["ordered"]
    norm = pack["norm"]
    left = index_map(sub, ordered, "condition_from_title", "HF-LP")
    right = index_map(sub, ordered, "condition_from_title", "LF-HP")
    donors = sorted(set(left) & set(right), key=lambda donor: int(donor))
    names = pack["names"].to_numpy()
    rows = []
    for gene in MARKERS:
        i = int(np.where(names == gene)[0][0])
        a = np.array([norm[i, left[donor]] for donor in donors])
        b = np.array([norm[i, right[donor]] for donor in donors])
        higher = gene != "ANGPT2"
        n_dir = int((a > b).sum() if higher else (a < b).sum())
        rows.append({
            "round": int(sub["round"].iloc[0]),
            "comparison": "HF-LP versus LF-HP",
            "scale": "median_of_ratios_log2",
            "gene": gene,
            "mean_hf_lp": float(a.mean()),
            "mean_lf_hp": float(b.mean()),
            "n_donors": len(donors),
            "n_concordant": n_dir,
            "expected": "higher in HF-LP" if higher else "lower in HF-LP",
        })
    return pd.DataFrame(rows)


def run_fpkm(acc, samples, path):
    mat, names = read_counts(path)
    samples = samples.copy()

    def as_col(value):
        match = re.fullmatch(r"(LUN|NC)\s*(\d+)", str(value).strip(), flags=re.I)
        if not match:
            return ""
        return f"{match.group(1).upper()}_{int(match.group(2))}"

    columns = set(mat.columns)
    samples["column"] = samples["descriptions"].map(
        lambda text: next((as_col(part.strip()) for part in str(text).split("|") if as_col(part.strip()) in columns), "")
    )
    empty = samples["column"].eq("")
    if empty.any():
        samples.loc[empty, "column"] = samples.loc[empty, "descriptions"].map(as_col)
    if set(samples["column"]) != columns:
        raise ValueError(f"FPKM columns not matched: file={list(mat.columns)} table={samples['column'].tolist()}")
    values = mat[samples["column"].tolist()].to_numpy(dtype=float)
    if np.isnan(values).any() or (values < 0).any():
        raise ValueError("FPKM matrix has missing or negative values")
    if np.all(np.isclose(values, np.rint(values))):
        raise ValueError("GSE272776 file was expected to be normalized FPKM, not integers")
    logv = np.log2(values + 1.0)
    med = np.median(logv, axis=0)
    centered = logv - med
    samples["median_log2_fpkm"] = med
    samples["normalization"] = "author_FPKM"
    samples["size_factor"] = np.nan
    samples["size_factor_geomean"] = np.nan
    samples["donor"] = ""
    samples["condition_from_title"] = ""
    order = samples["column"].tolist()
    pah_idx = [order.index(col) for col in samples.loc[samples.disease.str.lower().eq("pah"), "column"]]
    ctrl_idx = [order.index(col) for col in samples.loc[samples.disease.str.lower().eq("control"), "column"]]
    difference, lo, hi, p = welch_ci(logv[:, pah_idx], logv[:, ctrl_idx])
    sd, _, _, sp = welch_ci(centered[:, pah_idx], centered[:, ctrl_idx])
    rank = stats.mannwhitneyu(logv[:, pah_idx], logv[:, ctrl_idx], axis=1, alternative="two-sided", method="asymptotic").pvalue
    frame = contrast_frame(
        gene_table(mat, names), difference, lo, hi, p, rank, sd, sp,
        len(pah_idx), len(ctrl_idx), logv[:, pah_idx].mean(1), logv[:, ctrl_idx].mean(1),
    )
    frame, meta = attach_meta(frame, {
        "contrast_label": f"{acc} FPKM PAH versus control",
        "series": acc,
        "matrix": "gene_fpkm",
        "test": "welch",
        "normalization": "log2(FPKM+1); size factors not applied",
        "sensitivity": "median-centered log2(FPKM+1)",
        "primary": 0,
        "round": "",
    })
    return samples, frame, meta


def between_round(diff_a, sens_a, diff_b, sens_b, base_a, base_b):
    ens_b = pd.Series(np.arange(len(base_b)), index=base_b["ensembl"])
    keep = base_a["ensembl"].isin(ens_b.index)
    ia = np.flatnonzero(keep.to_numpy())
    ib = ens_b.loc[base_a.loc[keep, "ensembl"]].to_numpy()
    difference, lo, hi, p = welch_ci(diff_a[ia], diff_b[ib])
    sd, _, _, sp = welch_ci(sens_a[ia], sens_b[ib])
    rank = stats.mannwhitneyu(diff_a[ia], diff_b[ib], axis=1, alternative="two-sided", method="asymptotic").pvalue
    base = base_a.loc[keep].reset_index(drop=True)
    frame = contrast_frame(
        base, difference, lo, hi, p, rank, sd, sp,
        diff_a.shape[1], diff_b.shape[1], diff_a[ia].mean(1), diff_b[ib].mean(1),
    )
    return attach_meta(frame, {
        "contrast_label": "GSE303084 Welch test of HF-LP versus static donor differences, round 1 minus round 2",
        "series": "GSE303084",
        "matrix": "GeneCounts1_vs_GeneCounts2",
        "test": "welch",
        "normalization": "donor-paired median-of-ratios differences",
        "sensitivity": "welch on log2(count+1) paired differences",
        "primary": 0,
        "round": "1-2",
        "results_file": "geo_acvr2a_round_compatibility.csv",
    })


def gene_index(frames):
    rows = {}
    for frame in frames:
        for ens, gene, panel in zip(frame["ensembl"], frame["gene"], frame["panel"]):
            key = (str(ens), str(gene))
            panel = bool(panel)
            rec = rows.get(key)
            if rec is None:
                rows[key] = panel
            elif rec != panel:
                raise ValueError(f"Panel clash for {key}: {rec} versus {panel}")
    ordered = sorted(rows)
    mapping = {key: i + 1 for i, key in enumerate(ordered)}
    table = pd.DataFrame({
        "gene_ix": [mapping[key] for key in ordered],
        "ensembl": [key[0] for key in ordered],
        "gene": [key[1] for key in ordered],
        "panel": [int(rows[key]) for key in ordered],
    })
    return mapping, table


def write_results(path, tagged, mapping):
    blocks = []
    for cid, frame in tagged:
        block = frame.loc[:, ["ensembl", "gene", *STAT_COLS]].copy()
        keys = list(zip(block["ensembl"].astype(str), block["gene"].astype(str)))
        block.insert(0, "gene_ix", [mapping[k] for k in keys])
        block.insert(0, "contrast_id", int(cid))
        blocks.append(block.drop(columns=["ensembl", "gene"]))
    out = pd.concat(blocks, ignore_index=True)
    out.to_csv(path, index=False, float_format="%.6g")
    return path.stat().st_size


def write_contrasts(rows):
    table = pd.DataFrame(rows)
    front = [
        "contrast_id", "contrast_label", "results_file", "series", "matrix", "round", "test",
        "normalization", "sensitivity", "testable_m", "sensitivity_testable_m", "n_genes",
        "n_q_lt_05", "min_q", "n_case", "n_control", "primary",
    ]
    table = table[front]
    table.to_csv(ROOT / "geo_acvr2a_contrasts.csv", index=False, float_format="%.6g")


def headline_table(tagged, metas):
    rows = []
    by_id = {meta["contrast_id"]: meta for meta in metas}
    for cid, frame in tagged:
        meta = by_id[cid]
        focus = frame[frame["gene"].isin(FOCUS)]
        for rec in focus.itertuples(index=False):
            rows.append({
                "contrast_id": cid,
                "contrast_label": meta["contrast_label"],
                "gene": rec.gene,
                "difference": rec.difference,
                "ci_low": rec.ci_low,
                "ci_high": rec.ci_high,
                "test_p": rec.test_p,
                "q_full": rec.q_full,
                "q_panel": rec.q_panel,
                "testable_m": meta["testable_m"],
                "n_case": meta["n_case"],
                "n_control": meta["n_control"],
            })
    table = pd.DataFrame(rows)
    table.to_csv(ROOT / "geo_acvr2a_headline.csv", index=False, float_format="%.6g")
    for cid, frame in tagged:
        meta = by_id[cid]
        print(
            f"CONTRAST {cid} m={meta['testable_m']} genes={meta['n_genes']} "
            f"q<0.05={meta['n_q_lt_05']} min_q={meta['min_q']:.6g} {meta['contrast_label']}"
        )
        show = frame[frame["gene"].isin(["ACVR2A", "BMPR2", "SOX17"])]
        for rec in show.itertuples(index=False):
            print(
                f"  {rec.gene:8} {rec.difference:.6g} ({rec.ci_low:.6g} to {rec.ci_high:.6g}) "
                f"p={rec.test_p:.6g} q={rec.q_full:.6g}"
            )


def cohort_summary(sub, label):
    donors = sub.drop_duplicates("donor")
    sex = donors["sex"].value_counts().to_dict()
    disease = donors["disease"].value_counts().to_dict()
    print(label, "donors", len(donors), "sex", sex, "disease", disease)


def genetics():
    release = opentargets_release()
    rows = []
    for gene, accession in GENES.items():
        uni = json.loads(fetch(f"https://rest.uniprot.org/uniprotkb/{accession}.json", f"uniprot/{accession}.json").read_text())
        symbols = [item.get("geneName", {}).get("value") for item in uni.get("genes", [])]
        if gene not in symbols:
            raise ValueError(f"{accession} gene symbols {symbols} do not include {gene}")
        sequence = uni["sequence"]["value"]
        ensembls = []
        for xref in uni["uniProtKBCrossReferences"]:
            if xref["database"] != "Ensembl":
                continue
            for prop in xref["properties"]:
                if prop["key"] == "GeneId":
                    ensembls.append(prop["value"].split(".")[0])
        ensembls = list(dict.fromkeys(ensembls))
        chosen = None
        payload = None
        for ens in ensembls:
            query = (
                "{target(ensemblId:" + json.dumps(ens) + "){id approvedSymbol "
                "associatedDiseases(Bs:" + json.dumps(DISEASES) + ",enableIndirect:false,page:{size:5,index:0})"
                "{rows{disease{id name} score}}}}"
            )
            payload = json.loads(fetch(
                "https://api.platform.opentargets.org/api/v4/graphql",
                f"opentargets/{gene}_direct.json",
                {"query": query},
            ).read_text())
            target = payload["data"]["target"]
            if target and target["approvedSymbol"] == gene:
                chosen = ens
                break
            payload = None
        if chosen is None:
            raise ValueError(f"Open Targets did not resolve {gene} from {ensembls}")
        hits = {row["disease"]["id"]: row for row in payload["data"]["target"]["associatedDiseases"]["rows"]}
        for did in DISEASES:
            hit = hits.get(did)
            rows.append({
                "record": "association",
                "retrieved": RETRIEVED,
                "gene": gene,
                "uniprot": accession,
                "ensembl": chosen,
                "disease_id": did,
                "disease": hit["disease"]["name"] if hit else "",
                "score": hit["score"] if hit else None,
                "sequence_length": len(sequence),
                "ot_release": release,
                "evidence_mode": "direct_only_enableIndirect_false",
            })
        term = (
            f'{gene}[gene] AND ("pulmonary arterial hypertension"[dis] OR "heritable pulmonary arterial hypertension"[dis]) '
            'AND (pathogenic[clinsig] OR "likely pathogenic"[clinsig])'
        )
        ids, n_hits = clinvar_ids(gene, term)
        verified = []
        if ids:
            summary = clinvar_summaries(gene, ids)
            for vid in ids:
                variant = summary[vid]
                title = variant.get("title") or ""
                protein = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)\)", title)
                if not protein:
                    continue
                ref, pos, alt = protein.groups()
                pos = int(pos)
                if ref not in AA3 or alt not in AA3:
                    continue
                if pos < 1 or pos > len(sequence) or sequence[pos - 1] != AA3[ref]:
                    continue
                clin = variant.get("germline_classification") or {}
                desc = str(clin.get("description") or "")
                if desc.strip().lower() not in EXACT_SIG:
                    continue
                rsids = sorted({
                    item["db_id"]
                    for allele in variant.get("variation_set", [])
                    for item in allele.get("variation_xrefs", [])
                    if item.get("db_source") == "dbSNP"
                })
                transcript = re.search(r"(NM_\d+\.\d+)", title)
                coding = re.search(r":(c\.[^ )]+)", title)
                features = []
                for feat in uni["features"]:
                    if feat["type"] not in {"Domain", "Chain", "Signal", "Region", "Motif"}:
                        continue
                    start = feat["location"]["start"].get("value")
                    end = feat["location"]["end"].get("value")
                    if start is None or end is None:
                        continue
                    if start <= pos <= end:
                        features.append(f"{feat['type']} {feat.get('description') or ''} ({start}-{end})".strip())
                traits = sorted({item.get("trait_name") or "" for item in clin.get("trait_set", []) if item.get("trait_name")})
                verified.append({
                    "record": "variant",
                    "retrieved": RETRIEVED,
                    "gene": gene,
                    "uniprot": accession,
                    "ensembl": chosen,
                    "refseq": transcript.group(1) if transcript else "",
                    "hgvs_c": coding.group(1) if coding else "",
                    "hgvs_p": f"p.{ref}{pos}{alt}",
                    "vcv": variant.get("accession_version") or variant.get("accession"),
                    "rsid": "|".join("rs" + item for item in rsids),
                    "uniprot_position": pos,
                    "reference_residue": sequence[pos - 1],
                    "features": " | ".join(features),
                    "classification": desc,
                    "review": clin.get("review_status") or "",
                    "condition": " | ".join(traits),
                    "search_hits": n_hits,
                    "returned_ids": len(ids),
                    "review_rank": REVIEW_RANK.get(clin.get("review_status") or "", 9),
                })
        verified.sort(key=lambda rec: (rec["review_rank"], rec["uniprot_position"], rec["vcv"]))
        for rec in verified:
            rec.pop("review_rank")
            rows.append(rec)
        if not verified:
            rows.append({
                "record": "variant_search",
                "retrieved": RETRIEVED,
                "gene": gene,
                "uniprot": accession,
                "ensembl": chosen,
                "search_hits": n_hits,
                "returned_ids": len(ids),
                "sequence_verified_alleles": 0,
            })
    pd.DataFrame(rows).to_csv(ROOT / "acvr2a_genetic_variants.csv", index=False)


def opentargets_release():
    payload = json.loads(fetch(
        "https://api.platform.opentargets.org/api/v4/graphql",
        "opentargets/meta_release.json",
        {"query": "{meta{dataVersion{year month}}}"},
    ).read_text())
    version = payload["data"]["meta"]["dataVersion"]
    year = int(version["year"])
    month = int(version["month"])
    release = f"{year % 100:02d}.{month:02d}"
    print("Open Targets release", release, "direct-only enableIndirect false")
    return release


def clinvar_ids(gene, term):
    ids = []
    total = None
    start = 0
    while True:
        payload = json.loads(fetch(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
                "db": "clinvar", "term": term, "retmode": "json", "retmax": 500, "retstart": start,
            }),
            f"clinvar/{gene}_search500_{start}.json",
        ).read_text())["esearchresult"]
        errlist = payload.get("errorlist") or {}
        if payload.get("error") or any(errlist.values()):
            raise ValueError(payload)
        if total is None:
            total = int(payload["count"])
        batch = payload.get("idlist") or []
        ids.extend(batch)
        if not batch and start < total:
            raise ValueError(f"ClinVar {gene} search stopped at {start} of {total}")
        start += 500
        if start >= total:
            break
    return list(dict.fromkeys(ids)), total


def clinvar_summaries(gene, ids):
    found = {}
    for start in range(0, len(ids), 200):
        chunk = ids[start:start + 200]
        payload = json.loads(fetch(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({
                "db": "clinvar", "id": ",".join(chunk), "retmode": "json",
            }),
            f"clinvar/{gene}_summary500_{start}.json",
        ).read_text())["result"]
        for vid in chunk:
            if vid not in payload:
                raise ValueError(f"ClinVar summary missing {gene} {vid}")
            found[vid] = payload[vid]
    return found


def archive_openfda():
    dest = ROOT / "openfda_rate_limit_status.json"
    url = 'https://api.fda.gov/drug/event.json?search=patient.drug.openfda.generic_name:"sotatercept"&limit=1'
    when = datetime.now(ZoneInfo("America/New_York"))
    req = urllib.request.Request(url, headers={"User-Agent": "ACVR2A-research/1.0"})
    status = None
    code = None
    retry = None
    message = ""
    try:
        with urllib.request.urlopen(req, timeout=40) as resp:
            status = int(resp.status)
            retry = resp.headers.get("Retry-After")
            body = resp.read().decode("utf-8", "replace")
            try:
                parsed = json.loads(body)
                err = parsed.get("error") if isinstance(parsed, dict) else None
                if isinstance(err, dict):
                    code = err.get("code")
                    message = str(err.get("message") or "")
            except json.JSONDecodeError:
                message = body[:180]
    except urllib.error.HTTPError as exc:
        status = int(exc.code)
        retry = exc.headers.get("Retry-After") if exc.headers else None
        body = exc.read().decode("utf-8", "replace")
        try:
            err = json.loads(body).get("error") or {}
            code = err.get("code")
            message = str(err.get("message") or "")
        except json.JSONDecodeError:
            message = body[:180]
    payload = {
        "retrieved_date": when.strftime("%-d %B %Y"),
        "retrieved_local": when.isoformat(timespec="seconds"),
        "timezone": "America/New_York",
        "url": url,
        "http_status": status,
        "error_code": code,
        "retry_after": retry,
        "message": message[:180],
    }
    dest.write_text(json.dumps(payload, indent=2) + "\n")
    print("openfda", status, code, retry)
    return payload


def geo():
    samples_303 = parse_samples("GSE303084", "GSE303nnn")
    c1 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303084/suppl/GSE303084_GeneCounts1.tsv.gz",
        "geo/GSE303084_GeneCounts1.tsv.gz",
    )
    c2 = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303084/suppl/GSE303084_GeneCounts2.tsv.gz",
        "geo/GSE303084_GeneCounts2.tsv.gz",
    )
    pack1 = prepare_counts(samples_303, c1, "GeneCounts1")
    pack2 = prepare_counts(samples_303, c2, "GeneCounts2")
    cohort_summary(pack1["sub"], "Round 1")
    cohort_summary(pack2["sub"], "Round 2")
    print("size-factor geomean", pack1["sub"]["size_factor_geomean"].iloc[0], pack2["sub"]["size_factor_geomean"].iloc[0])
    markers = marker_table(pack1)
    markers.to_csv(ROOT / "geo_acvr2a_flow_markers.csv", index=False, float_format="%.6g")
    print(markers.to_string(index=False))

    flow1, hf1, match1, swap1, _ = flow_contrasts(pack1, "GSE303084")
    flow2, hf2, match2, swap2, _ = flow_contrasts(pack2, "GSE303084")
    print("Round 1 GEO characteristics match HF-LP titles:", match1)
    print("Round 2 GEO characteristics match HF-LP titles:", match2)
    if match1 or not match2:
        raise ValueError("Expected the shear/pressure swap in round 1 only")
    static1 = static_contrast(pack1, "GSE303084")
    static2 = static_contrast(pack2, "GSE303084")
    welch = between_round(hf1[0], hf1[1], hf2[0], hf2[1], hf1[2], hf2[2])

    samples_272 = parse_samples("GSE272776", "GSE272nnn")
    fpkm = fetch(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272776/suppl/GSE272776_gene_fpkm.txt.gz",
        "geo/GSE272776_gene_fpkm.txt.gz",
    )
    s3, fpkm_frame, fpkm_meta = run_fpkm("GSE272776", samples_272, fpkm)

    main_pairs = flow1 + [static1] + flow2 + [static2]
    fpkm_pair = (fpkm_frame, fpkm_meta)
    extra = []
    if swap1:
        extra.append(swap1)
    if swap2:
        extra.append(swap2)
    extra.append(welch)

    frames = [frame for frame, _meta in main_pairs + [fpkm_pair] + extra]
    mapping, genes = gene_index(frames)
    genes.to_csv(ROOT / "geo_acvr2a_genes.csv", index=False)

    next_id = 1
    main_tagged = []
    metas = []
    for frame, meta in main_pairs:
        meta["contrast_id"] = next_id
        meta["results_file"] = "geo_acvr2a_audit_results.csv"
        main_tagged.append((next_id, frame))
        metas.append(meta)
        next_id += 1
    fpkm_meta["contrast_id"] = next_id
    fpkm_meta["results_file"] = "geo_acvr2a_fpkm_results.csv"
    fpkm_tagged = [(next_id, fpkm_frame)]
    metas.append(fpkm_meta)
    next_id += 1
    swap_tagged = []
    welch_tagged = []
    for frame, meta in extra:
        meta["contrast_id"] = next_id
        meta.setdefault("results_file", "geo_acvr2a_label_swap.csv")
        if "round 1 minus round 2" in meta["contrast_label"]:
            meta["results_file"] = "geo_acvr2a_round_compatibility.csv"
            welch_tagged.append((next_id, frame))
        else:
            swap_tagged.append((next_id, frame))
        metas.append(meta)
        next_id += 1

    size = write_results(ROOT / "geo_acvr2a_audit_results.csv", main_tagged, mapping)
    if size >= 45_000_000:
        raise RuntimeError(f"geo_acvr2a_audit_results.csv is {size} bytes")
    write_results(ROOT / "geo_acvr2a_fpkm_results.csv", fpkm_tagged, mapping)
    if swap_tagged:
        write_results(ROOT / "geo_acvr2a_label_swap.csv", swap_tagged, mapping)
    write_results(ROOT / "geo_acvr2a_round_compatibility.csv", welch_tagged, mapping)
    write_contrasts(metas)
    headline_table(main_tagged + fpkm_tagged + swap_tagged + welch_tagged, metas)
    print("audit_results_bytes", size)

    samples = pd.concat([pack1["sub"], pack2["sub"], s3], ignore_index=True)
    samples["donor"] = samples["donor"].map(clean_donor)
    if "geo_flow" not in samples:
        samples["geo_flow"] = ""
    samples["geo_flow"] = samples["geo_flow"].fillna("")
    samples["condition_from_title"] = samples["condition_from_title"].fillna("")
    front = ["series", "gsm", "title", "condition_from_title", "donor"]
    samples = samples[front + [col for col in samples.columns if col not in front]]
    samples.to_csv(ROOT / "geo_acvr2a_samples.csv", index=False)
    print("samples", len(samples), "donors_look_like", samples.loc[samples.series.eq("GSE303084"), "donor"].head(3).tolist())


if __name__ == "__main__":
    geo()
    genetics()
    archive_openfda()


