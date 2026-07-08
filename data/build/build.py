#!/usr/bin/env python3
"""
VariantScope data pipeline.

For a curated set of famous disease genes, this script assembles small static
assets that the front-end consumes entirely client-side:

  1. AlphaFold DB  -> per-protein 3D structure (PDB, gzipped) + canonical
     UniProt sequence + mean pLDDT.
  2. AlphaMissense (via AlphaFold DB `amAnnotationsUrl`) -> per-protein
     missense pathogenicity scores for every possible amino-acid substitution.
  3. ClinVar (NCBI E-utilities) -> clinical classification for missense
     variants, joined to protein position and cross-validated against the
     UniProt wild-type residue.

Every gene is verified live; genes whose structure or scores do not resolve are
dropped and reported. Nothing is fabricated: scores come straight from the
AlphaMissense CSV, labels straight from ClinVar.

Data licences (see NOTICE): AlphaFold structures CC-BY-4.0; AlphaMissense
CC-BY-NC-SA-4.0 (non-commercial); ClinVar public domain.
"""
import csv
import gzip
import io
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
SITE = os.path.abspath(os.path.join(HERE, "..", "..", "site"))
GENES_OUT = os.path.join(SITE, "assets", "genes")
STRUCT_OUT = os.path.join(SITE, "assets", "structures")
os.makedirs(CACHE, exist_ok=True)
os.makedirs(GENES_OUT, exist_ok=True)
os.makedirs(STRUCT_OUT, exist_ok=True)

AA_ORDER = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA_ORDER)}

# three-letter -> one-letter (for parsing ClinVar p. HGVS)
THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V",
}

# Curated candidate set: (gene symbol, UniProt canonical accession).
# All chosen <= ~2700 aa so AlphaFold serves a single-fragment model.
# The pipeline verifies each live and drops any that do not resolve.
CANDIDATES = [
    ("BRCA1", "P38398"), ("TP53", "P04637"), ("CFTR", "P13569"),
    ("LMNA", "P02545"), ("HBB", "P68871"), ("PTEN", "P60484"),
    ("APOE", "P02649"), ("MLH1", "P40692"), ("MSH2", "P43246"),
    ("VHL", "P40337"), ("RB1", "P06400"), ("LDLR", "P01130"),
    ("MECP2", "P51608"), ("PAH", "P00439"), ("GBA1", "P04062"),
    ("HEXA", "P06865"), ("G6PD", "P11413"), ("SOD1", "P00441"),
    ("KRAS", "P01116"), ("HRAS", "P01112"), ("EGFR", "P00533"),
    ("RET", "P07949"), ("FGFR3", "P22607"), ("MYH7", "P12883"),
    ("SCN5A", "Q14524"), ("TTR", "P02766"), ("PMS2", "P54278"),
    ("KCNQ1", "P51787"), ("COL1A1", "P02452"), ("JAK2", "O60674"),
    ("GAA", "P10253"), ("VWF", "P04275"),
]

UA = {"User-Agent": "VariantScope/1.0 (educational; contact AastikRajan on GitHub)"}


def fetch(url, binary=False, tries=4):
    last = None
    for t in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
            return data if binary else data.decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.0 + t)
    raise last


def cached(name, url, binary=False):
    path = os.path.join(CACHE, name)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        mode = "rb" if binary else "r"
        with open(path, mode, encoding=None if binary else "utf-8") as f:
            return f.read()
    data = fetch(url, binary=binary)
    mode = "wb" if binary else "w"
    with open(path, mode, encoding=None if binary else "utf-8") as f:
        f.write(data)
    return data


# ---------------------------------------------------------------- AlphaFold
def alphafold_meta(acc):
    try:
        raw = cached(f"af_{acc}.json", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    except Exception:  # noqa: BLE001
        return None
    try:
        arr = json.loads(raw)
    except Exception:  # noqa: BLE001
        return None
    if not isinstance(arr, list) or not arr:
        return None
    return arr[0]


# ------------------------------------------------------------- AlphaMissense
def build_score_matrix(csv_text, seq):
    """Return (flat_scores int list len L*20, pos_mean int list len L, n_ok).
    Scores are am_pathogenicity * 1000, rounded. WT / missing cells = -1."""
    L = len(seq)
    flat = [-1] * (L * 20)
    reader = csv.reader(io.StringIO(csv_text))
    header = next(reader, None)
    n_ok = 0
    mismatches = 0
    for row in reader:
        if len(row) < 2:
            continue
        var = row[0]
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", var)
        if not m:
            continue
        wt, pos, mut = m.group(1), int(m.group(2)), m.group(3)
        if pos < 1 or pos > L:
            continue
        if seq[pos - 1] != wt:
            mismatches += 1
            continue
        ai = AA_IDX.get(mut)
        if ai is None:
            continue
        try:
            score = int(round(float(row[1]) * 1000))
        except ValueError:
            continue
        flat[(pos - 1) * 20 + ai] = score
        n_ok += 1
    # per-position mean over available substitutions
    pos_mean = []
    for p in range(L):
        vals = [flat[p * 20 + j] for j in range(20) if flat[p * 20 + j] >= 0]
        pos_mean.append(int(round(sum(vals) / len(vals))) if vals else -1)
    return flat, pos_mean, n_ok, mismatches


# ------------------------------------------------------------------ ClinVar
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# germline classification description -> compact code
CLASS_CODE = {
    "benign": 1,
    "likely benign": 2,
    "benign/likely benign": 3,
    "uncertain significance": 4,
    "conflicting classifications of pathogenicity": 5,
    "conflicting interpretations of pathogenicity": 5,
    "likely pathogenic": 6,
    "pathogenic": 7,
    "pathogenic/likely pathogenic": 8,
    "likely pathogenic, low penetrance": 6,
    "pathogenic, low penetrance": 7,
}
REVIEW_STARS = {
    "practice guideline": 4,
    "reviewed by expert panel": 3,
    "criteria provided, multiple submitters, no conflicts": 2,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,
    "criteria provided, conflicting interpretations": 1,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "no classifications from unflagged records": 0,
    "no assertion provided": 0,
}

PCHANGE_RE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})")


def clinvar_missense(gene, seq):
    """Return dict variantKey('R1699Q') -> [code, stars]."""
    L = len(seq)
    term = f"{gene}[gene] AND missense_variant[molecular consequence]"
    url = (f"{EUTILS}/esearch.fcgi?db=clinvar&retmax=20000&retmode=json&term="
           + urllib.parse.quote(term))
    try:
        raw = cached(f"cv_search_{gene}.json", url)
        ids = json.loads(raw)["esearchresult"]["idlist"]
    except Exception as e:  # noqa: BLE001
        print(f"    ClinVar esearch failed: {e}")
        return {}, 0
    out = {}
    seen_ids = 0
    B = 400
    for i in range(0, len(ids), B):
        batch = ids[i:i + B]
        cache_name = f"cv_sum_{gene}_{i}.json"
        path = os.path.join(CACHE, cache_name)
        if os.path.exists(path) and os.path.getsize(path) > 0:
            with open(path, "r", encoding="utf-8") as f:
                raw = f.read()
        else:
            data = urllib.parse.urlencode({
                "db": "clinvar", "retmode": "json", "id": ",".join(batch),
            }).encode()
            req = urllib.request.Request(f"{EUTILS}/esummary.fcgi", data=data, headers=UA)
            ok = False
            for t in range(4):
                try:
                    with urllib.request.urlopen(req, timeout=90) as r:
                        raw = r.read().decode("utf-8", "replace")
                    ok = True
                    break
                except Exception:  # noqa: BLE001
                    time.sleep(1.5 + t)
            if not ok:
                continue
            with open(path, "w", encoding="utf-8") as f:
                f.write(raw)
            time.sleep(0.4)
        try:
            res = json.loads(raw)["result"]
        except Exception:  # noqa: BLE001
            continue
        for uid in res.get("uids", []):
            seen_ids += 1
            rec = res[uid]
            title = rec.get("title", "")
            gc = rec.get("germline_classification", {}) or {}
            desc = (gc.get("description") or "").strip()
            code = CLASS_CODE.get(desc.lower())
            if code is None:
                continue
            stars = REVIEW_STARS.get((gc.get("review_status") or "").strip().lower(), 0)
            m = PCHANGE_RE.search(title)
            if not m:
                continue
            wt3, pos, mut3 = m.group(1), int(m.group(2)), m.group(3)
            wt = THREE_TO_ONE.get(wt3)
            mut = THREE_TO_ONE.get(mut3)
            if not wt or not mut:
                continue
            if pos < 1 or pos > L or seq[pos - 1] != wt:
                continue  # numbering mismatch vs UniProt -> reject
            key = f"{wt}{pos}{mut}"
            prev = out.get(key)
            # keep the record with the higher review confidence
            if prev is None or stars > prev[1]:
                out[key] = [code, stars]
    return out, seen_ids


# --------------------------------------------------------------------- main
def main():
    manifest = []
    kept, dropped = [], []
    for gene, acc in CANDIDATES:
        print(f"[{gene}] {acc}")
        meta = alphafold_meta(acc)
        if not meta:
            print("    DROP: no AlphaFold entry")
            dropped.append((gene, acc, "no AlphaFold"))
            continue
        seq = meta.get("uniprotSequence") or meta.get("sequence")
        if not seq:
            print("    DROP: no sequence")
            dropped.append((gene, acc, "no sequence"))
            continue
        L = len(seq)
        # structure (PDB) -> gzip
        pdb_url = meta.get("pdbUrl")
        try:
            pdb_bytes = cached(f"{acc}.pdb", pdb_url, binary=True)
        except Exception as e:  # noqa: BLE001
            print(f"    DROP: PDB fetch failed {e}")
            dropped.append((gene, acc, "no PDB"))
            continue
        gz_path = os.path.join(STRUCT_OUT, f"{gene}.pdb.gz")
        with gzip.open(gz_path, "wb", compresslevel=9) as f:
            f.write(pdb_bytes)
        # AlphaMissense
        am_url = meta.get("amAnnotationsUrl")
        if not am_url:
            print("    DROP: no AlphaMissense annotations")
            dropped.append((gene, acc, "no AlphaMissense"))
            os.remove(gz_path)
            continue
        try:
            am_csv = cached(f"am_{acc}.csv", am_url)
        except Exception as e:  # noqa: BLE001
            print(f"    DROP: AM fetch failed {e}")
            dropped.append((gene, acc, "AM fetch failed"))
            os.remove(gz_path)
            continue
        flat, pos_mean, n_ok, mism = build_score_matrix(am_csv, seq)
        if n_ok < L:  # expect ~19*L; sanity floor
            print(f"    WARN: only {n_ok} AM cells for L={L} (mism={mism})")
        # ClinVar
        cv, seen = clinvar_missense(gene, seq)
        n_path = sum(1 for v in cv.values() if v[0] in (6, 7, 8))
        n_ben = sum(1 for v in cv.values() if v[0] in (1, 2, 3))
        print(f"    OK  L={L} plddt={meta.get('globalMetricValue')} "
              f"AMcells={n_ok} ClinVar={len(cv)} (P/LP={n_path} B/LB={n_ben} of {seen} seen)")
        gene_obj = {
            "gene": gene,
            "name": meta.get("uniprotDescription", ""),
            "acc": acc,
            "uniprotId": meta.get("uniprotId", ""),
            "length": L,
            "plddt": round(float(meta.get("globalMetricValue", 0)), 1),
            "modelVersion": meta.get("latestVersion"),
            "seq": seq,
            "aaOrder": AA_ORDER,
            "scores": flat,      # len L*20, am_path*1000, -1 = WT/missing
            "posMean": pos_mean,  # len L, mean am_path*1000 per position
            "clinvar": cv,        # key 'R1699Q' -> [code, stars]
        }
        with open(os.path.join(GENES_OUT, f"{gene}.json"), "w", encoding="utf-8") as f:
            json.dump(gene_obj, f, separators=(",", ":"))
        manifest.append({
            "gene": gene, "name": meta.get("uniprotDescription", ""), "acc": acc,
            "length": L, "plddt": round(float(meta.get("globalMetricValue", 0)), 1),
            "nClinvar": len(cv), "nPath": n_path, "nBenign": n_ben,
        })
        kept.append(gene)

    manifest.sort(key=lambda x: x["gene"])
    with open(os.path.join(GENES_OUT, "index.json"), "w", encoding="utf-8") as f:
        json.dump({"genes": manifest, "aaOrder": AA_ORDER}, f, separators=(",", ":"))

    print("\n==== SUMMARY ====")
    print(f"kept {len(kept)}: {', '.join(kept)}")
    for g, a, why in dropped:
        print(f"dropped {g} ({a}): {why}")


if __name__ == "__main__":
    main()
