# VariantScope — build log

## 2026-07-08 — Deployed live

**Shipped:** VariantScope is live at https://aastikrajan.github.io/variantscope/ (HTTP 200, verified).

A prior build had produced the full static site (`site/`) and committed it locally, but
the commit was never pushed and Pages was never enabled — the live URL was 404. This
session closed that gap.

**What was done this session**
- Verified all three data sources are reachable and the join is correct:
  - AlphaFold DB API exposes per-protein AlphaMissense scores at
    `AF-<acc>-F1-aa-substitutions.csv` (avoids the 5 GB full download).
  - Spot-checked scores/labels against ground truth: TP53 R175H (AM 0.986, ClinVar
    Pathogenic 3★), BRCA1 R1699Q (AM 0.734 — matches AlphaMissense 0.7345 — ClinVar
    Pathogenic 3★), PTEN R130Q (AM 1.0, Path 3★), HBB E7V/sickle (AM 0.223 but ClinVar
    Pathogenic — an honest illustration that AM underrates aggregation-driven disease).
- Secret scan clean; confirmed the 142 MB `data/build/cache` is gitignored (74 files tracked).
- Local browser smoke test (3Dmol renders, `DecompressionStream` inflates `.pdb.gz`,
  no console errors), then pushed `main`, enabled Pages `build_type=workflow`, deploy
  run succeeded in 17s.
- Verified live: root + app.js + gene index + structure + 3Dmol all 200; live browser
  test of BRCA1 R1699Q renders score, ClinVar badge, and the 3D fold with the residue lit.

**Coverage / limits (as shipped)**
- 30 curated disease genes, missense substitutions only.
- BRCA2 / APC excluded (>2,700 residues → multi-fragment AlphaFold, not a single model).
- ClinVar germline snapshot July 2026; labels change — always re-check ClinVar.
- Non-commercial only, per AlphaMissense CC BY-NC-SA 4.0.

**Open items / next steps**
- Optional: add a cinematic hero backdrop (Higgsfield) — not needed for function.
- Optional: broaden gene set or add multi-fragment support for long proteins.
- Data is a July 2026 snapshot; re-run `python data/build/build.py` to refresh.
