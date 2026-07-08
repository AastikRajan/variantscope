# VariantScope

**A cinematic, static protein-variant explainer.** Search a gene and an amino-acid
change (e.g. `TP53 R175H`) and VariantScope shows, side by side:

1. an **AlphaMissense** damage score for that exact substitution, with a percentile
   against every possible missense change in the protein;
2. the **ClinVar** clinical classification and its review confidence, when a real
   record exists; and
3. the **AlphaFold**-predicted fold in 3D, with the mutated residue highlighted and
   the whole chain colourable by predicted damage or model confidence (pLDDT).

> **Educational only — not a medical device.** Scores are model predictions and
> ClinVar labels are third-party submissions. Nothing here is diagnostic.

**Live:** https://aastikrajan.github.io/variantscope/

---

## What makes the numbers trustworthy

- **No score is invented.** Every damage value comes straight from the AlphaMissense
  per-protein substitution table; every clinical label comes straight from ClinVar.
- **The join is position-verified.** ClinVar reports protein changes against a RefSeq
  transcript, which does not always match UniProt numbering. The pipeline accepts a
  ClinVar variant only when its wild-type residue matches the canonical UniProt
  sequence at that position — otherwise the record is dropped. AlphaMissense and the
  AlphaFold structure share that same UniProt coordinate system, so all three layers
  line up on the same residue index.
- **Coverage is stated, not hidden.** Missense substitutions only; a curated set of
  well-studied genes; ClinVar snapshot dated in `NOTICE`.

## Coverage & limits

- Missense (single amino-acid substitution) variants only. No indels, splice,
  nonsense, or non-coding variants.
- A curated set of famous disease genes, each with a single-fragment AlphaFold model
  (proteins longer than ~2,700 residues, e.g. BRCA2 and APC, are not served as a
  single AlphaFold entry and are excluded).
- ClinVar germline classifications as of the snapshot in `NOTICE`; labels change over
  time — always check ClinVar directly.

## Run locally

```bash
# any static server works; from the repo root:
cd site
python -m http.server 8080
# open http://localhost:8080
```

## Rebuild the data

```bash
python data/build/build.py
```

The pipeline (`data/build/build.py`) fetches, per gene:
- the AlphaFold model + canonical sequence (EBI API),
- the AlphaMissense per-protein substitution CSV, and
- ClinVar missense classifications (NCBI E-utilities),

then writes small static assets into `site/assets/`. Raw downloads are cached under
`data/build/cache/` (git-ignored).

## Data sources & licences

See [`NOTICE`](./NOTICE). In short: AlphaMissense scores **CC BY-NC-SA 4.0**
(non-commercial), AlphaFold structures CC BY 4.0, ClinVar public domain, 3Dmol.js
BSD-3. Because of the AlphaMissense licence, VariantScope is non-commercial.

Code is MIT ([`LICENSE`](./LICENSE)); the licence covers the code only, not the
bundled data.
