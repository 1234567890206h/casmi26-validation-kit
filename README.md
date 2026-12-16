# CASMI26 Local Validation Kit (+ leakage warning)

A small kit to run an **unmodified** public notebook from the Kaggle competition
[Enveda CASMI 2026 – Molecule ID From Mass Spectra](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra)
end-to-end on molecules with known answers, and score it with MRR@25 — without spending a submission.

Kaggle dataset: https://www.kaggle.com/datasets/mohammedhasanabdulla/enveda-plan13-valkit

## How it works
1. Add the kit as a notebook input and make the first cell:
   ```python
   exec(open(sorted(__import__('glob').glob('/kaggle/input/**/patch_m2.py', recursive=True))[0]).read())
   ```
2. The kit:
   - builds a fake `test.parquet` from the 250 `enveda-np-examples` molecules, plus a matching `sample_submission.csv` and `truth.csv`;
   - (mask 2) removes those molecules from `train.parquet`;
   - redirects every read of the competition files (pyarrow, pandas, polars, `open`) to the replacements, also inside subprocesses (via `sitecustomize`);
   - sets `KAGGLE_IS_COMPETITION_RERUN=1` so the pipeline runs its full test path.
3. Run `score.py` on the produced `submission.csv` (needs RDKit): prints MRR@25, top-1, top-5, top-25 by InChIKey-14.

`patch_m0.py` = same without masking train.

## Warning: leakage
On the 0.514 public pipeline this kit gave **MRR@25 = 0.887** (207/250 top-1), far above the ~0.51 public LB.
The example molecules are still present in the external spectral libraries and priors the pipelines use
(GNPS/MassBank, PubChem popularity, candidate tables), so masking `train.parquet` is not enough.
Use the kit for crash tests and relative A/B checks only; for honest validation also remove the validation molecules from every external library.

## Final result (16 Dec 2026)

- Preliminary private LB: **2374th, private MRR 0.366** (public 0.514).
- Across our 16 non-baseline submissions the public range was +0.052 but the private range only +0.016 (private ≈ 0.27 × public).
- Lesson confirmed: the kit's 0.887 local score was inflated by leakage; use it for crash tests and coarse A/B only.
- Full solution writeup: [Public LB was a 4x magnifying glass: 17 submissions, public vs private](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/writeups/public-lb-was-a-4x-magnifying-glass-17-submission)

## Related discussions
- [Your CV is lying to you: MRR 0.887 locally vs 0.514 on the LB](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/765703)
- [Lost 26 hours to "Committing…" and "Queued": 4 fixes](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/766361)
- [Your top-2 public scores may be the same bet twice](https://www.kaggle.com/competitions/enveda-CASMI26-molecule-id-mass-spectra/discussion/767602)
- Full experiment log: [CASMI26 log: what moved the LB and what did not](https://www.kaggle.com/code/mohammedhasanabdulla/casmi26-log-what-moved-the-lb-and-what-did-not)

_Last updated: 13 Dec 2026. Final private result will be added after the competition ends._

## Files
- `patch_common.py` – the kit
- `patch_m2.py`, `patch_m0.py` – one-line entry points
- `score.py` – scorer

License: Apache 2.0
