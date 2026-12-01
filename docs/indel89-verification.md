# ID89 implementation verification — 2026-11-02

Working checkout: `/Users/georgesonp/src/mutational_signature`, based on
`2a60e95`. Existing signature-stability edits and unrelated untracked files were
preserved. No commit, deployment, pipeline integration or private cohort run was
performed.

## Direct checks

- Full Python suite: **53 passed** in 10.19 seconds, including the existing
  annotation, CLI, plotting and signature-stability tests.
- Archived R/C++ oracle: **3,010 prepared-context cases**, **all 89 channels**,
  zero channel or segmentation-feature mismatches. Includes the published
  Table 8 examples, repeat/length boundaries, spaced deletions, compound events
  and seeded randomized cases. The saved fixtures were regenerated through
  `scripts/verify_indel89.py` with an exact match.
- Reference preparation: **960 normalized variants** on a public 10 kb hg38
  chr1 block. Zero mismatches between Python VCF preparation/classification and
  upstream R preparation/classification. The sequence provider was substituted
  for an in-memory block; coordinate arithmetic and GRanges construction ran
  in the actual upstream preparation function. This did not exercise BSgenome
  package installation or full-chromosome loading.
- Reference data: 37 consensus signatures and 11 experimental profiles imported
  from Supplementary Tables 10 and 4. All 89 labels match; finite nonnegative
  values and column sums within 1e-6 checked. Source weights are preserved.
  Import corrected the source's missing channel-column header and transposed
  matrices. Source and output hashes are recorded in the provenance manifest.
- CLI count → QC → encoded VCF annotation/reparse → fit/reconstruction JSON →
  normalized plot passed. Reannotation and transcript-header handling tested.
  Single/multiple-filter APIs, weighted counts, zero counts, invalid weights,
  taxonomy mismatches and duplicate/invalid reference/count tables checked.
- Synthetic mixture reconstruction recovered the known spectrum within 1e-5.
  Empty spectra produced zero exposures, `no_mutations` and undefined quality.
- Nonempty and empty plots were rendered; layout was visually checked. Panels
  retain all 89 labels, share the same nonnegative y scale and close cleanly.
- Changed/new Python files parsed successfully; `git diff --check` passed.
- Wheel and source distribution built successfully. Final installed-artifact
  smoke checks are recorded in the completion entry below.

R 4.4.1 was used with Rcpp, Biostrings and stringr. Runtime Python verification
used the checkout's Python 3.10 environment. Golden tests require neither R nor
network access. Development files and test/build outputs were kept under
workspace `tmp/codex/` and removed after verification.

## Source behavior resolved during implementation

The paper release is `4e665b0d356c1b886c38392edd9a6a426f5f6f18`, archived at
Zenodo 14906117. Its channel-assignment rules match the previously reviewed
master revision apart from verbose interfaces. R's `$mh` references partially
match `$mh_length` on this preparation path; Python explicitly uses the latter.
The R comparison applies one bounds guard to the C++ terminal iterator to avoid
undefined access on partial units; no ordering or channel rules were changed.

The explicit high-specificity filter follows the source's ≤100 bp boundary
rather than the article's <100 bp wording. PRRDetect does not explicitly apply
the same filter. Complex/MNV interpretation in a mixed VCF is documented in
`indel89.md`; it cannot establish biological event history from VCF alone.

## Remaining limits

- New-mode MAF and transcript-count output are explicitly rejected. Existing
  legacy commands retain those features; ID89 annotation can add transcript
  metadata.
- No PRRDetect, validated individual-MMR-gene classifier, tissue-specific FitMS
  reproduction, full 476-channel output or de novo extraction is included.
- Computational fixture agreement does not establish clinical performance,
  low-count reliability, WES suitability or caller robustness in a real cohort.

## Installed-artifact completion

Wheel installed with `uv pip install --no-deps --target` into a task-specific
workspace directory. Import location was checked to confirm the installed
package was used. Both reference matrices loaded from that target (89 × 37 and
89 × 11). All four installed console entry points passed help checks and the
complete count/QC → annotation → fitting/JSON → plotting workflow passed.

The source distribution contains both golden fixture sets, oracle harnesses and
guide; all new runtime modules, references and attribution/provenance files are
present in wheel and sdist. The extracted source distribution's complete test
suite also passed: **53 passed** in 10.29 seconds. Nothing was published or
installed into the user's normal environment.
