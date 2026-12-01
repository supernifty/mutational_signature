# Koh 2025 89-channel indel signatures

The new taxonomy is opt-in. Existing COSMIC ID83/SBS/DBS commands retain their
default behavior. R is used for development verification only; installed Python
commands do not need R, BSgenome or a network connection.

## Count, fit and plot

Prepare a biallelic, parsimonious, left-aligned VCF against the same assembly as
the reference FASTA. For example, with a locally installed bcftools:

```sh
bcftools norm -f reference.fa -m -any tumour.vcf.gz -Oz -o tumour.norm.vcf.gz
count --genome reference.fa --vcf tumour.norm.vcf.gz \
  --just_indels --indel-taxonomy koh2025-89 \
  --indel-qc tumour.ind89.qc.json > tumour.ind89.tsv
```

Find the installed consensus reference:

```sh
python -c 'from mutational_signature.indel89_fit import reference_path; print(reference_path())'
```

Use that path as SIGNATURES below:

```sh
decompose --signatures SIGNATURES --counts tumour.ind89.tsv \
  --solver nnls --metric euclidean --fit-json tumour.ind89.fit.json \
  > tumour.ind89.exposures.tsv
plot-counts --type ind89 --normalize --dpi 150 \
  --target tumour.ind89.png < tumour.ind89.tsv
```

`--style ind89` is an alias for `--type ind89`. Plotting reads the Count column;
`--normalize` displays fractions of accepted ID89 indels, otherwise counts.
The plot uses six panels with a common y scale. Fits are descriptive and use the
library's fitting engine, not the paper's FitMS/tissue-specific workflow.
`nnls` is deterministic nonnegative least squares; `--metric` selects the error
reported for that solution. Existing `basin` and `grid` solvers remain available,
but their objectives and constraints differ; `grid` defaults to at most three
signatures and only enumerates a coarse set of mixture weights.

The count file contains every channel, including zeros, in canonical R order.
QC records the source revision, named filter, reference path/size/mtime, input
and filtered records, candidate records, accepted records/weights, and mutually
exclusive rejection reasons. Reference metadata identifies the supplied file;
it does not independently certify an assembly. Preserve the reference checksum
and assembly in the surrounding analysis provenance. Multiallelic records are
rejected rather than silently using ALT[0]. Candidates are records; after the
required biallelic preprocessing, each candidate corresponds to one allele.

For multiple VCFs, supply separate `--out` paths and use
`--indel-qc 'sample-{index}.qc.json'` (indices start at 1). `multi_count()` supports
multiple independently filtered outputs. Mixed SBS/DBS/ID89 output uses the
existing combined-count denominator; fit ID89 from an ID-only run. Do not try to
convert an existing ID83 spectrum into ID89: recount the original variants.

## Filtering and variant interpretation

The default `koh2025-highspecific` profile follows the source's optional filter:
exclude 1 bp and repeat-class multibase events with original repeat count ≥10,
exclude REF/ALT equal to AA/TT/CC/GG, and exclude event length >100 bp. Complex
events use the source's reassigned REF length. This deliberately follows the
code's ≤100 bp boundary, while the paper's prose says <100 bp. No repeat count
is clamped into the 8–9 category. PRRDetect's helper does not explicitly apply
this filter, so these spectra are not automatically PRRDetect inputs.

ID89 accepts canonical human autosomes/X/Y and excludes mitochondrial/other
contigs. Invalid alleles, REF mismatches, nonnormalized pure indels, and variants
without sufficient unambiguous flanking sequence are rejected with reasons.
The R preparation's `2 × net event length + 60` context arithmetic is retained,
including its complex-event conventions; see the specification and provenance.

Unequal-length delins with both REF/ALT longer than one base enter Complex,
including unanchored delins. Source-style anchored compound equal-length events
with residual lengths >1 also enter Complex. Ordinary unanchored equal-length
MNVs/DBSs are excluded (`unanchored_or_mnv`); a single residual SNV after an anchor
is excluded as `not_indel`. VCF alone does not establish whether a block
replacement arose through a simultaneous deletion/insertion. This explicit
convention avoids counting ordinary substitutions as indels in mixed inputs;
the R classifier assumes it is given an indel-only dataset. Normalize and retain
the calling/representation policy in analysis provenance.

MAF input and transcript-count output in the new counting mode are explicitly
unsupported; use normalized VCF and a separate legacy SBS transcript-count run.
Legacy MAF/transcript commands remain available.

## Annotation

```sh
annotate-context --genome reference.fa --vcf tumour.norm.vcf.gz \
  --indel-taxonomy koh2025-89 --indel-qc tumour.annotated.qc.json \
  > tumour.annotated.vcf
```

`sig_context_ind89` contains a percent-encoded canonical label because commas
are VCF INFO list delimiters. Decode with
`mutational_signature.indel89.decode_channel()` or `urllib.parse.unquote()`.
`ind89_rejection` records an exclusion reason. Existing legacy annotations are
preserved. Counting and annotation call the same classifier/filter.

## Experimental reference comparisons

The package bundles the 37 consensus references from Supplementary Table 10 and
11 experimental profiles from Table 4 (ten gene edits plus background), with
source values retained and no renormalization. The experimental gene-edit
profiles have undergone the authors' background subtraction. They are distinct
from the raw experimental subclone catalogues and from the cancer consensus set.

```python
from mutational_signature.indel89_fit import read_counts, compare_experimental

with open('tumour.ind89.tsv') as handle:
    counts = read_counts(handle)
similarities = compare_experimental(counts)
```

These are cosine similarities, not probabilities, a clinical diagnosis, or a
validated gene classifier. The panel does not cover all individual MMR genes.
No PRRDetect model or classification is included. Low-count fits are exploratory;
there is no asserted validated minimum burden or signature-positivity threshold.
Zero catalogues produce `no_mutations`, zero exposures and undefined fit quality.
Reference/count taxonomy mismatches, missing/duplicate channels, and invalid
weights fail explicitly rather than losing counts.

## Verification and provenance

`data/koh2025_provenance.json` records sources, checksums, revisions, matrix
transformations and genotype metadata; `data/koh2025_ATTRIBUTION.txt` contains
attribution and terms. Supplementary data are CC BY 4.0. The algorithm is adapted
from the MIT-licensed archived taxonomy release
`4e665b0d356c1b886c38392edd9a6a426f5f6f18` (Zenodo 14906117).

Golden fixtures contain R outputs for all 89 channels: published Table 8 examples,
boundary cases, combined/equal-length events and seeded randomized cases. An
additional public hg38 chr1 block exercises 960 normalized variants through the
upstream preparation coordinate code, with only the twobit sequence provider
replaced by an in-memory reference block. Segmentation/assignment/filtering use
the archived R/C++ source. The C++ oracle has a documented terminal-iterator
bounds guard; comparator/assignment rules are unchanged. Python explicitly uses
`mh_length` where R's `$mh` uses partial-name matching; there is no independent
legacy microhomology value on that preparation path.

To rerun the synthetic R comparison, download/extract the pinned Zenodo release,
then run from the checkout (requires Rcpp, Biostrings and stringr):

```sh
python scripts/verify_indel89.py --source-dir PATH_TO_EXTRACTED_RELEASE \
  --work-dir tmp/codex/indel89-verify
python -m pytest tests/test_indel89.py
```

The separate `verify_indel89_prepare.R` harness exercises the referenced
`auxiliary_functions.R` preparation function with the public block. The golden
fixture records its hash and the block URL. Golden tests run without R or network
access. This verifies computational agreement on those fixtures, not clinical
performance or WES applicability. No private cohort was processed.

## CRC-restricted consensus definitions

`reference_path(crc=True)` returns `koh2025_ind89_crc23.tsv`: 23 unchanged
consensus signatures represented by the paper's 25 CRC-derived profiles.
`koh2025_ind89_crc_mapping.tsv` preserves the many-to-one Table 11 mapping.
These are consensus profiles selected for CRC, not the 25 CRC tissue-specific
profiles or a reproduction of the paper's tissue-specific FitMS workflow.

The CRC subset contains InD1, InD2a, InD4a, InD5, InD6, InD7, InD8, InD9b,
InD10, InD11, InD12, InD14, InD15, InD16a, InD18, InD19, InD20, InD23,
InD24, InD26, InD27, InD28 and InD29. Source weights and all 89 channels are
retained without averaging or renormalization. Regenerate from the paper's
workbook using `scripts/build_crc_indel89_reference.py`; its required output
arguments make every written file explicit. Separate provenance records the
workbook, parent matrix and generated-file hashes.
