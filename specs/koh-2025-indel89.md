# Koh et al. 2025: complete the 89-channel InDel implementation

Status: implemented, 2026-11-02; verification results recorded below.
This document retains the design contract and labels the pre-implementation audit.
Target: `/Users/georgesonp/src/mutational_signature` (singular), package
`mutational_signature`, inspected at commit `2a60e95`. Existing unrelated local
changes must be preserved. Use `specs/` as requested; the older `spec/` directory
contains the signature-stability specification and is not to be moved.

## Objective and scientific scope

Add an opt-in, native Python implementation of the Koh et al. 89-channel taxonomy,
with reference signature fitting and plotting. Preserve existing COSMIC ID83,
SBS and DBS behavior. Recount original variants against their reference FASTA;
ID83 counts cannot recover the sequence information required by this taxonomy.

The paper reports improved separation of experimental repair-defect profiles,
including MMR and polymerase defects. Its PRRDetect classifier predicts four
repair-status classes, not individual MMR genes. This implementation must not
translate an exposure or nearest experimental profile into a clinical MMR-gene
diagnosis. Distinguish COSMIC `ID7` from this paper's `InD7` throughout.

Deliver the taxonomy and descriptive signature fits first. Gene attribution is
an exploratory comparison to experimental profiles; a validated gene classifier
would need a separately specified, independently labelled validation study.
PRRDetect itself is a later, separately approved extension, not a dependency of
the taxonomy. Full 476-channel output and de novo extraction are also deferred.

## Sources and reproducibility

- [Paper](https://www.nature.com/articles/s41588-025-02152-y), also available
  [in PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081297/).
- Paper Supplementary Note and Tables 4, 7, 8, 9–11: experimental profiles,
  full taxonomy, examples, tissue profiles and consensus references/mapping.
  These are required implementation fixtures/data sources; their individual
  workbook cells were not inspected during this specification review.
- [Taxonomy source](https://github.com/Nik-Zainal-Group/indelsig.tools.lib), pinned
  for this review to `d0bdb9b554dd3b63bcfecd75f58486bd54b3142d` on master.
  Relevant files: `R/auxiliary_functions.R`, `R/single_file_scott.R`,
  `src/code.cpp`, `R/microhomology.R`, `R/indel_classification.R`,
  `R/indel_highspecific.R`, `R/gen_indelcatalogue.R` and plotting code.
- [PRRDetect source](https://github.com/Nik-Zainal-Group/PRRDetect), pinned for
  this review to `a20c590ca2ff06594518c9425a2d371497358c6e` on main.
  Relevant files: `data/InDel_Consensus_Sigs.tsv`, `R/PRRDetect.R`,
  `R/generate_catalogs_from_vcf.R`, `R/prediction_computing_and_labelling.R`.
- Paper archives: taxonomy DOI `10.5281/zenodo.14906117`; PRRDetect DOI
  `10.5281/zenodo.14906103`. Compare the archived release to the reviewed GitHub
  revisions before choosing the final compatibility baseline. Do not silently
  treat today's GitHub revision as the paper release.

Record source revision, URLs, retrieval date, SHA256, transformations and licence
in a bundled provenance manifest. The taxonomy DESCRIPTION declares MIT plus
LICENSE; retain attribution for ported code. The inspected PRRDetect DESCRIPTION
does not declare a licence: establish permission/source terms for bundled
reference data, preferably from the paper's supplementary data, before release.

## Existing implementation: directly inspected

| Area | Current state | Required change |
| --- | --- | --- |
| `count.py: INDELS_89` | Exactly 89 unique labels, matching the R vector in its source order; stored as an unordered set | Use a canonical ordered tuple with a derived membership set |
| `get_indel_category` | Legacy ID83; whole-event repeats and bilateral microhomology | Leave intact; implement independent segmentation/classification |
| `update_counts` | Only calls the ID83 classifier; net length difference gates indels | Dispatch by taxonomy; recognize complex replacements separately from SBS/DBS |
| `multi_count` | Only zero-fills ID83 | Emit all 89 rows in canonical order for ID89-only output |
| CLI | `--indels`, `--just_indels`; no taxonomy option | Add explicit selection, propagate through all applicable entry points |
| `annotate_context.py` | Uses legacy indel context | Share new classifier when new taxonomy is requested |
| `count_indels.py` | BED-based repeat counting | Separate tool; do not mistake it for the unfinished taxonomy |
| `decompose.py` | Generic context matrices; permissive paths can ignore unknown contexts | Enforce channel compatibility for the new workflow |
| `plot_counts.py` | Fixed legacy indel layout | Add dedicated 89-channel style |

No functional 89-channel classifier, CLI selection, bundled reference fit path,
or dedicated tests were found in the inspected source/tests. No algorithm was
executed in R and no biological samples were processed during this review.

## Input and normalization contract

1. Accept the existing VCF workflow and reference FASTA. Require parsimonious,
   left-aligned variants on the same assembly; verify REF against FASTA.
   Normalize/split multiallelic input before counting, or reject it explicitly;
   never silently classify only ALT[0] in the new mode. Document the preparation
   command and assembly provenance. No runtime download of genomes is required.
2. Use an explicit adapter from 1-based anchored VCF to the event sequence and
   reference coordinates. Pure insertions/deletions, delins, SNVs and MNVs must
   be distinguished after parsimonious trimming. A true replacement with both
   deleted and inserted sequence belongs to Complex; ordinary SNVs/DBSs do not
   enter Complex. Specify/test equal-length multi-base replacements against
   the R oracle before release, including interaction with `--doublets`.
3. Support MAF through a tested adapter to the same anchored representation,
   including `-` alleles and insertion coordinates. Until verified, reject
   MAF in ID89 mode clearly; do not claim support from existing MAF parsing.
4. Exclude symbolic alleles, breakends, spanning-deletion `*`, invalid sequence,
   unavailable contigs and insufficient required context with explicit reasons.
   Preserve the legacy modes' contig policy. For reference-compatible ID89,
   default to canonical human autosomes/X/Y, excluding mitochondrial and other
   contigs as the R preparation does; document this difference.
5. R preparation uses a flank extent based on `2 × event length + 60`, with the
   insertion's 3′ context starting immediately after the anchor and the
   deletion's after the deleted sequence. Reproduce the precise inclusive
   coordinates, anchor inclusion and complex-event exceptions with tests.
   Never let negative Python indexing wrap around a contig. If context is
   insufficient to decide a channel/filter, reject rather than guess.

## Segmentation and channel assignment

Implement in a focused new module, provisionally `indel89.py`, with pure functions
for segmentation and classification plus a small reference-access adapter.
Return either a canonical channel and diagnostic features, or a rejection
reason. Diagnostics include event type/length, unit, unit length, internal
repeat count, spacer, spacer length, 3′ repeat count, original repeat count,
microhomology measures and oriented flanks.

Port the algorithm, not the existing ID83 repeat counter:

- Enumerate every nonempty prefix of the event sequence as a candidate unit.
  Count complete tandem-unit coverage immediately after it within the event,
  and separately at the start of the 3′ context. Remaining event sequence is
  the spacer.
- Match `compareSegmentations`: prefer greatest 3′ coverage in bases, then
  greatest internal coverage in bases, then shortest spacer, then shortest
  unit. Convert coverage to repeat counts only after selecting the candidate.
  Bounds-check partial units; do not copy unsafe C++ iterator behavior.
- Match `segment_indels`: `internal_coverage = U × (internal_reps + 1)`.
  For insertions, `original_reps = prime3_reps`. For deletions with no spacer,
  `original_reps = internal_reps + 1 + prime3_reps`; otherwise it is
  `prime3_reps`. Here U is unit length. Deletion repeats include the deleted
  copies, whereas insertion repeats count the pre-existing reference tract.
- For 1 bp A/G changes, normalize to T/C and reverse-complement and swap flanks.
  Use the bases outside the entire homopolymer tract, not the immediately
  adjacent repeating base. Follow the separate purine/pyrimidine flank-indexing
  rules in `assign_channels_m5`.
- Port all channel branches: special isolated C insertions, other C insertions,
  T insertion/deletion flank combinations and repeat bins, C deletion flank
  subdivisions, multibase insertion classes, repeat-mediated deletions split by
  unit length, spaced/microhomology deletions, nonrepeat deletions and Complex.
- Preserve exact punctuation and labels, including `Del(2,8):U(1,2):R(2,4)`.
  Channel labels alone are not sufficient to reconstruct the branch predicates.
- Implementation verification resolved the apparent `mh`/`mh_length` split:
  the preparation path has no separate `mh` column. R partially matches `$mh`
  to `$mh_length`. Use `mh_length` explicitly and retain R parity fixtures.

Every eligible event must have exactly one channel. Missing, overlapping,
noncanonical or duplicate assignments are errors, with a retained diagnostic
record; they must not disappear in catalogue aggregation.

## Filtering: explicit source discrepancies

Use a named default profile `koh2025-highspecific` for ID89, recorded in metadata.
It reproduces the source's `indel_highspecific` behavior on normalized anchored
alleles, including:

- Reject 1 bp insertions/deletions with original repeat count ≥10.
- Reject multibase repeat-class insertions/deletions with original count ≥10.
- Reject events whose REF or ALT equals `AA`, `TT`, `CC` or `GG`.
- Accept length ≤100, reject >100, using the source's event-length definition;
  complex records require the source's reassigned REF-length behavior.

Do not cap ≥10-repeat events into the 8–9 bin. Validate boundary behavior at
9/10, length 99/100/101, and complex events. The article describes <100 bp, but
the inspected filter uses ≤100; source compatibility is the proposed default,
with this discrepancy documented. R classifier and catalogue code can lose
unassigned records before the optional filter, and the PRRDetect catalogue helper
does not explicitly call `indel_highspecific`. Thus the default is a declared
library policy, not a claim of exact PRRDetect preprocessing. Compare both
workflows on fixtures; any compatibility override needs its own named profile
and must still account for every rejected event.

## Public interface and outputs

Proposed additions, final spelling to follow existing CLI conventions:

```sh
count --genome reference.fa --vcf tumour.norm.vcf.gz \
  --indels --just_indels --indel-taxonomy koh2025-89 \
  --indel-qc tumour.ind89.qc.json > tumour.ind89.tsv

decompose --signatures path/to/koh2025_ind89_consensus.tsv \
  --counts tumour.ind89.tsv --solver nnls --metric euclidean

plot-counts --style ind89 --target tumour.ind89.png < tumour.ind89.tsv
```

These interfaces are implemented; the NNLS solver was added for reproducible
continuous least-squares fitting. Select
`cosmic83` by default; selecting the new taxonomy without requesting indel
counting must fail clearly. `--just_indels` should enable indel counting in the
new contract, with regression coverage for legacy callers. Thread the selection
through `multi_count`, direct API calls, CLI wrappers and annotation. Add optional
parameters at the end or as keywords so existing positional callers survive.

Keep `Variation`, `Count`, `Probability` TSV columns. ID89-only output contains
exactly 89 rows including zeros, in the R canonical order. Probabilities use the
accepted ID89 total; empty input yields zeros, never NaN. Mixed SBS/DBS/ID output
keeps its existing denominator convention and must not be used as an ID-only
probability spectrum. QC is separate from stdout and records input records,
candidate alleles, accepted count, mutually exclusive rejection counts, filter
profile, reference identity, taxonomy/version and source revision. Establish
`candidates = accepted + rejected`; document record/allele and weighted totals
separately. Optional per-event diagnostics must remain local.

Annotation must use the same classifier/filter and a separate ID89 INFO field,
without overwriting legacy annotations. Commas in channel labels are VCF list
delimiters: define and test a reversible VCF-safe encoding and its header.

## Reference data, fitting and plots

Bundle the 37 consensus InD signatures as a separate matrix with exact channel
alignment; never overwrite COSMIC references. The inspected PRRDetect TSV has
89 channel rows and 37 signature names, but its header omits the channel-column
heading (37 header fields versus 38 data fields). The importer must explicitly
repair that layout and transpose to this library's signature-row format.

Source SHA256: `cdea60088fd598d785a9373989bf1dfc535e6d4095cf06395bd645b78a19fd1a`.
Direct checks: all weights are nonnegative, and signature sums range from
0.9999998535285 to 1.0000000550393. Validate sums within 1e-6, preserve original
values in provenance, and document any normalization. Preserve signature names
or provide a bijective mapping from `RefSig.InD*` to `InD*`; do not invent
consecutive numbers or drop suffixes such as `InD28m`.

Add experimental gene-edit/control profiles from Supplementary Table 4 as a
separate reference set with genotype metadata, including combined edits.
Confirm workbook layout, normalization/background subtraction and licences
before import. Report cosine comparisons as descriptive similarities; do not
fit background-subtracted experimental profiles and cancer consensus references
together by default or assume combined defects are sums of single defects.

For the new fitting workflow, require exact channel-set compatibility, unique
labels, finite/nonnegative data, and no silent loss of nonzero counts. Use the
existing fitting engine with a reproducible documented solver; do not imply it
reproduces FitMS or the paper's tissue-specific fit-and-map workflow. Return
exposures, accepted mutation total, reconstruction/residuals, error and solver
metadata. A zero catalogue is `no_mutations`, with zero exposures and undefined
fit quality, never equal nonzero exposures or a diagnostic label. Low-count fits
remain exploratory; no validated minimum burden/positivity threshold is asserted.

Add `ind89` plot style using all channels in canonical order and the R grouping:
single-base insertions/deletions, multibase insertions/deletions, microhomology
deletions and Complex. Show readable flank/bin labels and distinguish taxonomy
and count/frequency axes. Verify empty and nonempty plots visually. Ensure new
resources ship in wheel and sdist via `pyproject.toml`/`MANIFEST.in`.

## Verification and implementation sequence

1. Freeze the source baseline and resolve archive/current-code differences.
   Import ordered channels, establish redistribution terms and add provenance.
2. Build the independent classifier and synthetic reference/variant fixtures.
   Create a development-only R oracle harness at the pinned revision; Python
   users must not need R or BSgenome installed. Export golden per-event features,
   inclusion/rejection decisions and channels for ordinary pytest execution.
3. Require exact R parity on computable fixtures, including at least one accepted
   event for every channel and every branch boundary, plus randomized cases.
   Compare stages rather than only final aggregate spectra. Use official genome
   fixtures for preparation parity and synthetic sequence contexts for exhaustive
   segmentation tests. A supplied empty/failed R output is not a passing test.
4. Exercise C/T and reverse-complement A/G changes, all nine T flank pairs,
   repeat boundaries 0/1/3/4/5/6/7/8/9/10, motif lengths 1/2/3+, event lengths
   1/2/3/4/5/6/99/100/101, tied segmentations, partial terminal units, internal
   repeats, spacers, both microhomology measures, complex alleles, contig ends,
   Ns, REF mismatch, nonnormalized/multiallelic input and weighted counting.
5. Integrate counting/annotation, then reference fitting and plots. Compare API
   and installed CLI outputs; test ordered 89-row zero filling, QC conservation,
   multiple inputs/filters, zero counts, taxonomy mismatch and VCF round-trip.
6. Synthetic single-reference/mixture fits must reconstruct known spectra within
   solver tolerance; do not require unique exposures for nonidentifiable mixtures.
   Run the existing tests and verify legacy SBS/DBS/ID83 outputs against saved
   fixtures. Build/install artifacts and verify packaged resources/CLI help.
7. Document exact reproducible commands, source discrepancies and measured
   parity/performance. A small public-data comparison is useful after fixture
   parity; no private cohort run, pipeline integration, deployment or database
   replacement is authorized by this specification.

Release acceptance requires all 89 channels covered, zero unexplained parity
mismatches on valid oracle fixtures, reconciled QC totals, reference matrix
validation, safe zero/mismatch fitting, readable plots, legacy regression checks,
and wheel/sdist verification. If R cannot be run, label parity unverified and do
not describe the implementation as reference-equivalent.

## Later PRRDetect and gene-specific research

An optional PRRDetect project would additionally require compatible SBS fits,
the published feature groups, precise burden denominators, pseudocounts,
log transforms, stored training means/scales, coefficients, softmax probabilities
and label/tie rules, all verified numerically against R. The reviewed code uses
`(total_InD + 1) / (total_SNV + 1)`, applies `log2(x + 1)` to the six signature
features, and `log2(ratio)` to the ratio. Replacing these with prose-derived
approximations would change predictions. Its upstream catalogue and total-InDel
denominators also need explicit reconciliation with this spec's default filter.

For gene-specific inference, first establish available experimental reference
coverage (the paper is not a complete clinical reference panel for every MMR
gene), tissue/platform effects, caller/filter effects and sufficient mutation
information. Evaluate with independent gene-labelled tumours, combined defects,
negative controls and uncertainty/rejection rules. WES applicability and clinical
gene classification remain unvalidated until assessed; similarity alone is not
the acceptance criterion for that future work.


## Implementation record — 2026-11-02

- Added native classifier and ordered channel definitions, counting/API dispatch,
  QC, encoded VCF annotations, strict fitting/reconstruction, experimental cosine
  comparisons and six-panel plots. Bundled 37 consensus and 11 experimental
  profiles from the paper's CC-BY supplementary workbook with provenance.
- Archived release baseline is `4e665b0d356c1b886c38392edd9a6a426f5f6f18`;
  channel-assignment code matches reviewed master except verbose interfaces.
  R's partial matching explains `mh` (see above). The oracle guards a C++
  terminal-iterator bound without changing classification rules.
- Delins interpretation is explicit: unequal-length unanchored delins are
  accepted; ordinary unanchored equal-length MNVs are excluded. Anchored
  compound equal-length events with residual lengths >1 enter Complex.
- MAF and ID89 transcript-count output remain explicitly unsupported rather
  than silently adapting coordinate or strand conventions. Legacy paths are
  unchanged. See `docs/indel89.md` for commands and these limits.
- Computational and packaging verification is recorded in
  `docs/indel89-verification.md`. Clinical gene attribution, PRRDetect and WES
  validation remain outside this implementation.
