# Mutational Signature

Command-line tools for counting mutational contexts, decomposing samples into reference signatures, and generating publication-oriented plots.

The repository now supports a modern `uv` workflow for development while remaining installable with standard `pip`.

## What This Repository Provides

- `count`: derive SBS, DBS, or indel context counts from VCF or MAF input
- `decompose`: fit a sample's counts against a reference signature matrix
- `signature-stability`: estimate bootstrap stability intervals for fitted signature exposures
- `plot-counts`: render SBS or indel context plots
- `plot-components`: render signature exposure panels across samples
- utility commands for similarity checks, context annotation, and signature conversion

Reference signature files are bundled under [`mutational_signature/data`](mutational_signature/data).

## Quickstart

### Recommended: `uv`

```bash
uv sync --extra dev
uv run count --genome example/mini_reference.fa --vcf example/mini_sample.vcf > mini.count
uv run decompose --signatures example/mini_signatures.tsv --counts mini.count > mini.exposures
uv run plot-counts --target mini.png < mini.count
```

### Standard `pip`

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install .
count --genome example/mini_reference.fa --vcf example/mini_sample.vcf > mini.count
decompose --signatures example/mini_signatures.tsv --counts mini.count > mini.exposures
plot-counts --target mini.png < mini.count
```

If you need the optional bootstrap boxplots backed by `plotme`, install the extra:

```bash
uv sync --extra plotme
```

or

```bash
python -m pip install .[plotme]
```

## End-to-End Example

The [`example`](example) directory contains a small self-contained workflow:

- [`mini_reference.fa`](example/mini_reference.fa)
- [`mini_sample.vcf`](example/mini_sample.vcf)
- [`mini_signatures.tsv`](example/mini_signatures.tsv)
- [`README.md`](example/README.md)

That example is also exercised in automated tests.

## Common Workflows

### Count contexts from a VCF

```bash
uv run count --genome genome.fa --vcf sample.vcf.gz > sample.count
```

### Decompose counts against bundled COSMIC signatures

```bash
uv run decompose \
  --signatures mutational_signature/data/signatures_cosmic_v3_sbs.txt \
  --counts sample.count > sample.exposures
```

### Estimate exposure stability intervals

`signature-stability` is the recommended command for uncertainty around fitted
signature exposures. It perturbs the observed catalogue, reruns fitting from the
full supplied signature matrix for every replicate, and reports bootstrap
stability intervals for both exposure proportions and assigned mutation counts.
The default perturbation is Dirichlet-multinomial with `--alpha 0.1`.

```bash
uv run signature-stability \
  --signatures mutational_signature/data/signatures_cosmic_v3_sbs.txt \
  --counts sample.count \
  --sample SAMPLE1 \
  --seed 123 \
  --replicates 1000 \
  --replicates-output sample.signature_stability.replicates.tsv \
  > sample.signature_stability.summary.tsv
```

The interval columns, for example
`bootstrap_percentile_2_5_proportion` and
`bootstrap_percentile_97_5_proportion`, describe bootstrap stability conditional
on the observed catalogue, supplied reference signatures, fitting mode, and
perturbation model. They do not capture all biological or experimental
uncertainty. A narrow interval also does not protect against an incomplete or
inappropriate reference signature set.

Each replicate starts from the full reference matrix rather than the signatures
selected in the point estimate. This is intentional: it captures instability
from signature substitution and selection, not only uncertainty in fixed
point-estimate weights.

Combine per-sample summaries into a cohort-level table with the point exposure,
bootstrap interval, detection frequency, and run metadata:

```bash
uv run combine-signature-stability \
  --files results/*.signature_stability.summary.tsv \
  > cohort.signature_stability.tsv
```

Plot point exposures and bootstrap intervals across samples, one PNG per
signature:

```bash
uv run plot-signature-stability \
  --input cohort.signature_stability.tsv \
  --output-dir results/signature_stability_plots \
  --combined-output results/signature_stability_all.png
```

Bars are ordered by point exposure within each signature. Bar colour indicates
detection frequency: `<50%`, `50-75%`, `75-95%`, `95-99%`, or `>99%`.

### Plot SBS context counts

```bash
uv run plot-counts --target sample.sbs.png < sample.count
```

Use `--type dbs` for COSMIC DBS78 doublet contexts or `--type id` for indel
contexts:

```bash
uv run plot-counts --type dbs --target sample.dbs.png < sample.count
```

### Plot signature exposures across multiple samples

```bash
uv run plot-components --target cohort.exposures.png < combined.exposures.tsv
```

### Count context opportunity in target regions

```bash
uv run count-contexts --genome genome.fa --bed regions.bed > opportunity.tsv
```

### Adjust counts for capture opportunity

```bash
uv run adjust-counts \
  --adjust_from opportunity.wgs.tsv \
  --adjust_to opportunity.panel.tsv < sample.count
```

### Convert downloaded signatures into repository format

```bash
uv run convert-signatures --conversion sbs32 < downloaded_signatures.csv > converted.tsv
```

## Development

```bash
uv sync --extra dev
uv run pytest
uv build
```

The compatibility path for environments that do not use `uv` is:

```bash
python -m pip install -e .[dev]
pytest
python -m build
```

## Project Layout

- [`mutational_signature`](mutational_signature): package source and CLI modules
- [`mutational_signature/data`](mutational_signature/data): bundled signature resources
- [`example`](example): runnable sample data and walkthrough
- [`tests`](tests): smoke tests and small fixtures
- [`docs`](docs): contributor, CLI, and release notes

## Documentation

- [`docs/cli.md`](docs/cli.md)
- [`docs/development.md`](docs/development.md)
- [`docs/releasing.md`](docs/releasing.md)

## Current Scope and Caveats

- The codebase is CLI-first and still contains research-oriented utilities with uneven interface polish.
- Some advanced commands assume domain familiarity or specific upstream file conventions.
- Large bundled reference files should be updated carefully and with provenance notes.

## License

See [`LICENSE.md`](LICENSE.md).

## Koh 2025 89-channel indel signatures

Opt-in counting, annotation, 37 consensus references, experimental-profile comparisons,
fitting and plots are available with `--indel-taxonomy koh2025-89`.
See [the ID89 guide](docs/indel89.md) for normalization, filtering, QC,
commands, interpretation and verification against the authors' R code.

## Single-base indel strand counts (ID83)

With `--indels --transcripts refseq.tsv.gz`, `count` populates `CodingTx`,
`NonCodingTx`, `CodingExon` and `NonCodingExon` for one-base ID83 deletions and
insertions, including `DEL_T_1_0` (the IDB-defining context). `Count` and context
classification are unchanged. Use the same normalized VCF, reference and RefSeq
annotation as the original count run, for example:

```bash
uv run count --genome genome.fa --vcf sample.vcf.gz --indels --just_indels \
  --transcripts refseq.tsv.gz --out sample.indel-strands.counts
```

Deletion annotation uses the deleted base's zero-based position, excluding the
VCF anchor. A/G events are reverse-complemented to the C/T channel orientation
and their strand assignment is flipped. Insertion annotation requires both
reference bases flanking the insertion point to have the same unambiguous
strand. Overlapping annotations on the same strand count once; opposite-strand
overlaps, unannotated positions and insertion boundaries without matching
annotations remain unassigned. Transcript and coding-exon annotations are
handled independently. Indels are left-normalized against the reference before classification and
strand annotation. Equivalent repeat-shifted calls therefore use the same
canonical placement, including when that shifts an event across a gene boundary.

Strand counting is limited to one-base C/T-oriented ID83 contexts. Multi-base
repeat/microhomology channels have no defined C/T orientation and retain zero
strand counts; ID89 transcript counts remain unsupported. A zero strand total
does not establish absence of strand bias. `multi_count` still produces total
counts only. SBS and DBS strands are now determined independently in zero-based transcript
coordinates; DBS annotation requires consistent annotation across both bases.

Existing count tables must be regenerated from mutation-level inputs to obtain
indel strand counts; rerunning a summary or plot on old tables is insufficient.
No indel bias plot is generated by this counting change.

Regression checks, including a synthetic VCF/RefSeq CLI run:

```bash
uv run pytest tests/test_indel_strands.py
```

## Compound variant columns in MAF/TSV input

`count.py` MAF column options accept `column-N` selectors: split the source
column on `-` and select zero-based component N. For a `variant` column holding
`chr1-12345-CT-C`, use `variant-0` for chromosome, `variant-1` for the 1-based
position, `variant-2` for reference and `variant-3` for alternate allele.
Exact column names take precedence: a literal `variant-0` column is read
directly if present. Source column names can themselves contain hyphens.
Missing source columns, absent components and empty selected components raise
an error rather than silently misassigning variants.

```bash
uv run count --genome genome.fa --vcf variants.tsv --vcf_not_zipped \
  --maf_sample SAMPLE --maf_sample_column sample \
  --maf_chrom_column variant-0 --maf_pos_column variant-1 \
  --maf_ref_column variant-2 --maf_alt_column variant-3 \
  --indels --just_indels --transcripts refseq.tsv.gz \
  --out sample.indel-strands.counts
```

This uses the existing MAF/TSV reader: `--maf_sample` selects that input mode
and filters to the named sample. By default the example requires `sample`,
`variant` and `FILTER` columns; use `--maf_filter_column` for a differently named
filter column. For datasets such as GEL exports with no filter column, add
`--maf_no_filter` (alias `--maf-no-filter`). This skips filter-column lookup and
sets the record's filter status to `None` (unset); it does not label records as
`PASS` or apply a quality filter. It cannot be combined with an explicit
`--maf_filter_column`. Without the flag, a missing filter column still raises an
error. Other required columns and invalid component selectors still raise errors.
Omit `--vcf_not_zipped` for gzip input. Positions are 1-based and indels
must be normalized, with anchored VCF-style REF/ALT alleles in the compound
value. A `-` used as an empty-allele marker is ambiguous with this delimiter;
use anchored alleles or separate columns for such records. Separate MAF columns
and VCF input remain supported. ID89 MAF input remains unsupported.

```bash
uv run pytest tests/test_variant_column.py tests/test_indel_strands.py
```

The unused top-level `indel89_channels` import has been removed from `count.py`.
Standard SBS/DBS/ID83 counting does not require ID89 modules; those modules are
loaded only when ID89 counting is explicitly selected.

## Validated ID83/SBS/DBS counting

The legacy counter now validates REF against the supplied reference, trims
common allele sequence and left-normalizes pure insertions/deletions internally.
Repeat classification precedes microhomology, which uses the longest matching
flank rather than their sum. Every emitted indel context must belong to ID83.
Contig-end events are bounds checked. Multi-base substitutions with two changed
bases are counted directly as DBSs, with the same constituent SBS counts as two
split SNVs. SBSs and DBSs use independent strand normalization. Pairing uses
only validated eligible preceding SNVs; multi-output filters have independent
pairing state. Adjacent-SNV DBSs remain unphased candidates. Inputs must be
coordinate sorted within chromosomes; unsorted inputs now raise an error.

`--count-qc sample.qc.json` writes record-level accepted, normalized, filtered,
ignored and rejected counters. Repetitive rejection warnings are capped at ten
per reason per single-output count invocation; the QC counters remain complete.
Multi-allelic records require decomposition; symbolic alleles, reference
mismatches, complex length-changing replacements and substitutions longer than
two changed bases are explicitly rejected with reasons rather than silently
simplified. Missing SBS flanks are counted in QC without discarding a valid DBS.
Duplicate input records and alternate representations supplied together are not
automatically deduplicated. Counts preserve the existing convention that split
SNVs contributing to DBSs also contribute to SBS counts; combined-table
Probability is across the combined event counts, not a class-specific exposure.

This changes historical counts/strand outputs in affected cases. Recount from
mutation-level inputs and regenerate affected fits; do not reuse old results.

```bash
uv run pytest tests/test_count_repairs.py tests/test_indel_strands.py tests/test_variant_column.py
```

### Alternate-contig sorting guard correction

Contig normalization strips only a leading `chr` prefix, normalizes case and
maps MT to M. It preserves underscores and version suffixes: distinct GL/random
contigs must not collapse to a common `RANDOM` key. Contigs excluded by the
existing `SKIP_ALT_CHROM` / `SKIP_M` policies are skipped before coordinate-order
validation and reset DBS pairing state. Single- and multi-output counters record
their skipped-contig totals in QC. Retained contigs remain subject to the sorted
input requirement. This corrects the false `coordinate sorted ... RANDOM` error.
