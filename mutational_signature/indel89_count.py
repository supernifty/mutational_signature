"""Counting integration for the opt-in Koh 2025 taxonomy."""
import collections
import itertools
import math

from . import indel89


def count_variants(genome_fh, variants, outs, chroms=None, filters=None,
                   doublets=False, just_indels=False, transcripts_fn=None,
                   mer=3, weight=None):
  from . import count as legacy
  if transcripts_fn:
    raise ValueError('ID89 transcript counts are unsupported; use a separate SBS run')
  if mer < 1 or mer % 2 != 1:
    raise ValueError('SBS context length must be positive and odd')
  chroms = {} if chroms is None else chroms
  # Reuse the existing streaming chromosome reader and cache. Noncanonical
  # contigs are rejected before any lookup, avoiding its legacy alias rules.
  seen = set(chroms)
  next_chrom = None
  transcripts, exons = legacy.read_transcripts(transcripts_fn) if transcripts_fn else (None, None)
  counts = [collections.defaultdict(float) for _ in outs]
  strands = [collections.defaultdict(float) for _ in outs]
  reference_name = getattr(genome_fh, 'name', None)
  reference_id = {'path': reference_name}
  if isinstance(reference_name, str):
    from pathlib import Path
    stat = Path(reference_name).stat()
    reference_id.update(size_bytes=stat.st_size, mtime_ns=stat.st_mtime_ns)
  qc = [indel89.new_qc(reference_id) for _ in outs]
  filters = filters or [None] * len(outs)
  last = [None] * len(outs)
  for variant in variants:
    chrom = indel89.canonical_contig(variant.CHROM)
    if chrom in indel89.CANONICAL_CONTIGS and chrom not in seen:
      next_chrom = legacy.update_chroms(chrom, chroms, genome_fh, next_chrom)
      seen.add(chrom)
    for i, variant_filter in enumerate(filters):
      qc[i]['input_records'] += 1
      if variant_filter is not None and not variant_filter(variants, variant):
        qc[i]['filtered_records'] += 1
        last[i] = None
        continue
      value = 1 if weight is None else variant.INFO.get(weight)
      if value is None or not isinstance(value, (float, int)) or not math.isfinite(value) or value < 0:
        raise ValueError('mutation weight must be a finite nonnegative number')
      result = indel89.classify_variant(variant, chroms)
      indel89.record_result(qc[i], result, value)
      if result.channel:
        counts[i][result.channel] += value
      # Only actual biallelic SNVs enter the legacy SBS/adjacent-SNV DBS path.
      if (not just_indels and result.reason == 'not_indel' and len(variant.REF) == 1
          and len(variant.ALT) == 1 and len(variant.ALT[0]) == 1
          and chrom in chroms and 1 < variant.POS < len(chroms[chrom])):
        legacy.update_counts(counts[i], variant, last[i], chroms, doublets, False,
                             False, transcripts, exons, strands[i], mer, weight)
        last[i] = variant
      else:
        last[i] = None
  totals = [sum(c.values()) for c in counts]
  for i, out in enumerate(outs):
    if out is None:
      continue
    keys = []
    if not just_indels:
      extension = (mer - 1) // 2
      keys = sorted({''.join(p) + ref + ''.join(s) + '>' + alt
                     for ref in 'CT' for alt in 'ACGT' if ref != alt
                     for p in itertools.product('ACGT', repeat=extension)
                     for s in itertools.product('ACGT', repeat=extension)})
      if doublets:
        keys += sorted(legacy.DOUBLETS)
    keys += list(indel89.CHANNELS)
    out.write('Variation\tCount\tProbability\n')
    for key in keys:
      value = counts[i].get(key, 0)
      out.write(f'{key}\t{value:g}\t{value / totals[i] if totals[i] else 0:.6f}\n')
    assert qc[i]['candidates'] == qc[i]['accepted'] + qc[i]['rejected']
  return dict(chroms=chroms, all_counts=counts, all_totals=totals, all_qc=qc)
