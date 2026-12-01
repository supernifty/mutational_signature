#!/usr/bin/env python
'''
  count variants for the purpose of calculating mutational signatures

  notes:
  * for indels, variants must be left normalized
'''

import argparse
import csv
import collections
import gzip
import itertools
import json
import logging
import math
import sys

import cyvcf2
import intervaltree
import scipy.stats

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
COMP_TX = {'+': '-', '-': '+', None: None}
INDEL_COMP = {'A': 'T', 'C': 'C', 'G': 'C', 'T': 'T'} # normalize to C or T

EXCLUDE_UTR=True # transcription bias
SKIP_ALT_CHROM=True
SKIP_M=True
SKIP_M=False

def normalize_sbs(v, strand_tx, strand_exon):
  '''
    input GAT>G => ATC>C
  '''
  mid = int((len(v) - 3) / 2)
  if v[mid] in ('C', 'T'):
    return v, strand_tx, strand_exon # ok
  else:
    #return ''.join([COMP[v[2]], COMP[v[1]], COMP[v[0]], '>', COMP[v[-1]]]), COMP_TX[strand_tx], COMP_TX[strand_exon]
    return ''.join([''.join([COMP[x] for x in v[:-2]][::-1]), '>', COMP[v[-1]]]), COMP_TX[strand_tx], COMP_TX[strand_exon]

DOUBLETS = set(['AC>CA', 'AC>CG', 'AC>CT', 'AC>GA', 'AC>GG', 'AC>GT', 'AC>TA', 'AC>TG', 'AC>TT', 'AT>CA', 'AT>CC', 'AT>CG', 'AT>GA', 'AT>GC', 'AT>TA', 'CC>AA', 'CC>AG', 'CC>AT', 'CC>GA', 'CC>GG', 'CC>GT', 'CC>TA', 'CC>TG', 'CC>TT', 'CG>AT', 'CG>GC', 'CG>GT', 'CG>TA', 'CG>TC', 'CG>TT', 'CT>AA', 'CT>AC', 'CT>AG', 'CT>GA', 'CT>GC', 'CT>GG', 'CT>TA', 'CT>TC', 'CT>TG', 'GC>AA', 'GC>AG', 'GC>AT', 'GC>CA', 'GC>CG', 'GC>TA', 'TA>AT', 'TA>CG', 'TA>CT', 'TA>GC', 'TA>GG', 'TA>GT', 'TC>AA', 'TC>AG', 'TC>AT', 'TC>CA', 'TC>CG', 'TC>CT', 'TC>GA', 'TC>GG', 'TC>GT', 'TG>AA', 'TG>AC', 'TG>AT', 'TG>CA', 'TG>CC', 'TG>CT', 'TG>GA', 'TG>GC', 'TG>GT', 'TT>AA', 'TT>AC', 'TT>AG', 'TT>CA', 'TT>CC', 'TT>CG', 'TT>GA', 'TT>GC', 'TT>GG'])

INDELS_83 = set(['DEL_C_1_0', 'DEL_C_1_1', 'DEL_C_1_2', 'DEL_C_1_3', 'DEL_C_1_4', 'DEL_C_1_5+', 'DEL_MH_2_1', 'DEL_MH_3_1', 'DEL_MH_3_2', 'DEL_MH_4_1', 'DEL_MH_4_2', 'DEL_MH_4_3', 'DEL_MH_5+_1', 'DEL_MH_5+_2', 'DEL_MH_5+_3', 'DEL_MH_5+_4', 'DEL_MH_5+_5+', 'DEL_T_1_0', 'DEL_T_1_1', 'DEL_T_1_2', 'DEL_T_1_3', 'DEL_T_1_4', 'DEL_T_1_5+', 'DEL_repeats_2_0', 'DEL_repeats_2_1', 'DEL_repeats_2_2', 'DEL_repeats_2_3', 'DEL_repeats_2_4', 'DEL_repeats_2_5+', 'DEL_repeats_3_0', 'DEL_repeats_3_1', 'DEL_repeats_3_2', 'DEL_repeats_3_3', 'DEL_repeats_3_4', 'DEL_repeats_3_5+', 'DEL_repeats_4_0', 'DEL_repeats_4_1', 'DEL_repeats_4_2', 'DEL_repeats_4_3', 'DEL_repeats_4_4', 'DEL_repeats_4_5+', 'DEL_repeats_5+_0', 'DEL_repeats_5+_1', 'DEL_repeats_5+_2', 'DEL_repeats_5+_3', 'DEL_repeats_5+_4', 'DEL_repeats_5+_5+', 'INS_C_1_0', 'INS_C_1_1', 'INS_C_1_2', 'INS_C_1_3', 'INS_C_1_4', 'INS_C_1_5+', 'INS_T_1_0', 'INS_T_1_1', 'INS_T_1_2', 'INS_T_1_3', 'INS_T_1_4', 'INS_T_1_5+', 'INS_repeats_2_0', 'INS_repeats_2_1', 'INS_repeats_2_2', 'INS_repeats_2_3', 'INS_repeats_2_4', 'INS_repeats_2_5+', 'INS_repeats_3_0', 'INS_repeats_3_1', 'INS_repeats_3_2', 'INS_repeats_3_3', 'INS_repeats_3_4', 'INS_repeats_3_5+', 'INS_repeats_4_0', 'INS_repeats_4_1', 'INS_repeats_4_2', 'INS_repeats_4_3', 'INS_repeats_4_4', 'INS_repeats_4_5+', 'INS_repeats_5+_0', 'INS_repeats_5+_1', 'INS_repeats_5+_2', 'INS_repeats_5+_3', 'INS_repeats_5+_4', 'INS_repeats_5+_5+'])

def normalize_doublet(v, strand_tx, strand_exon):
  if (len(v) != 5 or v[2] != '>' or set(v[:2] + v[3:]) - set('ACGT')
      or v[0] == v[3] or v[1] == v[4]):
    raise ValueError('not a double-base substitution: ' + v)
  if v in DOUBLETS:
    return v, strand_tx, strand_exon
  reverse = '{}{}>{}{}'.format(COMP[v[1]], COMP[v[0]], COMP[v[4]], COMP[v[3]])
  if reverse not in DOUBLETS:
    raise ValueError('DBS has no canonical channel: ' + v)
  return reverse, COMP_TX[strand_tx], COMP_TX[strand_exon]

def update_chroms(required, chroms, genome, next_chrom):
  '''
    pull the entire chromosome into memory
  '''
  seq = []
  for linenum, line in enumerate(genome):
    line = line.strip('\n')
    if line.startswith('>'):
      if next_chrom is None: # first line of file
        next_chrom = no_chr(line[1:].split(' ')[0])
        logging.debug('reading chrom %s from genome...', next_chrom)
      else:
        # remove previous chromosomes
        chroms[next_chrom] = ''.join(seq)
        seq = []
        logging.debug('reading chrom %s from genome. size is %i: done', next_chrom, len(chroms[next_chrom]))
        if required == next_chrom:
          next_chrom = no_chr(line[1:].split(' ')[0])
          logging.debug('required chrom %s found', next_chrom)
          return next_chrom
        else:
          next_chrom = no_chr(line[1:].split(' ')[0])
          logging.debug('reading chrom %s from genome...', next_chrom)
    else:
      seq.append(line)
    if linenum % 1000000 == 0:
      logging.debug('processed %i lines of genome...', linenum)

  # end of file
  chroms[next_chrom] = ''.join(seq)
  logging.info('reading chrom %s from genome. size is %i: done', next_chrom, len(chroms[next_chrom]))
  return None

def no_chr(chrom):
  # Strip only the chromosome prefix. Underscores and version suffixes are
  # part of a contig's identity, not separators that may be discarded.
  chrom = chrom[3:] if chrom[:3].lower() == 'chr' else chrom
  chrom = chrom.upper()
  return 'M' if chrom == 'MT' else chrom

NormalizedVariant = collections.namedtuple('NormalizedVariant', 'CHROM POS REF ALT INFO')


class VariantError(ValueError):
  def __init__(self, reason):
    self.reason = reason
    super().__init__(reason)


def normalize_variant(variant, chroms):
  """Validate against the reference and left-normalize a biallelic event.

  Empty alleles (MAF) are accepted; VCF alleles are trimmed to the changed
  sequence first. Complex replacements and >2-base substitutions are rejected
  explicitly because they have no channel in the supported SBS/DBS/ID83 set.
  """
  chrom = no_chr(variant.CHROM)
  if chrom not in chroms:
    raise VariantError('missing_chromosome')
  if len(variant.ALT) != 1:
    raise VariantError('multiallelic_split_required')
  ref = '' if variant.REF == '-' else variant.REF.upper()
  alt = '' if variant.ALT[0] == '-' else variant.ALT[0].upper()
  if set(ref + alt) - set('ACGT'):
    raise VariantError('unsupported_allele')
  sequence = chroms[chrom]
  start = variant.POS - 1
  if start < 0 or start + len(ref) > len(sequence):
    raise VariantError('out_of_bounds')
  if sequence[start:start + len(ref)].upper() != ref:
    raise VariantError('reference_mismatch')
  if ref == alt:
    raise VariantError('no_change')
  while ref and alt and ref[-1] == alt[-1]:
    ref, alt = ref[:-1], alt[:-1]
  while ref and alt and ref[0] == alt[0]:
    ref, alt, start = ref[1:], alt[1:], start + 1
  if ref and alt:
    if len(ref) != len(alt):
      raise VariantError('complex_replacement')
    if len(ref) > 2 or any(a == b for a, b in zip(ref, alt)):
      raise VariantError('unsupported_mnv')
    return NormalizedVariant(chrom, start + 1, ref, [alt], variant.INFO)
  change = ref or alt
  while start > 0 and sequence[start - 1].upper() == change[-1]:
    change = sequence[start - 1].upper() + change[:-1]
    start -= 1
  ref, alt = (change, '') if ref else ('', change)
  # Use a left anchor where available; at the start of a contig use empty alleles.
  if start:
    anchor = sequence[start - 1].upper()
    ref, alt, position = anchor + ref, anchor + alt, start
  else:
    position = 1
  return NormalizedVariant(chrom, position, ref, [alt], variant.INFO)


def get_indel_category(variant, chroms):
  variant = normalize_variant(variant, chroms)
  ref, alt = variant.REF, variant.ALT[0]
  if len(ref) == len(alt):
    raise VariantError('not_an_indel')
  deletion = len(ref) > len(alt)
  change = ref[len(alt):] if deletion else alt[len(ref):]
  size = len(change)
  start = variant.POS - 1 + min(len(ref), len(alt))
  sequence = chroms[no_chr(variant.CHROM)]
  right = start + (size if deletion else 0)
  repeats = 0
  while sequence[right:right + size].upper() == change:
    repeats += 1
    right += size
  mh = 0
  if deletion and size > 1 and repeats == 0:
    # ID83 uses the longest flank match, never a sum; a full copy is a repeat.
    for length in range(1, size):
      downstream = sequence[start + size:start + size + length].upper()
      upstream = sequence[max(0, start - length):start].upper()
      if downstream == change[:length] or upstream == change[-length:]:
        mh = length
  units = mh or repeats
  category = dict(category='DEL' if deletion else 'INS',
                  content=INDEL_COMP[change] if size == 1 else ('MH' if mh else 'repeats'),
                  length='5+' if size >= 5 else size,
                  repeats='5+' if units >= 5 else units)
  key = '{category}_{content}_{length}_{repeats}'.format(**category)
  if key not in INDELS_83:
    raise VariantError('invalid_id83_channel')
  return category


def region_strand(regions, chrom, positions):
  if regions is None or chrom not in regions:
    return None
  assignments = []
  for position in positions:
    hits = {interval.data for interval in regions[chrom][position]}
    if len(hits) != 1 or not hits <= {'+', '-'}:
      return None
    assignments.append(next(iter(hits)))
  return assignments[0] if len(set(assignments)) == 1 else None


def single_base_indel_strand(variant, alt, regions):
  '''Return the strand of a 1-bp indel in its canonical C/T orientation.

  RefSeq intervals are zero-based, half-open. Deletions use the deleted
  base, not the VCF anchor; insertions require both flanks of the junction
  to have an unambiguous, matching strand. Opposite-strand overlaps and
  unannotated sites are unassigned. Longer ID83 channels have no C/T
  orientation and are deliberately not assigned a strand here.
  '''
  if regions is None or no_chr(variant.CHROM) not in regions:
    return None
  ref = variant.REF
  if len(ref) == len(alt) + 1 and ref.startswith(alt):
    sequence = ref[len(alt):].upper()
    positions = [variant.POS - 1 + len(alt)]
  elif len(alt) == len(ref) + 1 and alt.startswith(ref):
    sequence = alt[len(ref):].upper()
    junction = variant.POS - 1 + len(ref)
    positions = [junction - 1, junction]
  else:
    return None
  if sequence not in COMP:
    return None
  tree = regions[no_chr(variant.CHROM)]
  strands = []
  for position in positions:
    hits = {interval.data for interval in tree[position]}
    if len(hits) != 1 or not hits <= {'+', '-'}:
      return None
    strands.append(next(iter(hits)))
  if len(set(strands)) != 1:
    return None
  strand = strands[0]
  return COMP_TX[strand] if sequence in ('A', 'G') else strand


def update_counts(counts, variant, last_variant, chroms, doublets, indels, just_indels, transcripts=None, exons=None, tx_counts=None, mer=3, weight=None, indel_taxonomy="cosmic83", indel_qc=None, event_qc=None):
  if indel_taxonomy == 'koh2025-89':
    from mutational_signature import indel89
    if not (indels or just_indels):
      raise ValueError('ID89 requires indels or just_indels')
    result = indel89.classify_variant(variant, chroms)
    value = 1 if weight is None else variant.INFO.get(weight)
    if value is None or not isinstance(value, (int, float)):
      raise ValueError('mutation weight must be a finite nonnegative number')
    qc = indel_qc if indel_qc is not None else indel89.new_qc()
    indel89.record_result(qc, result, value)
    if result.channel:
      counts[result.channel] += value
    if result.reason == 'not_indel' and not just_indels and len(variant.REF) == 1 and len(variant.ALT) == 1:
      return update_counts(counts, variant, last_variant, chroms, doublets, False, False,
                           transcripts, exons, tx_counts, mer, weight)
    return
  if indel_taxonomy != 'cosmic83':
    raise ValueError('unknown indel taxonomy')
  def tally(key, amount=1):
    if event_qc is not None:
      event_qc[key] = event_qc.get(key, 0) + amount

  def reject(reason):
    key = 'rejected_' + reason
    tally(key)
    # Bound repetitive warnings, while retaining complete rejection counters.
    if event_qc is None or event_qc[key] <= 10:
      logging.warning('skipping variant: %s at %s:%s', reason, variant.CHROM, variant.POS)
    return None

  tally('input_records')
  try:
    current = normalize_variant(variant, chroms)
  except VariantError as error:
    return reject(error.reason)
  if mer < 1 or mer % 2 != 1:
    raise ValueError('SBS context length must be positive and odd')
  try:
    count_weight = 1 if weight is None else float(variant.INFO[weight])
    if not math.isfinite(count_weight) or count_weight < 0:
      raise ValueError()
  except (KeyError, TypeError, ValueError):
    return reject('invalid_weight')
  if (current.POS, current.REF, current.ALT[0]) != (variant.POS, variant.REF, variant.ALT[0]):
    tally('normalized_records')
  chrom, ref, alt = current.CHROM, current.REF, current.ALT[0]
  is_indel = len(ref) != len(alt)
  if is_indel:
    if not indels:
      tally('ignored_indels')
      return None
    category = get_indel_category(current, chroms)
    channel = '{category}_{content}_{length}_{repeats}'.format(**category)
    counts[channel] += count_weight
    tally('accepted_indels')
    if tx_counts is not None and category['length'] == 1:
      for regions, separator in [(transcripts, '/'), (exons, '|')]:
        strand = single_base_indel_strand(current, alt, regions)
        if strand is not None:
          tx_counts[channel + separator + strand] += count_weight
    return None
  if just_indels:
    tally('ignored_substitutions')
    return None

  def strand_count(channel, strand_tx, strand_exon):
    counts[channel] += count_weight
    if tx_counts is not None:
      if strand_tx is not None:
        tx_counts[channel + '/' + strand_tx] += count_weight
      if strand_exon is not None:
        tx_counts[channel + '|' + strand_exon] += count_weight

  def add_doublet(raw, start):
    positions = [start, start + 1]
    tx = region_strand(transcripts, chrom, positions)
    exon = region_strand(exons, chrom, positions)
    channel, tx, exon = normalize_doublet(raw, tx, exon)
    if channel not in DOUBLETS:
      raise ValueError('invalid DBS channel: ' + channel)
    strand_count(channel, tx, exon)
    tally('accepted_dbs')

  # Count constituent SBSs for a direct DBS just as for two split SNVs.
  for offset, (base, alternative) in enumerate(zip(ref, alt)):
    position = current.POS - 1 + offset
    extension = (mer - 1) // 2
    if position - extension < 0 or position + extension >= len(chroms[chrom]):
      tally('sbs_missing_flank')
      continue
    fragment = chroms[chrom][position - extension:position + extension + 1].upper()
    if set(fragment) - set('ACGT'):
      tally('sbs_ambiguous_flank')
      continue
    tx = region_strand(transcripts, chrom, [position])
    exon = region_strand(exons, chrom, [position])
    channel, tx, exon = normalize_sbs(fragment + '>' + alternative, tx, exon)
    strand_count(channel, tx, exon)
    tally('accepted_sbs')
  if len(ref) == 2:
    if doublets:
      add_doublet(ref + '>' + alt, current.POS - 1)
    else:
      tally('ignored_dbs')
    return None
  if doublets and last_variant is not None:
    try:
      previous = normalize_variant(last_variant, chroms)
    except VariantError:
      previous = None
    if (previous is not None and previous.CHROM == chrom and
        len(previous.REF) == len(previous.ALT[0]) == 1 and previous.POS == current.POS - 1):
      add_doublet(previous.REF + ref + '>' + previous.ALT[0] + alt, previous.POS - 1)
  return current

def multi_count(genome_fh, vcf_in, outs=None, chroms=None, variant_filters=None, doublets=False, indels=False, just_indels=False, mer=3, weight=None, indel_taxonomy="cosmic83"):
  if indel_taxonomy == "koh2025-89":
    if not (indels or just_indels):
      raise ValueError("ID89 requires indels or just_indels")
    from mutational_signature.indel89_count import count_variants
    if outs is None:
      outs = [None] * (len(variant_filters) if variant_filters else 1)
    if variant_filters is not None and len(variant_filters) != len(outs):
      raise ValueError('one output is required per variant filter')
    return count_variants(genome_fh, vcf_in, outs, chroms, variant_filters, doublets, just_indels, mer=mer, weight=weight)
  if indel_taxonomy != "cosmic83":
    raise ValueError("unknown indel taxonomy")
  logging.info('multi_count with %i filters...', len(variant_filters))

  if chroms is None:
    chroms = {}
    chroms_seen = set()
  else:
    chroms_seen = set(chroms.keys())
    logging.debug('using existing genome with %i chromosomes', len(chroms_seen))

  all_counts = [collections.defaultdict(int) for _ in range(len(variant_filters))]
  all_qc = [{} for _ in variant_filters]

  next_chrom = None

  last_variants = [None] * len(variant_filters)
  last_positions = {}
  #vcf_in = cyvcf2.VCF(vcf)
  for line, variant in enumerate(vcf_in):
    chrom = no_chr(variant.CHROM)
    if ((SKIP_ALT_CHROM and '_' in chrom) or (SKIP_M and chrom == 'M')):
      for idx in range(len(last_variants)):
        last_variants[idx] = None
        reason = 'ignored_alternate_contigs' if '_' in chrom else 'ignored_mitochondrial_records'
        all_qc[idx][reason] = all_qc[idx].get(reason, 0) + 1
      continue
    if variant.POS < last_positions.get(chrom, -1):
      raise ValueError('input is not coordinate sorted within chromosome ' + chrom)
    last_positions[chrom] = variant.POS
    if no_chr(variant.CHROM) not in chroms_seen:
      logging.debug('chrom %s seen in vcf', no_chr(variant.CHROM))
      next_chrom = update_chroms(no_chr(variant.CHROM), chroms, genome_fh, next_chrom)
      chroms_seen.add(no_chr(variant.CHROM))

    # keep track of lots of counts
    for idx, variant_filter in enumerate(variant_filters):
      if variant_filter(vcf_in, variant):
        last_variants[idx] = update_counts(all_counts[idx], variant, last_variants[idx], chroms, doublets, indels, just_indels, mer=mer, weight=weight, event_qc=all_qc[idx])
      else:
        last_variants[idx] = None
        all_qc[idx]['filtered_records'] = all_qc[idx].get('filtered_records', 0) + 1

    if (line + 1) % 100000 == 0:
      logging.debug('processed %i lines', line + 1)
    
  logging.info('multi_count: done')

  # write out results
  all_total_counts = []
  for idx, counts in enumerate(all_counts):
    out = outs[idx]
    total_count = sum([counts[v] for v in counts])
    all_total_counts.append(total_count)
    if out is not None:
      out.write('{}\t{}\t{}\n'.format('Variation', 'Count', 'Probability'))
      for k in sorted(counts):
        out.write('{}\t{}\t{:.6f}\n'.format(k, counts[k], counts[k] / max(1, total_count)))

      # add zero results for SBS
      if not just_indels:
        for ref in ('C', 'T'):
          for alt in ('A', 'C', 'G', 'T'):
            if ref == alt:
              continue
            for prefix in ('A', 'C', 'G', 'T'):
              for suffix in ('A', 'C', 'G', 'T'):
                count = '{}{}{}>{}'.format(prefix, ref, suffix, alt)
                if count not in counts:
                  out.write('{}\t{}\t{:.6f}\n'.format(count, 0, 0))

      # add zero results for doublets
      if doublets:
        for doublet in sorted(DOUBLETS):
          if doublet not in counts:
            out.write('{}\t{}\t{:.6f}\n'.format(doublet, 0, 0))

      if indels:
        for indel in sorted(INDELS_83):
          if indel not in counts:
            out.write('{}\t{}\t{:.6f}\n'.format(indel, 0, 0))

  return {'chroms': chroms, 'all_counts': all_counts, 'all_totals': all_total_counts, 'all_qc': all_qc}

def read_transcripts(transcripts):
  logging.info('reading %s...', transcripts)
  tree = {}
  txtree = {}
  bases = 0
  txbases = 0
  #bin    name    chrom   strand  txStart txEnd   cdsStart        cdsEnd  exonCount       exonStarts      exonEnds        score   name2   cdsStartStat    cdsEndStat      exonFrames
  for rowline, row in enumerate(csv.DictReader(gzip.open(transcripts, 'rt'), delimiter='\t')):
    chrom = no_chr(row['chrom'])
    if chrom not in tree:
      logging.debug('added %s to transcripts. %i exon bases and %i transcript bases so far', chrom, bases, txbases)
      tree[chrom] = intervaltree.IntervalTree()
      txtree[chrom] = intervaltree.IntervalTree()
    txtree[chrom][int(row['txStart']):int(row['txEnd'])] = row['strand']
    txbases += int(row['txEnd']) - int(row['txStart'])
    for start, end in zip(row['exonStarts'].split(','), row['exonEnds'].split(',')):
      if start == '' or end == '':
        continue
      if EXCLUDE_UTR:
        start = max(int(start), int(row['cdsStart']))
        end = min(int(end), int(row['cdsEnd']))
        if start < end:
          tree[chrom][start:end] = row['strand'] # + or -
          bases += end - start
      else:
        tree[chrom][start:end] = row['strand']
        bases += end - start
    if rowline % 1000 == 0:
      logging.debug('processed %i lines...', rowline)
  logging.info('reading %s: done with %i exon bases and %i tx bases', transcripts, bases, txbases)
  return txtree, tree

def count(genome_fh, vcf_in, out=None, chroms=None, variant_filter=None, doublets=False, indels=False, just_indels=False, transcripts_fn=None, mer=3, weight=None, extended=None, indel_taxonomy="cosmic83"):
  '''
    extended not used
  '''
  if indel_taxonomy == 'koh2025-89':
    if not (indels or just_indels):
      raise ValueError('ID89 requires indels or just_indels')
    from mutational_signature.indel89_count import count_variants
    result = count_variants(genome_fh, vcf_in, [out], chroms, [variant_filter],
                            doublets, just_indels, transcripts_fn, mer, weight)
    return dict(chroms=result['chroms'], counts=result['all_counts'][0],
                total=result['all_totals'][0], qc=result['all_qc'][0])
  if indel_taxonomy != 'cosmic83':
    raise ValueError('unknown indel taxonomy')
  logging.info('processing vcf...')

  if chroms is None:
    chroms = {}
    chroms_seen = set()
  else:
    chroms_seen = set(chroms.keys())
    logging.debug('using existing genome with %i chromosomes', len(chroms_seen))

  if transcripts_fn is not None:
    transcripts, exons = read_transcripts(transcripts_fn)
  else:
    transcripts, exons = (None, None)

  counts = collections.defaultdict(int)
  tx_counts = collections.defaultdict(int)
  next_chrom = None
  filtered = 0

  last_variant = None
  event_qc = {}
  last_positions = {}
  for line, variant in enumerate(vcf_in):
    event_qc['records_seen'] = event_qc.get('records_seen', 0) + 1
    chrom = no_chr(variant.CHROM)
    if SKIP_ALT_CHROM and '_' in chrom:
      logging.info('skipping %s', variant.CHROM)
      event_qc['ignored_alternate_contigs'] = event_qc.get('ignored_alternate_contigs', 0) + 1
      last_variant = None
      continue

    if SKIP_M and chrom == 'M':
      logging.info('skipping %s', variant.CHROM)
      event_qc['ignored_mitochondrial_records'] = event_qc.get('ignored_mitochondrial_records', 0) + 1
      last_variant = None
      continue

    if variant.POS < last_positions.get(chrom, -1):
      raise ValueError('input is not coordinate sorted within chromosome ' + chrom)
    last_positions[chrom] = variant.POS

    if no_chr(variant.CHROM) not in chroms_seen:
      logging.debug('chrom %s seen in vcf but not in %s', no_chr(variant.CHROM), chroms_seen)
      next_chrom = update_chroms(no_chr(variant.CHROM), chroms, genome_fh, next_chrom)
      chroms_seen.add(no_chr(variant.CHROM))

    if variant_filter is not None and not variant_filter(vcf_in, variant):
      filtered += 1
      last_variant = None
      continue

    last_variant = update_counts(counts, variant, last_variant, chroms, doublets, indels, just_indels, transcripts, exons, tx_counts, mer, weight=weight, event_qc=event_qc)

    if (line + 1) % 100000 == 0:
      logging.debug('processed %i lines. current counts: %s...', line + 1, ' '.join(['{}:{}'.format(k, counts[k]) for k in counts]))

  logging.info('processing vcf: filtered %i. included %i. done', filtered, sum([counts[k] for k in counts]))

  # write out results
  total_count = sum([counts[v] for v in counts])
  if out is not None:
    out.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format('Variation', 'Count', 'Probability', 'CodingTx', 'NonCodingTx', 'TxP', 'CodingExon', 'NonCodingExon', 'ExonP'))

    for k in sorted(counts):
      nonCodingTx = tx_counts['{}/{}'.format(k, '+')] # turns out + is non-transcribed
      codingTx = tx_counts['{}/{}'.format(k, '-')] # - is transcribed
      nonCodingExon = tx_counts['{}|{}'.format(k, '+')] # + is noncoding
      codingExon = tx_counts['{}|{}'.format(k, '-')] # - is coding

      out.write('{}\t{}\t{:.6f}\t{}\t{}\t{:.6f}\t{}\t{}\t{:.6f}\n'.format(k, counts[k], counts[k] / total_count if total_count else 0,
        codingTx, nonCodingTx, scipy.stats.binomtest(k=codingTx, n=max(1, codingTx + nonCodingTx)).pvalue,
        codingExon, nonCodingExon, scipy.stats.binomtest(k=codingExon, n=max(1, codingExon + nonCodingExon)).pvalue))

    # add zero results for SBS
    context_extension = int((mer - 1) / 2) # 3 -> 1, 5 -> 2, etc
    if not just_indels:
      for ref in ('C', 'T'):
        for alt in ('A', 'C', 'G', 'T'):
          if ref == alt:
            continue
          for prefix in itertools.product('ACGT', repeat=context_extension):
            for suffix in itertools.product('ACGT', repeat=context_extension):
              count = '{}{}{}>{}'.format(''.join(prefix), ref, ''.join(suffix), alt)
              if count not in counts:
                out.write('{}\t{}\t{:.6f}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(count, 0, 0, 0, 0, 1, 0, 0, 1))

    # add zero results for doublets
    if doublets:
      for doublet in sorted(DOUBLETS):
        if doublet not in counts:
          out.write('{}\t{}\t{:.6f}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(doublet, 0, 0, 0, 0, 1, 0, 0, 1))

    if indels:
      for indel in sorted(INDELS_83):
        if indel not in counts:
          out.write('{}\t{}\t{:.6f}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(indel, 0, 0, 0, 0, 1, 0, 0, 1))

  event_qc['filtered_records'] = filtered
  logging.info('record QC: %s', json.dumps(event_qc, sort_keys=True))
  return {'chroms': chroms, 'counts': counts, 'total': total_count, 'qc': event_qc}

def get_value(header, col, row):
  '''Read an exact column, or a zero-based component of column-N split on -.'''
  if col in header:
    return row[header.index(col)]
  source, separator, component = col.rpartition('-')
  if not separator or not component.isdigit() or source not in header:
    raise ValueError('column {!r} not found; expected an exact column name or column-N selector'.format(col))
  value = row[header.index(source)]
  parts = value.split('-')
  index = int(component)
  if index >= len(parts) or not parts[index]:
    raise ValueError('cannot extract {!r}: column {!r} has no nonempty component {}'.format(col, source, index))
  return parts[index]

def get_info(header, row):
  return {header[i]: row[i] for i in range(len(header))}

def open_file(fn, is_gzipped):
  if is_gzipped:
    return gzip.open(fn, 'rt')
  else:
    return open(fn, 'rt')

def maf_to_vcf(maf, sample, sample_col, chrom_col, pos_col, ref_col, alt_col, is_not_zipped, maf_filter_column):

  Variant = collections.namedtuple('Variant', 'CHROM POS REF ALT FILTER INFO')

  # enumeration a maf into a variant
  header = None
  for line, row in enumerate(csv.reader(open_file(maf, not is_not_zipped), delimiter='\t')):
    if line % 1000 == 0:
      logging.debug('processed %i lines of %s...', line, maf)

    if row[0].startswith('#'):
      continue
    if header is None:
      header = row
      continue

    #Hugo_Symbol     Entrez_Gene_Id  Center  NCBI_Build      Chromosome      Start_Position  End_Position    Strand  Variant_Classification  Variant_Type    Reference_Allele        Tumor_Seq_Allele1       Tumor_Seq_Allele2       dbSNP_RS        dbSNP_Val_Status        Tumor_Sample_Barcode    Matched_Norm_Sample_Barcode     Match_Norm_Seq_Allele1  Match_Norm_Seq_Allele2  Tumor_Validation_Allele1        Tumor_Validation_Allele2        Match_Norm_Validation_Allele1   Match_Norm_Validation_Allele2   Verification_Status     Validation_Status       Mutation_Status Sequencing_Phase        Sequence_Source Validation_Method       Score   BAM_File        Sequencer       Tumor_Sample_UUID       Matched_Norm_Sample_UUID        HGVSc   HGVSp   HGVSp_Short     Transcript_ID   Exon_Number     t_depth t_ref_count     t_alt_count     n_depth n_ref_count     n_alt_count     all_effects     Allele  Gene    Feature Feature_type    One_Consequence Consequence     cDNA_position   CDS_position    Protein_position        Amino_acids Codons  Existing_variation      ALLELE_NUM      DISTANCE        TRANSCRIPT_STRAND       SYMBOL  SYMBOL_SOURCE   HGNC_ID BIOTYPE CANONICAL       CCDS    ENSP    SWISSPROT       TREMBL  UNIPARC RefSeq  SIFT    PolyPhen        EXON    INTRON  DOMAINS GMAF    AFR_MAF AMR_MAF ASN_MAF EAS_MAF EUR_MAF SAS_MAF AA_MAF  EA_MAF  CLIN_SIG        SOMATIC PUBMED  MOTIF_NAME      MOTIF_POS       HIGH_INF_POS    MOTIF_SCORE_CHANGE      IMPACT  PICK    VARIANT_CLASS   TSL     HGVS_OFFSET     PHENO   MINIMISED       ExAC_AF ExAC_AF_Adj     ExAC_AF_AFR     ExAC_AF_AMR     ExAC_AF_EAS     ExAC_AF_FIN     ExAC_AF_NFE     ExAC_AF_OTH     ExAC_AF_SAS     GENE_PHENO      FILTER  CONTEXT src_vcf_id      tumor_bam_uuid  normal_bam_uuid case_id GDC_FILTER      COSMIC  MC3_Overlap     GDC_Validation_Status

    row_sample = get_value(header, sample_col, row)
    if sample is not None and row_sample != sample:
      continue

    chrom = no_chr(get_value(header, chrom_col, row))
    pos = int(get_value(header, pos_col, row))
    ref = get_value(header, ref_col, row)
    if ref == '-':
      pos += 1 # fix for TCGA mafs
    ref = ref.replace('-', '')
    alt = get_value(header, alt_col, row).replace('-', '')
    flter = None if maf_filter_column is None else get_value(header, maf_filter_column, row)
    info = get_info(header, row)

    yield Variant(chrom, pos, ref, (alt,), flter, info)

if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='Count mutational contexts from VCF or MAF input')
  parser.add_argument('--genome', required=True, help='reference genome')
  parser.add_argument('--vcf', required=True, nargs='+', help='vcfs or mafs')
  parser.add_argument('--out', required=False, nargs='+', help='output files or stdout by default')
  parser.add_argument('--vcf_not_zipped', action='store_true', help='do not try to unzip (only matters for maf)')
  parser.add_argument('--maf_sample', required=False, help='vcf is actually a maf with this sample of interest')
  parser.add_argument('--maf_sample_column', required=False, default='Tumor_Sample_Barcode', help='maf chrom column name')
  parser.add_argument('--maf_chrom_column', required=False, default='Chromosome', help='maf chrom column name or column-N selector (e.g. variant-0)')
  parser.add_argument('--maf_pos_column', required=False, default='Start_Position', help='maf pos column name or column-N selector (e.g. variant-1)')
  parser.add_argument('--maf_ref_column', required=False, default='Reference_Allele', help='maf ref column name or column-N selector (e.g. variant-2)')
  parser.add_argument('--maf_alt_column', required=False, default='Tumor_Seq_Allele2', help='maf alt column name or column-N selector (e.g. variant-3)')
  filter_group = parser.add_mutually_exclusive_group()
  filter_group.add_argument('--maf_filter_column', default='FILTER', help='maf filter column name (default: FILTER)')
  filter_group.add_argument('--maf_no_filter', '--maf-no-filter', dest='maf_filter_column',
                            action='store_const', const=None,
                            help='read MAF/TSV without a filter column; leave filter status unset')
  parser.add_argument('--doublets', action='store_true', help='count doublets')
  parser.add_argument('--indel-taxonomy', choices=('cosmic83', 'koh2025-89'), default='cosmic83')
  parser.add_argument('--indel-qc', help='ID89 QC JSON; use {index} for multiple inputs')
  parser.add_argument('--indels', action='store_true', help='count indels')
  parser.add_argument('--just_indels', action='store_true', help='count only indels')
  parser.add_argument('--transcripts', required=False, help='refseq transcript file')
  parser.add_argument('--extended', required=False, nargs='+', help='the 5 prime base count e.g. at -3=A -4=A')
  parser.add_argument('--mer', required=False, default=3, type=int, help='context length to consider for sbs')
  parser.add_argument('--weight_field', required=False, help='weight mutations by vcf field')
  parser.add_argument('--count-qc', help='record-level QC JSON; use {index} for multiple inputs')
  parser.add_argument('--verbose', action='store_true', help='more logging')
  args = parser.parse_args()
  if args.verbose:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.DEBUG)
  else:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.INFO)

  if args.indel_taxonomy == 'koh2025-89':
    if args.maf_sample is not None:
      parser.error('ID89 MAF input is not yet supported; convert to normalized VCF')
    if not (args.indels or args.just_indels):
      parser.error('ID89 requires --indels or --just_indels')
    if args.transcripts:
      parser.error('ID89 transcript counts are not supported; use a separate SBS run')
  elif args.indel_qc:
    parser.error('--indel-qc requires --indel-taxonomy koh2025-89')
  if args.indel_qc and len(args.vcf) > 1 and '{index}' not in args.indel_qc:
    parser.error('--indel-qc needs {index} when counting multiple files')
  if args.out is not None and len(args.out) != len(args.vcf):
    parser.error('provide one --out path per --vcf input')
  if args.indel_taxonomy == 'koh2025-89' and len(args.vcf) > 1 and args.out is None:
    parser.error('multiple ID89 inputs require separate --out paths')
  if args.count_qc and len(args.vcf) > 1 and '{index}' not in args.count_qc:
    parser.error('--count-qc needs {index} for multiple inputs')
  chroms = None
  for idx, v in enumerate(args.vcf):
    if args.maf_sample is not None:
      vcf_in = maf_to_vcf(v, args.maf_sample, args.maf_sample_column, args.maf_chrom_column, args.maf_pos_column, args.maf_ref_column, args.maf_alt_column, args.vcf_not_zipped, args.maf_filter_column)
    else:
      vcf_in = cyvcf2.VCF(v)
    if args.out is None:
      out = sys.stdout
      out_fn = 'stdout'
    else:
      out = open(args.out[idx], 'w')
      out_fn = args.out[idx]
    logging.info('processing %i of %i: %s -> %s...', idx, len(args.vcf), v, out_fn)
    result = count(genome_fh=open(args.genome, 'r'), vcf_in=vcf_in, out=out, chroms=chroms, doublets=args.doublets, indels=args.indels, just_indels=args.just_indels, transcripts_fn=args.transcripts, mer=args.mer, weight=args.weight_field, extended=args.extended, indel_taxonomy=args.indel_taxonomy)
    if args.count_qc:
      with open(args.count_qc.format(index=idx + 1), 'w') as fh:
        json.dump(result.get('qc', {}), fh, indent=2)
        fh.write('\n')
    if args.indel_qc:
      result['qc']['input'] = v
      with open(args.indel_qc.format(index=idx + 1), 'w') as qc_out:
        json.dump(result['qc'], qc_out, indent=2)
        qc_out.write('\n')
    if out is not sys.stdout:
      out.close()
    chroms = result['chroms']
    logging.info('chroms is %s', chroms.keys())
    logging.info('processing %i of %i: %s -> %s: done', idx, len(args.vcf), v, out_fn)
