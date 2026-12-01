import collections
import csv
import gzip
import io
import subprocess
import sys
from types import SimpleNamespace

import intervaltree
import pytest

from mutational_signature import count


def regions(*intervals):
  return {'1': intervaltree.IntervalTree.from_tuples(intervals)}


def event(base='T', insertion=False, unanchored=False):
  anchor = 'C' if base != 'C' else 'A'
  ref, alt = (anchor, anchor + base) if insertion else (anchor + base, anchor)
  pos = 5
  if unanchored:
    ref, alt = ('', base) if insertion else (base, '-')
    pos += 1
  return SimpleNamespace(CHROM='1', POS=pos, REF=ref, ALT=[alt], INFO={'W': 2.5})


def run_event(v, tx=None, exons=None, weight=None):
  counts, strand_counts = collections.defaultdict(int), collections.defaultdict(int)
  ref = v.REF if v.REF else 'C'
  chroms = {'1': 'G' * (v.POS - 2) + 'C' + ref + 'GCTAGCTAGCTAGCTAGCTAGC'}
  count.update_counts(counts, v, None, chroms, False, True, True,
                      tx, exons, strand_counts, weight=weight)
  return counts, strand_counts


@pytest.mark.parametrize('base', list('ACGT'))
@pytest.mark.parametrize('strand', ['+', '-'])
@pytest.mark.parametrize('insertion', [False, True])
def test_single_base_orientation_and_weight(base, strand, insertion):
  v = event(base, insertion)
  counts, strands = run_event(v, regions((0, 20, strand)), regions((0, 20, strand)), 'W')
  category, = counts
  assert category.startswith(('INS_' if insertion else 'DEL_') + count.INDEL_COMP[base] + '_1_')
  expected = count.COMP_TX[strand] if base in 'AG' else strand
  assert counts[category] == 2.5
  assert dict(strands) == {category + '/' + expected: 2.5, category + '|' + expected: 2.5}


@pytest.mark.parametrize('insertion', [False, True])
def test_unanchored_maf_alleles(insertion):
  _, strands = run_event(event('T', insertion, True), regions((4, 7, '-')))
  assert sum(strands.values()) == 1
  assert next(iter(strands)).endswith('/-')


def test_deletion_uses_zero_based_deleted_base_not_anchor():
  counts, strands = run_event(event(), regions((4, 5, '+'), (5, 6, '-')))
  assert dict(counts) == {'DEL_T_1_0': 1}
  assert dict(strands) == {'DEL_T_1_0/-': 1}


def test_anchor_annotation_alone_does_not_assign_deletion():
  counts, strands = run_event(event(), regions((4, 5, '-')))
  assert dict(counts) == {'DEL_T_1_0': 1}
  assert not strands


@pytest.mark.parametrize('annotation', [
  regions((0, 20, '+'), (5, 6, '-')),
  regions((0, 5, '+')),
  regions((6, 20, '-')),
  {}, None,
])
def test_conflicting_or_absent_annotation_is_unassigned(annotation):
  counts, strands = run_event(event(), annotation)
  assert sum(counts.values()) == 1
  assert not strands


def test_overlapping_same_strand_transcripts_count_once():
  _, strands = run_event(event(), regions((0, 20, '-'), (3, 10, '-')))
  assert dict(strands) == {'DEL_T_1_0/-': 1}


@pytest.mark.parametrize('annotation', [
  regions((0, 5, '+'), (5, 20, '-')),
  regions((0, 5, '+')),
  regions((5, 20, '+')),
])
def test_insertion_requires_matching_annotated_flanks(annotation):
  counts, strands = run_event(event(insertion=True), annotation)
  assert sum(counts.values()) == 1
  assert not strands


def test_exon_and_transcript_annotations_are_independent():
  _, strands = run_event(event(), regions((0, 20, '-')), regions((0, 5, '-')))
  assert dict(strands) == {'DEL_T_1_0/-': 1}


def test_multibase_indel_totals_without_arbitrary_strand():
  v = SimpleNamespace(CHROM='1', POS=5, REF='CTA', ALT=['C'], INFO={})
  counts, strands = run_event(v, regions((0, 20, '-')))
  assert sum(counts.values()) == 1
  assert not strands


def test_homopolymer_context_and_disabled_indel_counting():
  v = event()
  chroms = {'1': 'GGGGCTTTGCTAGCTAGCTAGC'}
  counts, strands = collections.defaultdict(int), collections.defaultdict(int)
  tx = regions((0, 20, '-'))
  count.update_counts(counts, v, None, chroms, False, True, False, tx, None, strands)
  assert dict(counts) == {'DEL_T_1_2': 1}
  assert dict(strands) == {'DEL_T_1_2/-': 1}
  counts.clear()
  strands.clear()
  count.update_counts(counts, v, None, chroms, False, False, False, tx, None, strands)
  assert not counts and not strands


def test_sbs_and_doublet_strand_counts_unchanged():
  counts, strands = collections.defaultdict(int), collections.defaultdict(int)
  chroms = {'1': 'GGGGACGGGG'}
  first = SimpleNamespace(CHROM='1', POS=5, REF='A', ALT=['C'], INFO={})
  second = SimpleNamespace(CHROM='1', POS=6, REF='C', ALT=['A'], INFO={})
  tx = regions((0, 10, '-'))
  count.update_counts(counts, first, None, chroms, True, True, False, tx, None, strands)
  count.update_counts(counts, second, first, chroms, True, True, False, tx, None, strands)
  assert dict(counts) == {'GTC>G': 1, 'ACG>A': 1, 'AC>CA': 1}
  assert dict(strands) == {'GTC>G/+': 1, 'ACG>A/-': 1, 'AC>CA/-': 1}


def test_cli_refseq_boundary_and_no_transcript_totals(tmp_path):
  genome = tmp_path / 'reference.fa'
  genome.write_text('>1\nGGGGCTGCTAGCTAGCTAGC\n')
  vcf = tmp_path / 'events.vcf'
  vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=1,length=20>\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                 '1\t5\t.\tCT\tC\t.\tPASS\t.\n')
  transcripts = tmp_path / 'refseq.tsv.gz'
  with gzip.open(transcripts, 'wt') as fh:
    fh.write('chrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonStarts\texonEnds\n'
             'chr1\t-\t5\t6\t5\t6\t5,\t6,\n')
  command = [sys.executable, count.__file__, '--genome', str(genome), '--vcf', str(vcf),
             '--indels', '--just_indels']
  def rows(args):
    result = subprocess.run(args, check=True, capture_output=True, text=True)
    return {row['Variation']: row for row in csv.DictReader(io.StringIO(result.stdout), delimiter='\t')}
  plain = rows(command)
  annotated = rows(command + ['--transcripts', str(transcripts)])
  assert {key: row['Count'] for key, row in plain.items()} == {key: row['Count'] for key, row in annotated.items()}
  row = annotated['DEL_T_1_0']
  assert (row['Count'], row['CodingTx'], row['NonCodingTx'], row['CodingExon'], row['NonCodingExon']) == ('1', '1', '0', '1', '0')
  assert plain['DEL_T_1_0']['CodingTx'] == '0'
