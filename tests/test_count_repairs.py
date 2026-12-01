import collections
import io
import itertools
from types import SimpleNamespace

import intervaltree
import pytest

from mutational_signature import count


def variant(pos, ref, alt, **info):
  return SimpleNamespace(CHROM='1', POS=pos, REF=ref, ALT=alt if isinstance(alt, list) else [alt], INFO=info)


@pytest.mark.parametrize('pos,ref,alt,channel', [
  (5, 'CAT', 'C', 'DEL_repeats_2_2'),
  (7, 'TAT', 'T', 'DEL_repeats_2_2'),
  (9, 'TAT', 'T', 'DEL_repeats_2_2'),
])
def test_shifted_repeat_deletions_are_equivalent(pos, ref, alt, channel):
  category = count.get_indel_category(variant(pos, ref, alt), {'1': 'GGGGCATATATGCTAGC'})
  assert '{category}_{content}_{length}_{repeats}'.format(**category) == channel


@pytest.mark.parametrize('pos,ref,alt,expected', [
  (5, 'CT', 'C', 'DEL_T_1_2'), (7, 'TT', 'T', 'DEL_T_1_2'),
  (5, 'C', 'CT', 'INS_T_1_3'), (8, 'T', 'TT', 'INS_T_1_3'),
])
def test_single_base_repeat_placement_cannot_create_false_IDB(pos, ref, alt, expected):
  category = count.get_indel_category(variant(pos, ref, alt), {'1': 'GGGGCTTTGCTAGC'})
  assert '{category}_{content}_{length}_{repeats}'.format(**category) == expected


def test_long_homopolymer_and_contig_end():
  v = variant(12, 'A' * 8, 'A')
  category = count.get_indel_category(v, {'1': 'GGGGC' + 'A' * 14 + 'GCTAGC'})
  assert '{category}_{content}_{length}_{repeats}'.format(**category) == 'DEL_repeats_5+_1'
  category = count.get_indel_category(variant(5, 'CAT', 'C'), {'1': 'GGGGCAT'})
  assert category['content'] == 'repeats' and category['repeats'] == 0
  # A valid deletion anchored at the very first base is counted too.
  counts = collections.defaultdict(int)
  count.update_counts(counts, variant(1, 'CT', 'C'), None, {'1': 'CTG'}, False, True, False)
  assert counts['DEL_T_1_0'] == 1


@pytest.mark.parametrize('ref,alt,reason', [
  ('CA', 'C', 'reference_mismatch'),
  ('CT', 'A', 'complex_replacement'),
  ('C', ['A', 'T'], 'multiallelic_split_required'),
  ('C', '<DEL>', 'unsupported_allele'),
])
def test_rejections_are_counted_and_not_simplified(ref, alt, reason):
  counts, qc = collections.defaultdict(int), {}
  count.update_counts(counts, variant(5, ref, alt), None, {'1': 'GGGGCTGCTAGC'}, True, True, False, event_qc=qc)
  assert not counts
  assert qc['rejected_' + reason] == 1


DBS = [(a, b, c, d) for a, b, c, d in itertools.product('ACGT', repeat=4) if a != c and b != d]


@pytest.mark.parametrize('a,b,c,d', DBS)
def test_direct_and_split_DBS_match_including_strands(a, b, c, d):
  reference = {'1': 'GGGG' + a + b + 'GGGG'}
  tx = {'1': intervaltree.IntervalTree.from_tuples([(0, 10, '-')])}
  def tally(variants):
    counts, strands = collections.defaultdict(int), collections.defaultdict(int)
    previous = None
    for v in variants:
      previous = count.update_counts(counts, v, previous, reference, True, True, False, tx, tx, strands)
    return dict(counts), dict(strands)
  direct = tally([variant(5, a + b, c + d)])
  split = tally([variant(5, a, c), variant(6, b, d)])
  assert direct == split
  raw = a + b + '>' + c + d
  if raw in count.DOUBLETS:
    expected, strand = raw, '-'
  else:
    expected = ''.join(count.COMP[x] for x in (a + b)[::-1]) + '>' + ''.join(count.COMP[x] for x in (c + d)[::-1])
    strand = '+'
  assert split[0][expected] == 1
  assert split[1][expected + '/' + strand] == 1


def test_pairing_rejects_bad_previous_and_respects_each_filter():
  reference = {'1': 'GGGGACGGGG'}
  first, second = variant(5, 'A', 'C', keep=False), variant(6, 'C', 'A', keep=True)
  selected = lambda _fh, v: v.INFO.get('keep', True)
  result = count.multi_count(io.StringIO(''), [first, second], [None, None], reference,
                             [selected, lambda _fh, _v: True], doublets=True, indels=True)
  assert result['all_counts'][0].get('AC>CA', 0) == 0
  assert result['all_counts'][1]['AC>CA'] == 1
  result = count.count(io.StringIO(''), [variant(5, 'T', 'C'), second], chroms=reference, doublets=True, indels=True)
  assert sum(v for k, v in result['counts'].items() if len(k) == 5 and k[2] == '>') == 0


def test_unsorted_input_is_explicitly_rejected():
  with pytest.raises(ValueError, match='coordinate sorted'):
    count.count(io.StringIO(''), [variant(6, 'C', 'A'), variant(5, 'A', 'C')],
                chroms={'1': 'GGGGACGGGG'}, doublets=True)


def test_DBS_at_end_counts_even_when_SBS_flank_is_missing():
  result = count.count(io.StringIO(''), [variant(5, 'AC', 'CA')],
                       chroms={'1': 'GGGGAC'}, doublets=True)
  assert result['counts']['AC>CA'] == 1
  assert result['qc']['sbs_missing_flank'] == 1


@pytest.mark.parametrize('bad', ['CAA>CG', 'AA>AT', 'AN>CT', 'AACT', 'AA>CGG'])
def test_malformed_doublets_are_not_catalogue_entries(bad):
  with pytest.raises(ValueError):
    count.normalize_doublet(bad, None, None)


def test_zero_weight_does_not_crash_output():
  output = io.StringIO()
  result = count.count(io.StringIO(''), [variant(5, 'CT', 'C', W=0)], out=output,
                       chroms={'1': 'GGGGCTGCTAGC'}, indels=True, weight='W')
  assert result['total'] == 0
  assert 'DEL_T_1_0\t0.0\t0.000000' in output.getvalue()


@pytest.mark.parametrize('name,expected', [
  ('chr1', '1'), ('1', '1'), ('chrMT', 'M'), ('MT', 'M'),
  ('chrUn_gl000220.1', 'UN_GL000220.1'),
  ('GL000009V2_RANDOM', 'GL000009V2_RANDOM'),
  ('GL000008V2_RANDOM', 'GL000008V2_RANDOM'),
])
def test_contig_names_preserve_identity(name, expected):
  assert count.no_chr(name) == expected


def test_skipped_contigs_do_not_trigger_sort_check_or_bridge_DBS():
  first, second = variant(5, 'A', 'C'), variant(6, 'C', 'A')
  ignored = [variant(100, 'A', 'C'), variant(1, 'A', 'C'), variant(200, 'A', 'C')]
  ignored[0].CHROM = ignored[1].CHROM = 'GL000009V2_RANDOM'
  ignored[2].CHROM = 'GL000008V2_RANDOM'
  result = count.count(io.StringIO(''), [first, *ignored, second],
                       chroms={'1': 'GGGGACGGGG'}, doublets=True, indels=True)
  assert result['qc']['ignored_alternate_contigs'] == 3
  assert result['qc']['records_seen'] == 5
  assert result['qc']['accepted_sbs'] == 2
  assert result['counts'].get('AC>CA', 0) == 0
  multi = count.multi_count(io.StringIO(''), ignored, [None], {'1': 'GGGGACGGGG'},
                             [lambda _fh, _v: True], doublets=True, indels=True)
  assert not multi['all_counts'][0]
  assert multi['all_qc'][0]['ignored_alternate_contigs'] == 3


def test_distinct_random_contigs_when_included(monkeypatch):
  monkeypatch.setattr(count, 'SKIP_ALT_CHROM', False)
  first, second = variant(100, 'A', 'C'), variant(2, 'A', 'C')
  first.CHROM, second.CHROM = 'GL000009V2_RANDOM', 'GL000008V2_RANDOM'
  reference = {first.CHROM: 'A' * 105, second.CHROM: 'A' * 10}
  result = count.count(io.StringIO(''), [first, second], chroms=reference, doublets=True)
  assert result['qc']['accepted_sbs'] == 2
