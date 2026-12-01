import csv
import gzip
import io
import subprocess
import sys

import pytest

from mutational_signature import count


@pytest.mark.parametrize('column', ['variant', 'mutation', 'my-variant'])
@pytest.mark.parametrize('index,expected', enumerate(['chr1', '5', 'CT', 'C']))
def test_variant_component(column, index, expected):
  assert count.get_value([column], column + '-' + str(index), ['chr1-5-CT-C']) == expected


def test_exact_column_precedes_component_selector():
  assert count.get_value(['variant', 'variant-0'], 'variant-0', ['chr1-5-CT-C', 'chr2']) == 'chr2'


def test_column_name_with_hyphens():
  assert count.get_value(['my-variant'], 'my-variant-1', ['chr1-5-CT-C']) == '5'


@pytest.mark.parametrize('selector,value,match', [
  ('missing-0', 'chr1-5-CT-C', 'column'),
  ('variant', 'chr1-5-CT-C', None),
  ('variant-4', 'chr1-5-CT-C', 'component 4'),
  ('variant-1', 'chr1', 'component 1'),
  ('variant-1', 'chr1--CT-C', 'component 1'),
  ('variant-x', 'chr1-5-CT-C', 'column'),
  ('variant--1', 'chr1-5-CT-C', 'column'),
])
def test_bad_selectors_and_exact_value(selector, value, match):
  if match is None:
    assert count.get_value(['variant'], selector, [value]) == value
  else:
    with pytest.raises(ValueError, match=match):
      count.get_value(['variant'], selector, [value])


@pytest.mark.parametrize('compressed', [False, True])
@pytest.mark.parametrize('no_filter', [False, True])
def test_cli_variant_column_matches_separate_columns_and_vcf(tmp_path, compressed, no_filter):
  genome = tmp_path / 'genome.fa'
  genome.write_text('>1\nGGGGCTGCTAGCTAGCTAGC\n')
  transcripts = tmp_path / 'refseq.tsv.gz'
  with gzip.open(transcripts, 'wt') as fh:
    fh.write('chrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonStarts\texonEnds\n'
             '1\t-\t5\t6\t5\t6\t5,\t6,\n')
  combined = tmp_path / ('combined.tsv.gz' if compressed else 'combined.tsv')
  separate = tmp_path / ('separate.tsv.gz' if compressed else 'separate.tsv')
  def write(path, text):
    if compressed:
      with gzip.open(path, 'wt') as fh:
        fh.write(text)
    else:
      path.write_text(text)
  combined_text = 'sample\tvariant\tFILTER\nother\tnot-a-variant\tPASS\ntest\tchr1-5-CT-C\tPASS\n'
  separate_text = ('sample\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\tFILTER\n'
                   'other\tnot-a-chrom\tinvalid\tN\tN\tPASS\ntest\tchr1\t5\tCT\tC\tPASS\n')
  if no_filter:
    combined_text = combined_text.replace('\tFILTER', '').replace('\tPASS', '')
    separate_text = separate_text.replace('\tFILTER', '').replace('\tPASS', '')
  write(combined, combined_text)
  write(separate, separate_text)
  vcf = tmp_path / 'variants.vcf'
  vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=1,length=20>\n'
                 '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t5\t.\tCT\tC\t.\tPASS\t.\n')
  base = [sys.executable, count.__file__, '--genome', str(genome), '--indels', '--just_indels', '--transcripts', str(transcripts)]
  maf = ['--maf_sample', 'test', '--maf_sample_column', 'sample']
  if not compressed:
    maf += ['--vcf_not_zipped']
  if no_filter:
    maf += ['--maf_no_filter']
  selectors = ['--maf_chrom_column', 'variant-0', '--maf_pos_column', 'variant-1',
               '--maf_ref_column', 'variant-2', '--maf_alt_column', 'variant-3']
  def run(args):
    output = subprocess.run(base + args, check=True, capture_output=True, text=True).stdout
    return {r['Variation']: r for r in csv.DictReader(io.StringIO(output), delimiter='\t')}
  output = run(['--vcf', str(combined)] + maf + selectors)
  assert output == run(['--vcf', str(separate)] + maf)
  assert output == run(['--vcf', str(vcf)])
  assert output['DEL_T_1_0']['Count'] == '1'
  assert output['DEL_T_1_0']['CodingTx'] == '1'
  if no_filter:
    default_args = [arg for arg in maf if arg != '--maf_no_filter']
    failure = subprocess.run(base + ['--vcf', str(combined)] + default_args + selectors,
                             capture_output=True, text=True)
    assert failure.returncode != 0
    assert "column 'FILTER' not found" in failure.stderr


@pytest.mark.parametrize('status', ['PASS', 'q10', '.'])
def test_reader_preserves_configured_filter_and_can_leave_it_unset(tmp_path, status):
  source = tmp_path / 'variants.tsv'
  source.write_text('sample\tvariant\tqc\ntest\tchr1-5-CT-C\t' + status + '\n')
  args = (source, 'test', 'sample', 'variant-0', 'variant-1', 'variant-2', 'variant-3', True)
  annotated, = count.maf_to_vcf(*args, 'qc')
  unannotated, = count.maf_to_vcf(*args, None)
  assert annotated.FILTER == status
  assert unannotated.FILTER is None
  assert annotated.INFO == unannotated.INFO


@pytest.mark.parametrize('flag', ['--maf_no_filter', '--maf-no-filter'])
def test_no_filter_option_conflicts_with_explicit_filter_column(flag):
  result = subprocess.run([sys.executable, count.__file__, '--genome', 'unused.fa',
                           '--vcf', 'unused.tsv', '--maf_filter_column', 'qc', flag],
                          capture_output=True, text=True)
  assert result.returncode == 2
  assert 'not allowed with argument' in result.stderr


def test_standard_counting_without_indel89_modules():
  script = '''
import builtins
import collections
import runpy
import sys
from types import SimpleNamespace
original_import = builtins.__import__
def guarded_import(name, globals=None, locals=None, fromlist=(), level=0):
  if name.startswith('mutational_signature.indel89') or (
      name == 'mutational_signature' and any(x.startswith('indel89') for x in fromlist)):
    raise ImportError('ID89 deliberately unavailable')
  return original_import(name, globals, locals, fromlist, level)
builtins.__import__ = guarded_import
module = runpy.run_path(sys.argv[1], run_name='count_without_id89')
assert module['get_value'](['mutation'], 'mutation-2', ['chr1-5-CT-C']) == 'CT'
counts = collections.defaultdict(int)
v = SimpleNamespace(CHROM='1', POS=5, REF='CT', ALT=['C'], INFO={})
module['update_counts'](counts, v, None, {'1': 'GGGGCTGCTAGCTAGC'}, False, True, True)
assert counts['DEL_T_1_0'] == 1
'''
  result = subprocess.run([sys.executable, '-c', script, count.__file__], check=True,
                          capture_output=True, text=True)
  assert result.stdout == ''
