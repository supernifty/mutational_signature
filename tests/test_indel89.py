import csv
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from mutational_signature import count, indel89
from mutational_signature.indel89_fit import reference_path, read_matrix, compare_experimental
from mutational_signature.decompose import decompose

FIXTURES = Path(__file__).parent / 'fixtures/indel89'


def golden_records():
  with gzip.open(FIXTURES / 'r_golden.json.gz', 'rt') as f:
    return json.load(f)


def variant(ref='CT', alt='C', pos=201, chrom='1'):
  return SimpleNamespace(CHROM=chrom, POS=pos, REF=ref, ALT=[alt], INFO={})


def reference():
  return {'1': 'ACGT' * 49 + 'AAAAC' + 'T' * 8 + 'G' + 'ACGT' * 100}


def table(values):
  return 'Variation\tCount\tProbability\n' + ''.join(f'{c}\t{v}\t0\n' for c, v in zip(indel89.CHANNELS, values))


def test_pinned_R_parity_all_channels_and_segmentation():
  seen = set()
  records = golden_records()
  assert len(records) == 3010
  for row in records:
    x, expected = row['input'], row['expected']
    actual = indel89.classify_event(x['kind'], x['change'], x['slice5'], x['slice3'], x['ref'], x['alt'])
    assert (actual.channel or '') == expected['channel'], x
    for field in ['unit', 'unit_length', 'internal_reps', 'spacer_length',
                  'prime3_reps', 'original_reps', 'mh_length']:
      assert str(actual.features[field]) == expected[field], (x, field)
    if actual.channel:
      seen.add(actual.channel)
    if x['group'] != 'synthetic':
      assert actual.channel == x['group'], x
  assert seen == indel89.CHANNEL_SET


def test_vcf_adapter_coordinates_normalization_and_reverse_strand():
  r = indel89.classify_variant(variant(), reference())
  assert r.channel == 'C[Del(T):R(8,9)]G'
  assert r.features['original_reps'] == 8
  # Same event described on the reverse complement, re-left-aligned.
  seq = reference()['1']
  rc = indel89.reverse_complement(seq)
  anchor_pos = len(seq) - (201 + 8)
  ref = rc[anchor_pos - 1:anchor_pos + 1]
  reverse = indel89.classify_variant(variant(ref, ref[0], anchor_pos), {'1': rc})
  assert reverse.channel == r.channel


def test_public_hg38_reference_preparation_and_R_classification():
  with gzip.open(FIXTURES/'hg38_golden.json.gz','rt') as f:
    fixture=json.load(f)
  assert len(fixture['records']) == 960
  sequence=fixture['sequence']
  for row in fixture['records']:
    x,expected=row['input'],row['expected']
    v=variant(x['REF'],x['ALT'],int(x['position']),x['chr'])
    result=indel89.classify_variant(v,{'1':sequence})
    assert (result.channel or '') == expected['channel'],x
    if result.features:
      for key in ['unit','unit_length','internal_reps','spacer_length','prime3_reps','original_reps','mh_length']:
        assert str(result.features[key]) == expected[key],(x,key)


@pytest.mark.parametrize('mutation,reason', [
  (dict(CHROM='GL0001'), 'noncanonical_contig'),
  (dict(ALT=['C','CG']), 'multiallelic'),
  (dict(ALT=['<DEL>']), 'unsupported_allele'),
  (dict(REF='CA'), 'ref_mismatch'),
  (dict(POS=1,REF='AC',ALT=['A']), 'insufficient_context'),
  (dict(POS=202,REF='TT',ALT=['T']), 'not_left_aligned'),
  (dict(REF='CTT',ALT=['CT']), 'not_parsimonious'),
  (dict(REF='CT',ALT=['CG']), 'not_indel'),
])
def test_explicit_rejections(mutation, reason):
  v=variant()
  for key,value in mutation.items():
    setattr(v,key,value)
  assert indel89.classify_variant(v,reference()).reason == reason


def test_filter_boundaries_and_complex_definition():
  for n in [99,100,101]:
    r=indel89.classify_event('I','ACGT'*(n//4)+'ACGT'[:n%4],'G','TAGC'*100,ref='G',alt='G'+'ACGT'*(n//4)+'ACGT'[:n%4])
    assert (r.reason == 'length_gt100') == (n > 100)
  assert indel89.classify_event('D','T','C','T'*9+'G',ref='CT',alt='C').reason == 'repeat_ge10'
  assert indel89.classify_event('I','T','C','G',ref='T',alt='TT').reason == 'homopolymer_allele'
  seq = 'ACGT'*50+'GATTCACCTA'+'ACGT'*100
  assert indel89.classify_variant(variant('GATTCACCTA','GCTCCACCT',201),{'1':seq}).channel == 'Complex'
  assert indel89.classify_variant(variant('AC','GT',1),{'1':seq}).reason == 'unanchored_or_mnv'
  assert indel89.classify_variant(variant('GAT','CA',201),{'1':seq}).channel == 'Complex'
  assert indel89.classify_variant(variant('GATTC','GCTCA',201),{'1':seq}).channel == 'Complex'


def test_count_multi_filter_qc_zero_rows_weights_and_legacy_dispatch():
  v = variant(); v.INFO={'W':0.5}
  out=io.StringIO()
  r=count.count(io.StringIO(''), [v], out=out, chroms=reference(),
                just_indels=True, weight='W', indel_taxonomy='koh2025-89')
  rows=list(csv.DictReader(io.StringIO(out.getvalue()),delimiter='\t'))
  assert [x['Variation'] for x in rows] == list(indel89.CHANNELS)
  assert sum(float(x['Count']) for x in rows)==0.5
  assert sum(float(x['Probability']) for x in rows)==1
  assert r['qc']['accepted']==1 and r['qc']['accepted_weight']==0.5
  outputs=[io.StringIO(),io.StringIO()]
  r=count.multi_count(io.StringIO(''),[v],outs=outputs,chroms=reference(),
      variant_filters=[lambda reader,x:True,lambda reader,x:False],
      just_indels=True,indel_taxonomy='koh2025-89')
  assert r['all_totals']==[1,0]
  assert r['all_qc'][1]['filtered_records']==1
  assert len(outputs[1].getvalue().splitlines())==90
  # Legacy path still emits ID83, with its original repeat count convention.
  old=count.count(io.StringIO(''),[v],chroms=reference(),indels=True,just_indels=True)
  assert old['counts']=={'DEL_T_1_5+':1}
  with pytest.raises(ValueError,match='requires'):
    count.count(io.StringIO(''),[],indel_taxonomy='koh2025-89')


def test_qc_conservation_and_unknown_contig_after_missing_reference():
  r=count.count(io.StringIO(''), [variant(),variant(chrom='chrUn_1'),variant(chrom='2')],
                chroms=reference(),just_indels=True,indel_taxonomy='koh2025-89')
  assert r['qc']['candidates']==3
  assert r['qc']['accepted']==1 and r['qc']['rejected']==2
  assert r['qc']['rejection_counts']=={'noncanonical_contig':1,'missing_contig':1}


def test_reference_matrices_fit_mixture_and_empty_catalogue():
  with reference_path().open() as f:
    names,matrix=read_matrix(f)
  assert len(names)==37
  with reference_path(True).open() as f:
    experimental,ematrix=read_matrix(f)
  assert len(experimental)==11 and 'Background' in experimental
  counts=matrix[:,0]*400+matrix[:,9]*600
  output=io.StringIO()
  with reference_path().open() as f:
    result=decompose(f,io.StringIO(table(counts)),output,metric='euclidean',solver='nnls')
  np.testing.assert_allclose(result['reconstructed_counts'],counts,atol=1e-5)
  assert result['status']=='ok'
  assert result['total_included']==pytest.approx(1000,abs=1e-5)
  with reference_path().open() as f:
    zero=decompose(f,io.StringIO(table([0]*89)),io.StringIO(),solver='nnls')
  assert zero['status']=='no_mutations' and zero['error'][0] is None
  assert sum(zero['signature_values'])==0
  assert all(v is None for v in compare_experimental([0]*89).values())
  assert compare_experimental(ematrix[:,0])['Background']==pytest.approx(1)


@pytest.mark.parametrize('bad', [table([0]*89).replace('Complex\t0','DEL_T_1_0\t0'),
  table([0]*89)+'Complex\t1\t0\n',table([0]*89).replace('Complex\t0','Complex\tnan'),
  table([0]*89).replace('Complex\t0','Complex\t-1')])
def test_fit_rejects_mismatched_duplicate_or_invalid_counts(bad):
  with reference_path().open() as f, pytest.raises(ValueError):
    decompose(f,io.StringIO(bad),None,solver='nnls')


def run_cli(module, *args, input=None):
  return subprocess.run([sys.executable,'-m','mutational_signature.'+module,*map(str,args)],
                        input=input,text=True,capture_output=True)


def test_cli_count_annotate_roundtrip_fit_and_plot(tmp_path):
  import cyvcf2
  fasta=tmp_path/'genome.fa'; fasta.write_text('>chr1\n'+reference()['1']+'\n')
  vcf=tmp_path/'in.vcf'; vcf.write_text('##fileformat=VCFv4.2\n##contig=<ID=chr1>\n##INFO=<ID=sig_context,Number=1,Type=String,Description="legacy">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t201\t.\tCT\tC\t.\tPASS\tsig_context=legacy\n')
  qc=tmp_path/'qc.json'
  c=run_cli('count','--genome',fasta,'--vcf',vcf,'--just_indels','--indel-taxonomy','koh2025-89','--indel-qc',qc)
  assert c.returncode==0,c.stderr
  assert json.loads(qc.read_text())['accepted']==1
  a=run_cli('annotate_context','--genome',fasta,'--vcf',vcf,'--sequence','0','--indel-taxonomy','koh2025-89')
  assert a.returncode==0,a.stderr
  annotated=tmp_path/'annotated.vcf'; annotated.write_text(a.stdout)
  record=next(iter(cyvcf2.VCF(str(annotated))))
  encoded=record.INFO.get('sig_context_ind89')
  assert ',' not in encoded
  assert indel89.decode_channel(encoded)=='C[Del(T):R(8,9)]G'
  assert record.INFO.get('sig_context')=='legacy'
  counts=tmp_path/'counts.tsv';counts.write_text(c.stdout)
  fit_json=tmp_path/'fit.json'
  d=run_cli('decompose','--signatures',reference_path(),'--counts',counts,'--solver','nnls','--metric','euclidean','--fit-json',fit_json)
  assert d.returncode==0,d.stderr
  assert json.loads(fit_json.read_text())['total']==1
  for empty in [False,True]:
    image=tmp_path/f'plot-{empty}.png'
    r=run_cli('plot_counts','--style','ind89','--normalize','--target',image,input=table([0]*89) if empty else c.stdout)
    assert r.returncode==0,r.stderr
    assert image.stat().st_size>1000


def test_cli_rejects_unsupported_maf_and_invalid_options():
  r=run_cli('count','--genome','none','--vcf','none','--maf_sample','x',
            '--indel-taxonomy','koh2025-89','--indels')
  assert r.returncode!=0 and 'MAF' in r.stderr


def test_channel_encoding_all_89_roundtrip():
  for channel in indel89.CHANNELS:
    assert indel89.decode_channel(indel89.encode_channel(channel))==channel


def test_reverse_taxonomy_mismatch_and_invalid_reference_weights():
  with pytest.raises(ValueError,match='matching'):
    decompose(io.StringIO('Sig\tDEL_T_1_0\nID1\t1\n'),io.StringIO(table([0]*89)),None)
  with reference_path().open() as f:
    text=f.read()
  lines=text.splitlines()
  header=lines[0].split('\t');header[-1]=header[-2]
  with pytest.raises(ValueError,match='unique'):
    read_matrix(io.StringIO('\t'.join(header)+'\n'+'\n'.join(lines[1:])))
  lines[1]=lines[1].replace('\t','\tnan\t',1)
  with pytest.raises(ValueError):
    read_matrix(io.StringIO('\n'.join(lines)))


def test_update_counts_direct_api_dispatch():
  from collections import defaultdict
  counts=defaultdict(float)
  qc=indel89.new_qc()
  count.update_counts(counts,variant(),None,reference(),False,True,True,
                      indel_taxonomy='koh2025-89',indel_qc=qc)
  assert counts=={'C[Del(T):R(8,9)]G':1}
  assert qc['accepted']==1


def test_annotate_replaces_own_fields_and_declares_transcript_header(tmp_path):
  import gzip
  from mutational_signature.annotate_context import annotate,vcf_writer
  import cyvcf2
  path=tmp_path/'input.vcf'
  encoded=indel89.encode_channel('Complex')
  path.write_text('##fileformat=VCFv4.2\n##contig=<ID=1>\n##INFO=<ID=sig_context_ind89,Number=1,Type=String,Description="prior">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t201\t.\tCT\tC\t.\tPASS\tsig_context_ind89='+encoded+'\n')
  tx=tmp_path/'transcripts.tsv.gz'
  with gzip.open(tx,'wt') as f:
    f.write('chrom\tstrand\ttxStart\ttxEnd\tcdsStart\tcdsEnd\texonStarts\texonEnds\n1\t+\t190\t230\t190\t230\t190\t230\n')
  vcf=cyvcf2.VCF(str(path));output=io.StringIO()
  qc=annotate(io.StringIO(''),vcf,vcf_writer(output),chroms=reference(),
              sequence=0,transcripts_fn=str(tx),indel_taxonomy='koh2025-89')
  assert qc['accepted']==1
  assert 'ID=tx_strand' in output.getvalue()
  path2=tmp_path/'output.vcf';path2.write_text(output.getvalue())
  record=next(iter(cyvcf2.VCF(str(path2))))
  assert indel89.decode_channel(record.INFO.get('sig_context_ind89'))=='C[Del(T):R(8,9)]G'


def test_multi_count_without_output_and_invalid_weights():
  r=count.multi_count(io.StringIO(''),[variant()],chroms=reference(),
                      just_indels=True,indel_taxonomy='koh2025-89')
  assert r['all_totals']==[1]
  for weight in [None,float('nan'),-1]:
    v=variant();v.INFO['W']=weight
    with pytest.raises(ValueError,match='weight'):
      count.count(io.StringIO(''),[v],chroms=reference(),just_indels=True,
                  weight='W',indel_taxonomy='koh2025-89')
