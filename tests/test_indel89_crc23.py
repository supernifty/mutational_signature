import csv
import json
from mutational_signature.indel89_fit import reference_path,read_matrix


def test_crc23_is_unchanged_valid_consensus_subset():
  with reference_path().open() as f:
    original=list(csv.reader(f,delimiter='\t'))
  with reference_path(crc=True).open() as f:
    selected=list(csv.reader(f,delimiter='\t'))
  assert selected[0]==original[0]
  assert len(selected)==24
  lookup={r[0]:r for r in original[1:]}
  assert all(row==lookup[row[0]] for row in selected[1:])
  with reference_path(crc=True).open() as f:
    names,matrix=read_matrix(f)
  assert matrix.shape==(89,23)
  assert set(names)==set('InD1 InD2a InD4a InD5 InD6 InD7 InD8 InD9b InD10 InD11 InD12 InD14 InD15 InD16a InD18 InD19 InD20 InD23 InD24 InD26 InD27 InD28 InD29'.split())
  metadata=json.loads(reference_path(crc=True).with_name('koh2025_ind89_crc23_provenance.json').read_text())
  assert metadata['crc_tissue_profiles']==25
  assert metadata['signature_names']==names
