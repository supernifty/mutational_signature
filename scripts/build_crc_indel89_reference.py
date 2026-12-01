#!/usr/bin/env python3
"""Build the 23 CRC-associated consensus InD references from Koh Table 11."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def sha256(path):
  return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def crc_mapping(workbook):
  ns={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
  with ZipFile(workbook) as z:
    strings=[''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('m:si',ns)]
    rows=[]
    for row in ET.fromstring(z.read('xl/worksheets/sheet11.xml')).findall('m:sheetData/m:row',ns):
      cells=[strings[int(c.findtext('m:v',namespaces=ns))] if c.attrib.get('t')=='s'
             else c.findtext('m:v',default='',namespaces=ns)
             for c in row if c.find('m:v',ns) is not None]
      rows.append(cells)
  # The workbook omits the header cell for the tissue-profile name. Its 37
  # consensus headers start in A, while data weights start in B. Align by
  # position after removing the first data field, not by Excel column letter.
  header=rows[1]
  if len(header)!=37 or len(set(header))!=37:
    raise ValueError('unexpected Table 11 consensus header')
  mapping=[]
  for row in rows[2:]:
    if row and row[0].startswith('pgel_Colorectal.'):
      if len(row)!=len(header)+1:
        raise ValueError('unexpected CRC mapping width')
      weights=list(map(float,row[1:]))
      selected=[name for name,value in zip(header,weights) if value==1]
      if len(selected)!=1 or sum(weights)!=1:
        raise ValueError('CRC mapping must be one-hot')
      mapping.append((row[0],selected[0]))
  if len(mapping)!=25 or len({v for _,v in mapping})!=23:
    raise ValueError('expected 25 CRC profiles mapping to 23 consensus signatures')
  return mapping


def build(workbook, reference, output, mapping_output, metadata_output):
  mapping=crc_mapping(workbook)
  selected={v for _,v in mapping}
  with Path(reference).open() as f:
    rows=list(csv.reader(f,delimiter='\t'))
  result=[rows[0]]+[row for row in rows[1:] if row[0] in selected]
  if len(result)!=24 or len(result[0])!=90 or {r[0] for r in result[1:]}!=selected:
    raise ValueError('reference does not contain exactly the selected 23 definitions')
  with Path(output).open('w') as f:
    writer=csv.writer(f,delimiter='\t',lineterminator='\n');writer.writerows(result)
  with Path(mapping_output).open('w') as f:
    writer=csv.writer(f,delimiter='\t',lineterminator='\n')
    writer.writerow(['crc_tissue_profile','consensus_signature']);writer.writerows(mapping)
  meta=dict(reference_type='CRC-associated subset of pan-cancer consensus definitions',
            paper='https://doi.org/10.1038/s41588-025-02152-y',licence='CC-BY-4.0',
            mapping_table=11,definition_table=10,crc_tissue_profiles=25,
            signature_names=[r[0] for r in result[1:]],channels=89,
            source_workbook_sha256=sha256(workbook),parent_reference_sha256=sha256(reference),
            reference_sha256=sha256(output),mapping_sha256=sha256(mapping_output),
            transformations='Selected unchanged consensus rows; no averaging, retraining or renormalization',
            limitation='Not the 25 CRC tissue profiles or the FitMS tissue-specific fitting workflow')
  Path(metadata_output).write_text(json.dumps(meta,indent=2)+'\n')
  return meta


def main():
  parser=argparse.ArgumentParser(description=__doc__)
  for name in ['workbook','reference','output','mapping-output','metadata-output']:
    parser.add_argument('--'+name,type=Path,required=True)
  args=parser.parse_args()
  meta=build(args.workbook,args.reference,args.output,args.mapping_output,args.metadata_output)
  print('Generated',len(meta['signature_names']),'CRC consensus definitions across 89 channels')


if __name__=='__main__':
  main()
