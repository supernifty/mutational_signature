#!/usr/bin/env python3
"""Re-run the archived R oracle against checked-in synthetic golden fixtures."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess


def main():
  parser=argparse.ArgumentParser(description=__doc__)
  parser.add_argument('--source-dir',type=Path,required=True,
                      help='extracted Zenodo 14906117 release root')
  parser.add_argument('--work-dir',type=Path,default=Path('tmp/codex/indel89-verify'))
  args=parser.parse_args()
  root=Path(__file__).resolve().parents[1]
  with gzip.open(root/'tests/fixtures/indel89/r_golden.json.gz','rt') as f:
    fixtures=json.load(f)
  args.work_dir.mkdir(parents=True,exist_ok=True)
  input_path=args.work_dir/'input.tsv'
  output_path=args.work_dir/'output.tsv'
  with input_path.open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(fixtures[0]['input']),delimiter='\t')
    writer.writeheader()
    writer.writerows(row['input'] for row in fixtures)
  temp=args.work_dir/'r-tmp'
  temp.mkdir(exist_ok=True)
  env=dict(os.environ,TMPDIR=str(temp.resolve()))
  subprocess.run(['Rscript',str(root/'scripts/verify_indel89.R'),str(args.source_dir),
                  str(input_path),str(output_path)],env=env,check=True)
  with output_path.open() as f:
    actual=list(csv.DictReader(f,delimiter='\t'))
  expected=[row['expected'] for row in fixtures]
  if actual!=expected:
    raise SystemExit('R output differs from golden fixtures; inspect per-event differences')
  print(f'R oracle matched all {len(expected)} golden cases')


if __name__=='__main__':
  main()
