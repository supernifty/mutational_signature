"""Strict, descriptive fitting and experimental comparisons for ID89."""
import csv
from importlib.resources import files
import math

import numpy as np

from .indel89_channels import CHANNELS, CHANNEL_SET


def reference_path(experimental=False, crc=False):
  if experimental and crc:
    raise ValueError('choose experimental profiles or the CRC consensus subset')
  name = 'crc23' if crc else 'experimental' if experimental else 'consensus'
  return files('mutational_signature').joinpath('data', f'koh2025_ind89_{name}.tsv')


def read_matrix(handle):
  rows = list(csv.reader(handle, delimiter='\t'))
  if len(rows) < 2:
    raise ValueError('empty ID89 reference matrix')
  contexts = rows[0][1:]
  if len(contexts) != 89 or set(contexts) != CHANNEL_SET:
    raise ValueError('ID89 reference must contain exactly the 89 unique canonical channels')
  names = [r[0] for r in rows[1:]]
  if len(names) != len(set(names)):
    raise ValueError('duplicate signature names')
  try:
    matrix = np.array([[float(v) for v in r[1:]] for r in rows[1:]], dtype=float).T
  except (ValueError, TypeError) as exc:
    raise ValueError('invalid ID89 matrix values or row width') from exc
  if matrix.shape != (89, len(names)) or not np.isfinite(matrix).all() or (matrix < 0).any():
    raise ValueError('ID89 matrix requires finite nonnegative weights and consistent rows')
  if not np.allclose(matrix.sum(axis=0), 1, atol=1e-6, rtol=0):
    raise ValueError('ID89 reference columns must sum to one within 1e-6')
  matrix = matrix[[contexts.index(c) for c in CHANNELS], :]
  return names, matrix


def read_counts(handle, counts_column='Count'):
  reader = csv.DictReader(handle, delimiter='\t')
  if not reader.fieldnames or 'Variation' not in reader.fieldnames or counts_column not in reader.fieldnames:
    raise ValueError('ID89 table requires Variation and selected count column')
  values = {}
  for row in reader:
    channel = row['Variation']
    if channel not in CHANNEL_SET:
      raise ValueError(f'count context {channel} is not an ID89 channel')
    if channel in values:
      raise ValueError(f'duplicate count context {channel}')
    value = float(row[counts_column])
    if not math.isfinite(value) or value < 0:
      raise ValueError('ID89 counts must be finite and nonnegative')
    values[channel] = value
  if set(values) != CHANNEL_SET:
    raise ValueError('ID89 count table must contain all 89 canonical channels')
  return np.array([values[c] for c in CHANNELS])


def decompose(signatures_fh, counts_fh, out=None, metric='euclidean', solver='nnls',
              max_sigs=None, counts_column='Count', error_contribution=False):
  from .decompose import fit_signature_matrix
  names, matrix = read_matrix(signatures_fh)
  counts = read_counts(counts_fh, counts_column)
  total = float(counts.sum())
  if metric not in ('cosine', 'euclidean', 'l1', 'kl'):
    raise ValueError('unknown fit metric')
  if solver not in ('nnls', 'basin', 'grid'):
    raise ValueError('unknown fit solver')
  if solver == 'nnls' and max_sigs is not None:
    raise ValueError('nnls does not support max_sigs')
  if total:
    fit = fit_signature_matrix(matrix, counts / total, names, metric=metric,
                               solver=solver, max_sigs=max_sigs)
    proportions = fit['signature_proportions']
    if not np.isfinite(proportions).all() or proportions.sum() == 0:
      raise ValueError('ID89 solver did not produce a finite nonzero solution')
    reconstructed = matrix @ proportions * total
    residual = counts - reconstructed
    observed = counts / total
    estimate = reconstructed / total
    errors = dict(euclidean=float(np.linalg.norm(observed - estimate)),
                  l1=float(np.abs(observed - estimate).sum()),
                  cosine=float(1 - observed.dot(estimate) / (np.linalg.norm(observed) * np.linalg.norm(estimate))))
    from scipy.special import rel_entr
    errors['kl'] = float(rel_entr(observed, estimate).sum())
    status = 'ok'
  else:
    proportions = np.zeros(len(names))
    reconstructed = residual = np.zeros(89)
    errors = dict.fromkeys(('euclidean', 'l1', 'cosine', 'kl'))
    status = 'no_mutations'
  exposures = proportions * total
  result = dict(signature_names=names, signature_values=exposures.tolist(),
                signature_proportions=proportions.tolist(), contexts=list(CHANNELS),
                reconstructed_counts=reconstructed.tolist(), residual_counts=residual.tolist(),
                total=total, total_included=total, error=(errors[metric], None),
                errors=errors, status=status, taxonomy='koh2025-89', solver=solver,
                metric=metric, interpretation='descriptive fit; not a gene diagnosis or PRRDetect')
  if out is not None:
    for name, value in sorted(zip(names, proportions)):
      out.write(f'{name}\t{value:.9g}\n')
    out.write(f'Mutations\t{total:g}\nStatus\t{status}\n')
    for key in ['Error', *['Error_' + m for m in errors]]:
      value = errors[metric] if key == 'Error' else errors[key[6:]]
      out.write(f'{key}\t{value if value is not None else "NA"}\n')
    if error_contribution:
      for channel, value in zip(CHANNELS, residual):
        out.write(f'Residual {channel}\t{value:.9g}\n')
  return result


def compare_experimental(counts):
  """Descriptive cosine comparisons; no gene or clinical labels are assigned."""
  vector = np.asarray(counts, dtype=float)
  if vector.shape != (89,) or not np.isfinite(vector).all() or (vector < 0).any():
    raise ValueError('comparison requires 89 finite nonnegative counts in canonical order')
  with reference_path(experimental=True).open() as f:
    names, matrix = read_matrix(f)
  if not vector.sum():
    return {name: None for name in names}
  similarities = vector @ matrix / (np.linalg.norm(vector) * np.linalg.norm(matrix, axis=0))
  return dict(zip(names, map(float, similarities)))
