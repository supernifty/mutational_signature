#!/usr/bin/env python
'''
  fit observed context counts to a reference signature matrix
'''

import argparse
import collections
import itertools
import io
import json
import logging
import math
import random
import sys

import numpy as np
import scipy.optimize
import scipy.special

def normalise_signature_context(context, strand=False):
  if '>' in context or (strand and len(context) != 5 or not strand and len(context) != 4):
    return context
  if strand:
    return '{}{}{}>{}{}'.format(context[0], context[1], context[3], context[2], context[4])
  return '{}{}{}>{}'.format(context[0], context[1], context[3], context[2])

def read_signature_matrix(signatures_fh, strand=False):
  names = []
  rows = []
  first = True
  signature_classes = []
  for line in signatures_fh:
    if line.startswith('#') or line.strip() == '':
      continue
    fields = line.strip('\n\r').split('\t')
    if first:
      first = False
      signature_classes = [normalise_signature_context(f, strand) for f in fields[1:]]
      logging.debug('%i signature classes: %s...', len(signature_classes), signature_classes[:3])
      continue
    names.append(fields[0])
    rows.append([float(x) for x in fields[1:]])

  if first:
    raise ValueError('no signature definitions found')

  return {
    'signature_names': np.array(names),
    'contexts': signature_classes,
    'matrix': np.transpose(np.array(rows, dtype=float)),
  }

def read_counts_vector(counts_fh, signature_classes, strand=False, counts_column='Count', strict=False):
  b = [0] * len(signature_classes)
  header = None
  total_count = 0
  seen_contexts = set()
  signature_index = {c: i for i, c in enumerate(signature_classes)}

  for line in counts_fh:
    if line.startswith('#') or line.strip() == '':
      continue
    if header is None:
      header = line.strip('\n').split('\t')
      if counts_column not in header:
        raise ValueError('counts column {} not found'.format(counts_column))
      continue
    fields = line.strip('\n').split('\t')
    if strand and len(fields) > 4:
      for signature, value in (('{}T'.format(fields[0]), fields[3]), ('{}U'.format(fields[0]), fields[4])):
        value = float(value)
        if signature not in signature_index:
          if strict and value != 0:
            raise ValueError('count context {} not in signature definitions'.format(signature))
          logging.debug('context %s not in signature definitions', signature)
          continue
        b[signature_index[signature]] = value
        total_count += value
        seen_contexts.add(signature)
    else:
      context = fields[0]
      value = float(fields[header.index(counts_column)])
      if context not in signature_index:
        if strict and value != 0:
          raise ValueError('count context {} not in signature definitions'.format(context))
        logging.debug('context %s not in signature definitions', context)
        continue
      b[signature_index[context]] = value
      total_count += value
      seen_contexts.add(context)

  if header is None:
    raise ValueError('no count table header found')

  return {
    'contexts': signature_classes,
    'counts': np.array(b, dtype=float),
    'total_count': total_count,
    'seen_contexts': seen_contexts,
  }

def make_distance(A, b, metric, with_composition=False):
  '''
    assess the current candidate - how close is Ax to b?
    A = signature definitions: mutation_types x signatures
    b = observed mutation frequencies: mutation_types x 1
    x = predicted exposures: signatures x 1
  '''

  def distance(x):
    return distance_and_composition(x)[0]

  def distance_and_composition(x):
    if metric == 'euclidean':
      return euclidean(x)
    if metric == 'cosine':
      return cosine(x)
    if metric == 'l1':
      return l1(x)
    if metric == 'kl':
      return kl(x)
    raise ValueError('Unknown metric {}'.format(metric))

  def euclidean(x):
    estimate = np.dot(A, x / sum(x))

    # squared error on each term (return this for least_squares)
    residual_term = [math.pow(estimate[i] - b[i], 2) for i in range(len(b))]

    # total error
    error = math.sqrt(sum(residual_term))
    return (error, residual_term)

  def kl(x):
    estimate = np.dot(A, x) # 96-dimension vector of estimated context probability based on exposures (x)
    # b is the observed set of context probabilities based on observed variants

    # p = posterior (first parameter)
    # q = prior (second parameter)
    bnorm = b / sum(b)
    estimatenorm = estimate / sum(estimate)
    #logging.debug('kl obs is %s, est is %s', bnorm, estimate)
    kl_divergence = scipy.special.rel_entr(bnorm, estimatenorm)
    #distance = abs(sum(kl_divergence))
    distance = sum(kl_divergence) ** 2
    # higher divergence is further away
    return (distance, kl_divergence)

  def cosine(x):
    '''
      x is the current estimate of exposures
    '''
    estimate = np.dot(A, x)
    similarity = b.dot(estimate) / (np.linalg.norm(b) * np.linalg.norm(estimate))

    # contribution to error
    normalised_error = [abs(estimate[i] - b[i]) for i in range(len(b))]
    #normalised_error = normalised_error / np.linalg.norm(normalised_error)
    normalised_error = normalised_error / sum(normalised_error)

    return (-similarity, normalised_error)

  def l1(x):
    '''
      l1 difference
    '''
    estimate = np.dot(A, x / sum(x))

    # squared error on each term (return this for least_squares)
    residual_term = [abs(estimate[i] - b[i]) for i in range(len(b))]

    # total error
    error = sum(residual_term)
    return (error, residual_term)

  if with_composition:
    return distance_and_composition
  else:
    return distance

def context_difference(A, b, x):
  '''
    wrongness in context counts
    positive value means signature has overshot
  '''
  estimate = np.dot(A, x)
  return estimate - b

def grid_search(A, b, metric, max_sigs):
  if max_sigs is None:
    max_sigs = 3

  logging.info('grid_search with up to %i signatures', max_sigs)

  if max_sigs > 3:
    logging.warn('grid_search with more than 3 sigs can be slow')

  best = (None, 1e9)
  dist_fn = make_distance(A, b, metric)
  for sigs in range(1, max_sigs + 1):
    logging.debug('finding best with sig length %i', sigs)
    for tried, subsig in enumerate(itertools.combinations(range(0, A.shape[1]), sigs)): # all combinations of the specified number of sigs
      for weights in itertools.product(range(1, len(subsig) + 1), repeat=len(subsig)):
        candidate = [0] * A.shape[1]
        for idx, sig in enumerate(subsig):
          candidate[sig] = weights[idx]
        #candidate = [x / sum(candidate) for x in candidate]
        distance = dist_fn(np.array(candidate))
        if distance < best[1]:
          logging.debug('new best %f: %s', distance, candidate)
          best = (candidate, distance)
      if tried % 1000 == 0:
        logging.debug('tested %i...', tried)
  return np.array(best[0])

def basin_hopping_solver(A, b, metric, max_sigs):

  if max_sigs is not None:
    logging.warn('Ignoring max_sigs parameter')

  x0 = np.array([random.random() for _ in range(0, A.shape[1])])
  x0 = x0 / sum(x0) # normalize
 
  # solve with least squared (must use euclidean distance)
  #result = scipy.optimize.least_squares(make_distance(A, b), x0, bounds=(0.0, np.inf)).x
 
  # solve with basinhopping
  bounds=[(0.0, np.inf)] * len(x0)
  logging.debug('bounds: %s', bounds)
  minimizer_kwargs = dict(method="L-BFGS-B", bounds=bounds)
  result = scipy.optimize.basinhopping(make_distance(A, b, metric), x0, minimizer_kwargs=minimizer_kwargs, stepsize=5, T=5).x

  return result

def deterministic_solver(A, b, metric, max_sigs=None, rng=None):
  if max_sigs is not None:
    logging.warning('Ignoring max_sigs parameter')

  x0 = np.ones(A.shape[1], dtype=float)
  bounds = [(0.0, np.inf)] * A.shape[1]
  result = scipy.optimize.minimize(make_distance(A, b, metric), x0, method='L-BFGS-B', bounds=bounds)
  if not result.success:
    logging.warning('decomposition solver status: %s', result.message)
  return result.x

def fit_signature_matrix(A, b, names, metric='cosine', solver='basin', max_sigs=None):
  if sum(b) == 0:
    result = np.array([1.0 / len(names)] * len(names))
  else:
    if solver == 'basin':
      result = deterministic_solver(A, b, metric, max_sigs)
    elif solver == 'nnls':
      result = scipy.optimize.nnls(A, b)[0]
    elif solver == 'grid':
      result = grid_search(A, b, metric, max_sigs)
    else:
      raise ValueError('Unknown solver {}'.format(solver))

  total = sum(result)
  if total == 0:
    proportions = np.array([0.0] * len(result))
  else:
    proportions = np.array(result) / total

  if sum(b) == 0:
    error = (0.0, None)
  else:
    error = make_distance(A, b, metric, with_composition=True)(result)
  total_error = 1.0 + error[0] if metric == 'cosine' else error[0]

  return {
    'signature_names': np.array(names),
    'signature_values': np.array(result),
    'signature_proportions': proportions,
    'total': total,
    'error': (total_error, error[1]),
    'status': 'ok',
  }


def decompose(signatures_fh, counts_fh, out, metric='cosine', seed=None, evaluate=None, solver='basin', max_sigs=None, context_cutoff=1e6, error_contribution=False, strand=False, counts_column='Count'):
  text = signatures_fh.read()
  from mutational_signature.indel89_channels import CHANNEL_SET
  header = text.splitlines()[0].split('\t')[1:] if text.strip() else []
  if any(c in CHANNEL_SET or 'Ins(' in c or 'Del(' in c for c in header):
    if strand or evaluate is not None or context_cutoff != 1e6:
      raise ValueError('ID89 does not support strand, evaluate or context_cutoff')
    from mutational_signature.indel89_fit import decompose as decompose89
    return decompose89(io.StringIO(text), counts_fh, out, metric, solver,
                       max_sigs, counts_column, error_contribution)
  counts_text = counts_fh.read()
  if any(line.split('\t')[0] in CHANNEL_SET for line in counts_text.splitlines()[1:]):
    raise ValueError('ID89 counts require a matching 89-channel reference matrix')
  counts_fh = io.StringIO(counts_text)
  signatures_fh = io.StringIO(text)
  logging.debug('starting...')

  if seed is not None:
    logging.info('setting random seed to %i', seed)
    random.seed(seed)

  # make array of signatures (A = sigs x classes)
  names = []
  first = True
  exclude_map = collections.defaultdict(set)
  for line in signatures_fh:
    fields = line.strip('\n\r').split('\t')
    if first:
      first = False
      if '>' in fields[1] or (strand and len(fields[1]) != 5 or not strand and len(fields[1]) != 4):
        signature_classes = fields[1:]
      else: # convert from abcd -> abd>c
        if strand:
          signature_classes = ['{}{}{}>{}{}'.format(f[0], f[1], f[3], f[2], f[4]) for f in fields[1:]]
        else:
          signature_classes = ['{}{}{}>{}'.format(f[0], f[1], f[3], f[2]) for f in fields[1:]]
      logging.debug('%i signature classes: %s...', len(signature_classes), signature_classes[:3])
      A = np.empty((0, len(signature_classes)), float)
      continue

    # list of signatures to potentially exclude
    row = [float(x) for x in fields[1:]]
    for row_id, row_val in enumerate(row):
      if row_val > context_cutoff:
        logging.debug('potentially excluding signature %i if %s is empty because contribution is %s', len(names) + 1, signature_classes[row_id], fields[1 + row_id])
        exclude_map[signature_classes[row_id]].add(len(names))

    names.append(fields[0])
    A = np.vstack([A, row]) # 30x96 -> each row is a set of context values

  if first: # no records
    logging.fatal('no signature definitions found')

  A = np.transpose(A) # -> each row is a signature

  # make target (b = observed_classes)
  b = [0] * len(signature_classes) # i.e. 96

  # read the counts
  # Variation Count Probability CodingTx NonCodingTx TxP   CodingExon NonCodingExon   ExonP
  # ACA>A     3     0.001       1        2           1.000 0          1               1.000
  first = True
  header = None
  total_count = 0
  excluded_signatures = set()

  for idx, line in enumerate(counts_fh):
    if first:
      first = False
      header = line.strip('\n').split('\t')
      continue
    if line.startswith('#'):
      continue
    fields = line.strip('\n').split('\t')
    if strand and len(fields) > 4:
      # transcribed
      signature = '{}T'.format(fields[0])
      value = float(fields[3])
      if signature not in signature_classes:
        logging.debug('context %s not in signature definitions', signature)
        continue
      signature_index = signature_classes.index(signature)
      b[signature_index] = value # counts
      total_count += float(value)
      
      # untranscribed
      signature = '{}U'.format(fields[0])
      value = float(fields[4])
      signature_index = signature_classes.index(signature)
      b[signature_index] = value # counts
      total_count += float(value)
    else:
      if fields[0] not in signature_classes:
        logging.debug('context %s not in signature definitions', fields[0])
        continue
      signature_index = signature_classes.index(fields[0])
      b[signature_index] = float(fields[header.index(counts_column)]) # counts
      #b[signature_index] = float(fields[2]) # percentage
      total_count += float(fields[header.index(counts_column)])

    # check for excluded signatures
    if float(fields[1]) == 0:
      if len(exclude_map[fields[0]]) > 0:
        logging.debug('excluding %s because %s is not present and has proportion >%.2f', ' '.join([names[x] for x in exclude_map[fields[0]]]), fields[0], context_cutoff)
      [excluded_signatures.add(x) for x in exclude_map[fields[0]]]

  if len(excluded_signatures) > 0:
    logging.info('signatures to exclude: %s', ' '.join([names[x] for x in sorted(list(excluded_signatures))]))
    all_names = np.copy(names)
    names = np.delete(names, list(excluded_signatures), axis=0)
    A = np.delete(A, list(excluded_signatures), axis=1)
  else:
    all_names = names

  # find x for Ax = b, x > 0 x = exposure to signature
  b = np.array(b)

  if evaluate is None: # find a solution
    logging.debug('finding signatures...')

    # if no counts, return equal signature probabilities
    if sum(b) == 0:
      result = [1.0/len(names)] * len(names)
    else:
      if solver == 'basin':
        solver = basin_hopping_solver
      elif solver == 'grid':
        solver = grid_search

      result = solver(A, b, metric, max_sigs)

  else: # use provided solution
    logging.debug('evaluating signatures...')
    result = [0] * len(names)
    for line in open(args.evaluate, 'r'):
      fields = line.strip('\n').split('\t')
      if fields[0] in names:
        result[names.index(fields[0])] = float(fields[1])
      else:
        logging.info('skipped %s', line.strip('\n'))
    result = np.array(result)

  # write signature exposure
  total = sum(result)

  #sorted_indices = sorted(range(len(result)), key=lambda k: result[k])
  #for i in reversed(sorted_indices):
  #  sys.stdout.write('{}\t{:.3f}\n'.format(names[i], result[i] / total))
  
  # expand result
  if len(all_names) > len(names):
    all_result = [0] * len(all_names)
    for i in range(len(names)):
      value = result[i]
      name = names[i]
      all_index = list(all_names).index(name)
      all_result[all_index] = value
  else:
    all_names = names
    all_result = result

  if out is not None:
    # sort by name
    for i in sorted(range(len(all_result)), key=lambda k: all_names[k]):
      out.write('{}\t{:.3f}\n'.format(all_names[i], all_result[i] / total))

    out.write('Mutations\t{}\n'.format(total_count))

  # compare reconstruction
  for m in ('euclidean', 'cosine', 'l1', 'kl'):
    if sum(b) == 0:
      error = (0.0, None)
    else:
      error = make_distance(A, b, m, with_composition=True)(result)
    logging.info('%s error:\t%.5f', m, error[0])

    if m == 'cosine':
      total_error = 1.0 + error[0]
    else:
      total_error = error[0]
    if out is not None:
      if metric == m: # our chosen error metric
        out.write('Error\t{:.3f}\n'.format(total_error))
        if error_contribution:
          for context_name, error_contribution, difference in zip(signature_classes, error[1], context_difference(A, b, result)):
            # context \t error % \t number of mutations
            out.write('Error {}\t{:.3f}\t{:.1f}\n'.format(context_name, error_contribution, difference))
      out.write('Error_{}\t{:.3f}\n'.format(m, total_error))
    if metric == m: # our chosen error metric
      target_error = (total_error, error[1])

  return {'signature_names': all_names, 'signature_values': all_result, 'total': total, 'error': target_error, 'total_included': total_count}

if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='Decompose context counts into reference signature exposures')
  parser.add_argument('--fit-json', help='ID89 reconstruction, residuals and fit metadata JSON')
  parser.add_argument('--signatures', required=True, help='mutational signatures e.g. cosmic')
  parser.add_argument('--counts', required=True, help='counts file')
  parser.add_argument('--metric', required=False, default='cosine', help='metric: cosine, euclidean, kl or l1') # kl=kullback-leibler todo: add hellinger
  parser.add_argument('--solver', required=False, default='basin', help='solver. basin, grid; ID89 also supports nnls')
  parser.add_argument('--max_sigs', required=False, type=int, help='maximum number of sigs to use')
  parser.add_argument('--context_cutoff', required=False, type=float, default=1e6, help='exclude signatures with contexts above this percent that are not represented in the sample') # deconstructSigs = 0.2
  parser.add_argument('--error_contribution', action='store_true', help='show contribution of each context to error')
  parser.add_argument('--seed', required=False, type=int, help='random number seed for reproducibility')
  parser.add_argument('--evaluate', required=False, help='evaluate a mutational profile instead of calculating')
  parser.add_argument('--strand', action='store_true', help='strand based signatures')
  parser.add_argument('--count_column', required=False, default='Count', help='specify column containing counts')
  parser.add_argument('--verbose', action='store_true', help='more logging')
  args = parser.parse_args()
  if args.verbose:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.DEBUG)
  else:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.INFO)

  result = decompose(open(args.signatures, 'r'), open(args.counts, 'r'), sys.stdout, args.metric, args.seed, args.evaluate, args.solver, args.max_sigs, args.context_cutoff, args.error_contribution, args.strand, args.count_column)

  if args.fit_json:
    if result.get('taxonomy') != 'koh2025-89':
      parser.error('--fit-json currently requires ID89 references')
    with open(args.fit_json, 'w') as f:
      json.dump(result, f, indent=2)
      f.write('\n')
