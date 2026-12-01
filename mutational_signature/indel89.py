"""Koh et al. 2025 InDel segmentation and 89-channel classification.

Algorithm ported from indelsig.tools.lib (MIT); attribution and pinned sources
are in data/koh2025_provenance.json. No R dependency is needed at runtime.
"""
from dataclasses import dataclass, field
import math
from urllib.parse import quote, unquote

from .indel89_channels import CHANNELS, CHANNEL_SET

SOURCE_REVISION = '4e665b0d356c1b886c38392edd9a6a426f5f6f18'
FILTER_PROFILE = 'koh2025-highspecific'
CANONICAL_CONTIGS = frozenset([str(i) for i in range(1, 23)] + ['X', 'Y'])
_COMPLEMENT = str.maketrans('ACGT', 'TGCA')


@dataclass
class Classification:
  channel: str | None = None
  reason: str | None = None
  features: dict = field(default_factory=dict)


def reverse_complement(sequence):
  return sequence.translate(_COMPLEMENT)[::-1]


def encode_channel(channel):
  """Percent-encode VCF INFO delimiters (notably commas)."""
  if channel not in CHANNEL_SET:
    raise ValueError('unknown ID89 channel')
  return quote(channel, safe='')


def decode_channel(value):
  channel = unquote(value)
  if channel not in CHANNEL_SET:
    raise ValueError('unknown encoded ID89 channel')
  return channel


def _coverage(unit, sequence):
  end = 0
  while sequence.startswith(unit, end):
    end += len(unit)
  return end


def segment(change, context):
  """Select by downstream coverage, internal coverage, spacer, unit length."""
  if not change or set(change + context) - set('ACGT'):
    raise ValueError('segmentation requires nonempty ACGT event and ACGT context')
  candidates = []
  for length in range(1, len(change) + 1):
    unit = change[:length]
    internal = _coverage(unit, change[length:])
    downstream = _coverage(unit, context)
    spacer_length = len(change) - length - internal
    candidates.append(((-downstream, -internal, spacer_length, length), internal, downstream))
  key, internal, downstream = min(candidates)
  length = key[3]
  return dict(unit=change[:length], unit_length=length,
              internal_rep=change[length:length + internal], internal_reps=internal // length,
              spacer=change[length + internal:], spacer_length=key[2],
              prime3_rep=context[:downstream], prime3_reps=downstream // length,
              internal_coverage=length + internal)


def classify_event(kind, change, slice5, slice3, ref='', alt=''):
  """Classify prepared sequence contexts. kind is I, D or DI.

  This lower-level API is also used by the pinned R comparison harness. VCF
  users should use classify_variant(), which enforces normalization and REF.
  """
  if kind not in ('I', 'D', 'DI'):
    raise ValueError('event type must be I, D or DI')
  if not change or not slice5 or not slice3:
    return Classification(reason='insufficient_context')
  if set(change + slice5 + slice3 + ref + alt) - set('ACGT'):
    return Classification(reason='ambiguous_sequence')
  f = segment(change, slice3)
  length = len(change)
  p, spacer, u = f['prime3_reps'], f['spacer_length'], f['unit_length']
  r = p if kind == 'I' or spacer else f['internal_reps'] + 1 + p
  mh_length = min(length - spacer, len(f['prime3_rep']))
  f.update(event_type=kind, event_length=length, change=change, original_reps=r,
           mh_length=mh_length)
  # R's $mh partially matches $mh_length. There is no separate mh column in
  # the archived preparation output. Keep that behavior explicit in Python.
  if kind == 'DI':
    f['event_length'] = len(ref) if ref else length
  if f['event_length'] > 100:
    return Classification(reason='length_gt100', features=f)
  repeat_class = length == 1 or (spacer == 0 and (p >= 2 if kind == 'I' else p > 0))
  if kind != 'DI' and repeat_class and r >= 10:
    return Classification(reason='repeat_ge10', features=f)
  if ref in ('AA', 'TT', 'CC', 'GG') or alt in ('AA', 'TT', 'CC', 'GG'):
    return Classification(reason='homopolymer_allele', features=f)
  if kind == 'DI':
    return Classification('Complex', features=f)
  event = 'Ins' if kind == 'I' else 'Del'
  if length == 1:
    base = change
    left, right = slice5[-1], slice3[p:p + 1]
    if not right:
      return Classification(reason='insufficient_context', features=f)
    if base in 'AG':
      base = reverse_complement(base)
      left, right = reverse_complement(right), reverse_complement(left)
    f.update(change_pyr=base, rep_slice5=left, rep_slice3=right)
    if base == 'T':
      if left not in 'ACG' or right not in 'ACG':
        return Classification(reason='not_left_aligned', features=f)
      low = 0 if kind == 'I' else 1
      band = f'({low},4)' if r <= 4 else '(5,7)' if r <= 7 else '(8,9)'
      channel = f'{left}[{event}(T):R{band}]{right}'
    elif kind == 'I':
      if p == 0 and left == 'A' and right in 'AT':
        channel = f'A[Ins(C):R0]{right}'
      else:
        band = '(0,3)' if p <= 3 else '(4,6)' if p <= 6 else '(7,9)'
        channel = f'Ins(C):R{band}'
    elif r >= 6:
      channel = 'Del(C):R(6,9)'
    elif right == 'G':
      channel = '[Del(C):R(1,5)]G'
    else:
      band = str(r) if r <= 3 else '(4,5)'
      channel = f'[Del(C):R{band}]{right}'
  elif kind == 'I':
    if spacer == 0 and p >= 2:
      channel = 'Ins(2,):R(2,4)' if p <= 4 else 'Ins(2,):R(5,9)'
    else:
      band = '(2,4)' if length < 5 else '(5,)'
      channel = f'Ins{band}:R{1 if spacer == 0 and p == 1 else 0}'
  elif p == 0:
    channel = 'Del(2,4):R1' if length < 5 else 'Del(5,):R1'
  elif spacer == 0:
    if u <= 2:
      channel = 'Del(2,8):U(1,2):R(2,4)' if r < 5 else 'Del(2,):U(1,2):R(5,9)'
    else:
      channel = 'Del(3,):U(3,):R2' if r == 2 else 'Del(3,):U(3,):R(3,9)'
  elif length <= 5:
    channel = {1: 'Del(2,5):M1', 2: 'Del(3,5):M2'}.get(mh_length, 'Del(4,5):M(3,4)')
  else:
    channel = f'Del(6,):M{mh_length}' if mh_length < 4 else 'Del(6,):M(4,)'
  if channel not in CHANNEL_SET:
    raise ValueError(f'noncanonical ID89 assignment {channel}: {f}')
  return Classification(channel, features=f)


def canonical_contig(chrom):
  return chrom[3:] if chrom.startswith('chr') else chrom


def classify_variant(variant, chroms):
  """Classify one biallelic, anchored, parsimonious, left-aligned VCF record."""
  if len(variant.ALT) == 1 and variant.ALT[0] and len(variant.REF) == len(variant.ALT[0]) == 1:
    return Classification(reason='not_indel')
  chrom = canonical_contig(variant.CHROM)
  if chrom not in CANONICAL_CONTIGS:
    return Classification(reason='noncanonical_contig')
  if len(variant.ALT) != 1:
    return Classification(reason='multiallelic')
  ref, alt = variant.REF.upper(), (variant.ALT[0] or '').upper()
  if not ref or not alt or set(ref + alt) - set('ACGT'):
    return Classification(reason='unsupported_allele')
  if len(ref) == len(alt) == 1:
    return Classification(reason='not_indel')
  sequence = chroms.get(chrom, chroms.get('chr' + chrom))
  if sequence is None:
    return Classification(reason='missing_contig')
  pos = variant.POS
  if pos < 1 or pos + len(ref) - 1 > len(sequence):
    return Classification(reason='invalid_position')
  if sequence[pos - 1:pos - 1 + len(ref)].upper() != ref:
    return Classification(reason='ref_mismatch')
  if ref[0] != alt[0] and (len(ref) == len(alt) or min(len(ref), len(alt)) == 1):
    return Classification(reason='unanchored_or_mnv')
  if len(ref) > 1 and len(alt) > 1:
    if ref[-1] == alt[-1] or (ref[0] == alt[0] and ref[1] == alt[1]):
      return Classification(reason='not_parsimonious')
    if len(ref) == len(alt) == 2:
      return Classification(reason='not_indel')
    kind, change = 'DI', ref[1:]
  else:
    kind = 'I' if len(ref) == 1 else 'D'
    change = alt[1:] if kind == 'I' else ref[1:]
    if change[-1] == ref[0]:
      return Classification(reason='not_left_aligned')
  length = abs(len(ref) - len(alt))
  if (len(ref) if kind == 'DI' else length) > 100:
    return Classification(reason='length_gt100')
  start5 = pos - 2 * length - 60  # 1-based inclusive, same as R preparation
  end3 = pos + length + 2 * length + 60
  start3 = pos + (0 if kind == 'I' else length) + 1
  if start5 < 1 or end3 > len(sequence):
    return Classification(reason='insufficient_context')
  return classify_event(kind, change, sequence[start5 - 1:pos].upper(),
                        sequence[start3 - 1:end3].upper(), ref, alt)


def new_qc(reference=None):
  return dict(taxonomy='koh2025-89', filter_profile=FILTER_PROFILE,
              source_revision=SOURCE_REVISION, reference=reference,
              input_records=0, filtered_records=0, candidates=0, accepted=0,
              rejected=0, accepted_weight=0, rejection_counts={})


def record_result(qc, result, weight=1):
  if not math.isfinite(weight) or weight < 0:
    raise ValueError('mutation weight must be finite and nonnegative')
  if result.reason == 'not_indel':
    return
  qc['candidates'] += 1
  if result.channel:
    qc['accepted'] += 1
    qc['accepted_weight'] += weight
  else:
    qc['rejected'] += 1
    reason = result.reason
    qc['rejection_counts'][reason] = qc['rejection_counts'].get(reason, 0) + 1
