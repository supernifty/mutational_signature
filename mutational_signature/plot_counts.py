#!/usr/bin/env python
'''
  plot SBS, DBS, or indel contexts from a count table
'''

import argparse
import logging
import sys

import matplotlib
matplotlib.use('Agg')

import matplotlib.pyplot as plt
import matplotlib.patches

from pylab import rcParams

WIDTH=18
HEIGHT=6

rcParams['figure.figsize'] = WIDTH, HEIGHT

DBS_CONTEXTS = (
  'AC>CA', 'AC>CG', 'AC>CT', 'AC>GA', 'AC>GG', 'AC>GT', 'AC>TA', 'AC>TG', 'AC>TT',
  'AT>CA', 'AT>CC', 'AT>CG', 'AT>GA', 'AT>GC', 'AT>TA',
  'CC>AA', 'CC>AG', 'CC>AT', 'CC>GA', 'CC>GG', 'CC>GT', 'CC>TA', 'CC>TG', 'CC>TT',
  'CG>AT', 'CG>GC', 'CG>GT', 'CG>TA', 'CG>TC', 'CG>TT',
  'CT>AA', 'CT>AC', 'CT>AG', 'CT>GA', 'CT>GC', 'CT>GG', 'CT>TA', 'CT>TC', 'CT>TG',
  'GC>AA', 'GC>AG', 'GC>AT', 'GC>CA', 'GC>CG', 'GC>TA',
  'TA>AT', 'TA>CG', 'TA>CT', 'TA>GC', 'TA>GG', 'TA>GT',
  'TC>AA', 'TC>AG', 'TC>AT', 'TC>CA', 'TC>CG', 'TC>CT', 'TC>GA', 'TC>GG', 'TC>GT',
  'TG>AA', 'TG>AC', 'TG>AT', 'TG>CA', 'TG>CC', 'TG>CT', 'TG>GA', 'TG>GC', 'TG>GT',
  'TT>AA', 'TT>AC', 'TT>AG', 'TT>CA', 'TT>CC', 'TT>CG', 'TT>GA', 'TT>GC', 'TT>GG',
)

def plot(counts, target, style='sbs', name=None, dpi=72, title=None, normalize=False, fontsize=8, width=10, height=4, title_fontsize=10, ylim=None):
  if style == 'ind89':
    import csv
    from mutational_signature.indel89_fit import read_counts
    values = read_counts(counts)
    if normalize and values.sum():
      values = values / values.sum()
    return plot_signature_ind89(values, target, dpi=dpi, title=title or name,
                                normalized=normalize, ylim=ylim)
  logging.info('reading from stdin...')
  first = True
  vals = {}
  for line in counts:
    if first:
      first = False
      continue
    if line.count('\t') > 2: # 4+ fields
      v, count, probability, _ = line.strip('\n').split('\t', 3)
    elif line.count('\t') > 1: # 3 fields
      v, count, probability = line.strip('\n').split('\t')
    else: # 2 fields
      v, probability = line.strip('\n').split('\t')
    if style == 'sbs':
      if len(v) == 5 and v[3] == '>':
        variation = '{}>{} {}'.format(v[1], v[4], v[0:3])
        vals[variation] = float(probability)
      else:
        logging.debug('skipped {}\n'.format(v))
    elif style == 'id':
      if len(v) == 5 and v[3] == '>' or len(v) == 5 and v[2] == '>':
        logging.debug('skipped {}\n'.format(v))
      else:
        vals[v] = float(probability)
    elif style == 'dbs':
      if len(v) == 5 and v[2] == '>':
        variation = v
        vals[variation] = float(probability)
      else:
        logging.debug('skipped {}\n'.format(v))
    else:
      vals[v] = float(probability)

  if normalize:
    normed = {k: vals[k] / sum([vals[x] for x in vals]) for k in vals}
    vals = normed

  logging.debug('vals: %s', vals)
  sys.stderr.write('{} contexts\n'.format(len(vals)))
  if style == 'sbs':
    plot_signature(vals, target, name=name, dpi=dpi, title=title, fontsize=fontsize, figure_width=width, figure_height=height, title_fontsize=title_fontsize, ylim=ylim)
  elif style == 'id':
    plot_signature_ids(vals, target, name=name, dpi=dpi, title=title, fontsize=fontsize, figure_width=width, figure_height=height, title_fontsize=title_fontsize, ylim=ylim)
  elif style == 'dbs':
    plot_signature_dbs(vals, target, name=name, dpi=dpi, title=title, fontsize=fontsize, figure_width=width, figure_height=height, title_fontsize=title_fontsize, ylim=ylim)
  else:
    logging.warning('unrecognised plot type %s', style)

def plot_signature(vals, target, name=None, fontsize=14, figure_width=10, figure_height=4, dpi=72, title=None, title_fontsize=14, ylim=None):
  logging.debug('plotting with size %i x %i', figure_width, figure_height)
  #xs = sorted(vals.keys())
  xs = sorted(['{}>{} {}{}{}'.format(k[1], k[2], k[0], k[1], k[3]) for k in ['ACAA', 'ACAC', 'ACAG', 'ACAT', 'ACGA', 'ACGC', 'ACGG', 'ACGT', 'ACTA', 'ACTC', 'ACTG', 'ACTT', 'ATAA', 'ATAC', 'ATAG', 'ATAT', 'ATCA', 'ATCC', 'ATCG', 'ATCT', 'ATGA', 'ATGC', 'ATGG', 'ATGT', 'CCAA', 'CCAC', 'CCAG', 'CCAT', 'CCGA', 'CCGC', 'CCGG', 'CCGT', 'CCTA', 'CCTC', 'CCTG', 'CCTT', 'CTAA', 'CTAC', 'CTAG', 'CTAT', 'CTCA', 'CTCC', 'CTCG', 'CTCT', 'CTGA', 'CTGC', 'CTGG', 'CTGT', 'GCAA', 'GCAC', 'GCAG', 'GCAT', 'GCGA', 'GCGC', 'GCGG', 'GCGT', 'GCTA', 'GCTC', 'GCTG', 'GCTT', 'GTAA', 'GTAC', 'GTAG', 'GTAT', 'GTCA', 'GTCC', 'GTCG', 'GTCT', 'GTGA', 'GTGC', 'GTGG', 'GTGT', 'TCAA', 'TCAC', 'TCAG', 'TCAT', 'TCGA', 'TCGC', 'TCGG', 'TCGT', 'TCTA', 'TCTC', 'TCTG', 'TCTT', 'TTAA', 'TTAC', 'TTAG', 'TTAT', 'TTCA', 'TTCC', 'TTCG', 'TTCT', 'TTGA', 'TTGC', 'TTGG', 'TTGT']])
  ys = list([100 * vals.get(x, 0) for x in xs]) # convert to %

  color = ((0.2,0.7,0.9),)*16 + ((0.1,0.1,0.1),)*16 + ((0.8,0.2,0.2),)*16 + ((0.8,0.8,0.8),)*16 + ((0.6,0.8,0.4),)*16 + ((0.9,0.8,0.7),)*16
  color = list(color)

  if ylim is None:
    ylim = max(ys)
  width = len(xs)
  x = range(width)
  f,ax = plt.subplots(1, figsize=(figure_width, figure_height))
  bars = ax.bar(x, ys)
  for h in range(len(x)):
    bars[h].set_color(color[h])
  ax.set_xticks(x)
  ax.set_xticklabels([x.split(' ')[1] for x in xs], minor=False, rotation=90, fontsize=fontsize)
  plt.ylim(0, ylim)
  plt.xlim(-0.5, width)
  ax.tick_params(axis='y', which='major', labelsize=fontsize)

  ax2 = ax.twiny()
  ax2.set_xlim(ax.get_xlim())
  ax2.set_xticks([ width * (x/6.0 + 1/12.0) for x in range(6) ])
  ax2.set_xticklabels(['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G'], fontsize=title_fontsize)

  for x in range(1, 6):
    ax.axvline(x=x * 16 - 0.5, color='#e0e0e0')

  if name is not None:
    plt.annotate(name, xy=(0.01, 1-title_fontsize * 0.01), xycoords='axes fraction', fontsize=title_fontsize)

  ax.set_ylabel('Mutation probability (%)', fontsize=fontsize)
  ax.set_xlabel('Mutational Context', fontsize=fontsize)

  if title is not None:
    ax.set_title(title, fontsize=title_fontsize)

  plt.savefig(target, bbox_inches='tight', dpi=dpi)
  plt.close()

def plot_signature_dbs(vals, target, name=None, fontsize=14, figure_width=10, figure_height=4, dpi=72, title=None, title_fontsize=14, ylim=None):
  xs = DBS_CONTEXTS
  ys = [100 * vals.get(context, 0) for context in xs]

  groups = (
    ('AC', 9, '#03BDEF'), ('AT', 6, '#0366CC'), ('CC', 9, '#A2CF63'),
    ('CG', 6, '#016601'), ('CT', 9, '#FF9999'), ('GC', 6, '#E42926'),
    ('TA', 6, '#FFB266'), ('TC', 9, '#FF8001'), ('TG', 9, '#CC99FF'),
    ('TT', 9, '#4C0199'),
  )
  colors = [color for _, size, color in groups for _ in range(size)]

  if ylim is None:
    ylim = max(ys)
  width = len(xs)
  x = range(width)
  fig, ax = plt.subplots(1, figsize=(figure_width, figure_height))
  bars = ax.bar(x, ys)
  for bar, color in zip(bars, colors):
    bar.set_color(color)

  ax.set_xticks(x)
  ax.set_xticklabels(xs, minor=False, rotation=90, fontsize=fontsize)
  ax.tick_params(axis='y', which='major', labelsize=fontsize)
  ax.set_ylim(0, ylim)
  ax.set_xlim(-0.5, width - 0.5)
  ax.set_ylabel('Mutation probability (%)', fontsize=fontsize)
  ax.set_xlabel('Mutational Context', fontsize=fontsize)

  ax2 = ax.twiny()
  ax2.set_xlim(ax.get_xlim())
  starts = []
  offset = 0
  for label, size, _ in groups:
    starts.append((label, offset, size))
    offset += size
  ax2.set_xticks([start + (size - 1) / 2 for _, start, size in starts])
  ax2.set_xticklabels([label for label, _, _ in starts], fontsize=title_fontsize)

  offset = 0
  for _, size, _ in groups[:-1]:
    offset += size
    ax.axvline(x=offset - 0.5, color='#e0e0e0')

  if name is not None:
    plt.annotate(name, xy=(0.01, 1-title_fontsize * 0.01), xycoords='axes fraction', fontsize=title_fontsize)
  if title is not None:
    ax.set_title(title, fontsize=title_fontsize)

  plt.savefig(target, bbox_inches='tight', dpi=dpi)
  plt.close()

def plot_signature_ids(vals, target, name=None, fontsize=14, figure_width=6, figure_height=2, dpi=72, title=None, title_fontsize=14, ylim=None):
  xs = sorted(vals.keys())

  contexts = ('DEL_C_1_0', 'DEL_C_1_1', 'DEL_C_1_2', 'DEL_C_1_3', 'DEL_C_1_4', 'DEL_C_1_5+', 
    'DEL_T_1_0', 'DEL_T_1_1', 'DEL_T_1_2', 'DEL_T_1_3', 'DEL_T_1_4', 'DEL_T_1_5+', 
    'INS_C_1_0', 'INS_C_1_1', 'INS_C_1_2', 'INS_C_1_3', 'INS_C_1_4', 'INS_C_1_5+', 
    'INS_T_1_0', 'INS_T_1_1', 'INS_T_1_2', 'INS_T_1_3', 'INS_T_1_4', 'INS_T_1_5+', 
    'DEL_repeats_2_0', 'DEL_repeats_2_1', 'DEL_repeats_2_2', 'DEL_repeats_2_3', 'DEL_repeats_2_4', 'DEL_repeats_2_5+', 'DEL_repeats_3_0', 'DEL_repeats_3_1', 'DEL_repeats_3_2', 'DEL_repeats_3_3', 'DEL_repeats_3_4', 'DEL_repeats_3_5+', 'DEL_repeats_4_0', 'DEL_repeats_4_1', 'DEL_repeats_4_2', 'DEL_repeats_4_3', 'DEL_repeats_4_4', 'DEL_repeats_4_5+', 'DEL_repeats_5+_0', 'DEL_repeats_5+_1', 'DEL_repeats_5+_2', 'DEL_repeats_5+_3', 'DEL_repeats_5+_4', 'DEL_repeats_5+_5+', 
    'INS_repeats_2_0', 'INS_repeats_2_1', 'INS_repeats_2_2', 'INS_repeats_2_3', 'INS_repeats_2_4', 'INS_repeats_2_5+', 'INS_repeats_3_0', 'INS_repeats_3_1', 'INS_repeats_3_2', 'INS_repeats_3_3', 'INS_repeats_3_4', 'INS_repeats_3_5+', 'INS_repeats_4_0', 'INS_repeats_4_1', 'INS_repeats_4_2', 'INS_repeats_4_3', 'INS_repeats_4_4', 'INS_repeats_4_5+', 'INS_repeats_5+_0', 'INS_repeats_5+_1', 'INS_repeats_5+_2', 'INS_repeats_5+_3', 'INS_repeats_5+_4', 'INS_repeats_5+_5+',
    'DEL_MH_2_1', 'DEL_MH_3_1', 'DEL_MH_3_2', 'DEL_MH_4_1', 'DEL_MH_4_2', 'DEL_MH_4_3', 'DEL_MH_5+_1', 'DEL_MH_5+_2', 'DEL_MH_5+_3', 'DEL_MH_5+_4', 'DEL_MH_5+_5+') 

  ys = list([vals[x] for x in xs if x in contexts])

  display = ('1', '2', '3', '4', '5', '6+', 
    '1', '2', '3', '4', '5', '6+', 
    '0', '1', '2', '3', '4', '5+', 
    '0', '1', '2', '3', '4', '5+', 
    '1', '2', '3', '4', '5', '6+', 
    '1', '2', '3', '4', '5', '6+', 
    '1', '2', '3', '4', '5', '6+', 
    '1', '2', '3', '4', '5', '6+', 
    '0', '1', '2', '3', '4', '5+', 
    '0', '1', '2', '3', '4', '5+', 
    '0', '1', '2', '3', '4', '5+', 
    '0', '1', '2', '3', '4', '5+',
    '1', '1', '2', '1', '2', '3', '1', '2', '3', '4', '5') 


  color = ('#FECA82',) * 6 + ('#FF9400',) * 6 + ('#BBE19E',) * 6 + ('#3EAD3D',) * 6 + ('#FCD6C1',) * 6 + ('#FE9E7D',) * 6 + ('#F65B47',) * 6 + ('#C82F1D',) * 6 + ('#D8E8F7',) * 6 + ('#A5CFE5',) * 6 + ('#5AAAD3',) * 6 + ('#167AB7',) * 6 + ('#E8E8EE',) * 1 + ('#C2C3DE',) * 2 + ('#999ACE',) * 3 + ('#7758A8',) * 5
  color = list(color)

  if ylim is None:
    ylim = max(ys)
  width = len(contexts) # 84
  x = range(width)
  fig, ax = plt.subplots(1, figsize=(figure_width, figure_height))
  fig.subplots_adjust(bottom=0.10, top=0.85)

  bars = ax.bar(x, [vals[x] for x in contexts])
  for h in range(len(x)):
    bars[h].set_color(color[h])

  # bottom axes takes display list
  ax.set_xticks(x)
  ax.set_xticklabels([x for x in display], minor=False, rotation=90, fontsize=fontsize)
  ax.tick_params(axis='y', which='major', labelsize=fontsize)
  plt.ylim(0, ylim)
  plt.xlim(-0.5, width)

  # top axes
  ax2 = ax.twiny()
  ax2.spines['top'].set_position(('outward', 20))
  ax2.spines['top'].set_visible(False)
  ax2.tick_params(axis='both', which='both', length=0)
  ax2.set_xlim(ax.get_xlim())
  ax2.set_xticks([ width * (0/84 + 6/84), width * (12/84 + 6/84), width * (24/84 + 12/84), width * (48/84 + 12/84), width * (72/84 + 6/84)])
  if fontsize > 0:
    ax2.set_xticklabels(['1bp deletion', '1bp insertion', '>1bp deletion at repeat\n(deletion length)', '>1bp insertion at repeat\n(insertion length)', 'Deletion with microhomology\n(deletion length)'], fontsize=fontsize)

  # bottom axes
  ax3 = ax.twiny()
  ax3.xaxis.set_ticks_position('bottom')
  ax3.set_xlim(ax.get_xlim())
  ax3.spines['bottom'].set_position(('outward', 20))
  ax3.spines['bottom'].set_visible(False)
  ax3.tick_params(axis='both', which='both', length=0)
  ax3.set_xticks([ width * (0/84 + 6/84), width * (12/84 + 6/84), width * (24/84 + 12/84), width * (48/84 + 12/84), width * (72/84 + 6/84)])
  if fontsize > 0:
    ax3.set_xticklabels(['Homopolymer length', 'Homopolymer length', 'Number of repeat units', 'Number of repeat units', 'Microhomology length'], fontsize=fontsize)

  # additional help
  squiggem = 0.01 * ylim
  patches = (('C', 3, '#feca82', 6), ('T', 9, '#FF9400', 6), 
    ('C', 15, '#BBE19E', 6), ('T', 21, '#3EAD3D', 6), 
    ('2', 27, '#FCD6C1', 6), ('3', 33, '#FE9E7D', 6), ('4', 39, '#F65B47', 6), ('5+', 45, '#C82F1D', 6), 
    ('2', 51, '#D8E8F7', 6), ('3', 57, '#A5CFE5', 6), ('4', 63, '#5AAAD3', 6), ('5+', 69, '#167AB7', 6),
    ('2', 72.5, '#E8E8EE', 1), ('3', 74, '#C2C3DE', 2), ('4', 76.5, '#5AAAD3', 3), ('5+', 80.5, '#7758A8', 5))
  for i, patch in enumerate(patches):
    ax.add_patch(matplotlib.patches.Rectangle(xy=(patch[1] - patch[3]/2 - 0.5, ylim + squiggem), width=patch[3], height=ylim/20, color=patch[2], clip_on=False))
    ax.text(s=patch[0], x=patch[1] - 0.75, y=ylim + 2 * squiggem, fontsize=fontsize, ha="left", color='black')
    if i < len(patches) - 1:
      ax.axvline(x=patch[1] + patch[3]/2 - 0.5, color='#e0e0e0')

  if title is not None:
    ax.set_title(title)

  if name is not None:
    plt.annotate(name, xy=(0.01, 1-title_fontsize * 0.01), xycoords='axes fraction', fontsize=title_fontsize)
  logging.debug('saving %s...', target)
  plt.savefig(target, bbox_inches='tight', dpi=dpi)
  logging.debug('saving %s: done', target)
  plt.close()
 
def plot_signature_ind89(values, target, dpi=120, title=None, normalized=False, ylim=None):
  from mutational_signature.indel89_channels import CHANNELS
  # Separate panels preserve legibility of the exact labels without dropping
  # zero channels. The order within each panel is the canonical R order.
  groups = [('1 bp insertions', range(0, 32)), ('1 bp deletions', range(38, 75)),
            ('≥2 bp insertions', range(32, 38)), ('≥2 bp repeat / nonrepeat deletions', range(75, 81)),
            ('Microhomology deletions', range(81, 88)), ('Complex', range(88, 89))]
  colors = ['#4477aa', '#cc6677', '#228833', '#aa3377', '#ee9933', '#777777']
  fig, axes = plt.subplots(3, 2, figsize=(18, 13))
  for ax, (label, indexes), color in zip(axes.flat, groups, colors):
    indexes = list(indexes)
    ax.bar(range(len(indexes)), [values[i] for i in indexes], color=color)
    ax.set_xticks(range(len(indexes)))
    ax.set_xticklabels([CHANNELS[i] for i in indexes], rotation=90, fontsize=7)
    ax.set_title(label, fontsize=11)
    ax.set_ylabel('Fraction of accepted indels' if normalized else 'Count')
    ax.set_ylim(0, ylim if ylim is not None else max(1e-12, max(values) * 1.1) if max(values) else 1)
    ax.spines[['top', 'right']].set_visible(False)
  fig.suptitle(title or 'Koh 2025 · 89-channel InDel spectrum', fontsize=16)
  fig.tight_layout(rect=(0, 0, 1, 0.97))
  fig.savefig(target, dpi=dpi)
  plt.close(fig)


if __name__ == '__main__':
  parser = argparse.ArgumentParser(description='Plot SBS, DBS, or indel context counts from stdin')
  parser.add_argument('--verbose', action='store_true', help='more logging')
  parser.add_argument('--normalize', action='store_true', help='normalize counts')
  parser.add_argument('--type', '--style', required=False, default='sbs', choices=('sbs', 'dbs', 'id', 'ind89'), help='sbs, dbs, or id')
  parser.add_argument('--name', required=False, help='name of plot')
  parser.add_argument('--title', required=False, help='name of plot')
  parser.add_argument('--target', required=False, default='plot.png', help='output filename')
  parser.add_argument('--dpi', required=False, default=72, type=int, help='dpi')
  parser.add_argument('--fontsize', required=False, default=14, type=int, help='fontsize')
  parser.add_argument('--title_fontsize', required=False, default=14, type=int, help='fontsize')
  parser.add_argument('--width', required=False, default=10, type=int, help='fontsize')
  parser.add_argument('--height', required=False, default=4, type=int, help='fontsize')
  parser.add_argument('--ylim', required=False, type=float, help='fix maximum y')
  args = parser.parse_args()
  if args.verbose:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.DEBUG)
  else:
    logging.basicConfig(format='%(asctime)s %(levelname)s %(message)s', level=logging.INFO)

  plot(sys.stdin, args.target, args.type, args.name, args.dpi, args.title, args.normalize, args.fontsize, args.width, args.height, args.title_fontsize, args.ylim)
