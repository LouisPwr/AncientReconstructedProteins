#!/usr/bin/env python3
"""Tables 1 and 2 of the main text: read and contig statistics of the 67 Kap Kobenhavn runs.

This script was written after the analysis: the published values were first obtained with
ad hoc commands on the same pipeline outputs. It recomputes every value of both tables from
the files the Snakemake pipeline wrote, and must reproduce the numbers in the paper.

Inputs (below $ANCPROT_RESULTS, i.e. <project>/data/results of the Snakemake pipeline):
  stats/<run>.raw.stats.txt          seqkit stats -a -T of the merged reads (read-renamed/<run>.fq.gz)
  stats/<run>.raw-derep.stats.txt    seqkit stats -a -T after duplicate removal (vsearch --fastx_uniques)
  other-evals/seqkit_stats_contigs.tsv
                                     seqkit stats -a of every assembly (contigs >= 500 bp)
  read-renamed/<run>.fq.gz           merged reads; only read for the N50 of Table 1
  assembly-input-2/<run>.raw-derep.fastq.gz
                                     merged reads after duplicate removal; only read for the N50
                                     of Table 1
  assembly/<run>.raw-derep.assm.<config>.fasta
                                     contigs; only read for the N50 values of Table 2
The runs are those whose name contains "KapK" (67 runs).

How each value is obtained:
  Table 1  # reads, sum len: sums over the runs. min len, max len: minimum and maximum over the
           runs. GC(%): mean of the per-run GC(%) weighted by sum len. AvgQual: the per-run AvgQual
           pooled over all bases, -10 log10( sum_i L_i 10^(-Q_i/10) / sum_i L_i ), with L_i the
           sum len and Q_i the AvgQual of run i. N50: N50 of the pooled read lengths of all runs.
  Table 2  # contigs, sum len: sums over the assemblies of an assembler configuration (or of
           several). min len, max len: over the non-empty assemblies. avg len: sum len / # contigs.
           GC(%): mean of the per-assembly GC(%) weighted by sum len (the "length-weighted" GC of
           the table caption). N50: N50 of the pooled contig lengths.
The pooled N50 values need the length of every read and contig; they are counted once per file
(read-length and contig-length histograms, kept in <outdir>/length_hist/) and checked against
the per-file seqkit values (number, total length, minimum, maximum and N50 must all agree).

Configuration: ANCPROT_RESULTS (inputs) and ANCPROT_WORK (outputs), see config.example.sh.
Output directory: $ANCPROT_WORK/00_runs_and_controls/tables_1_2 (or --outdir):
  table1_reads.tsv, table2_contigs.tsv   all values, unrounded
  tables_1_2.tex                         the table rows as printed in the paper
  per_run_reads.tsv, per_assembly_contigs.tsv, histogram_checks.tsv, tables_1_2.log
  length_hist/{reads,reads_dedup,contigs}/*.tsv.gz   length histograms (length, count)

Run (counting the lengths of the 9.3 billion reads, 256 GB compressed, took 70 min with two processes):
  source config.sh
  python3 tables_1_2.py                 # all values
  python3 tables_1_2.py --skip-n50      # everything except the N50 values (seconds)

Needs Python >= 3.8 (standard library only), and for the read lengths gzip or pigz and awk.
"""
import argparse
import collections
import concurrent.futures
import glob
import gzip
import math
import os
import re
import shutil
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
import paths  # noqa: E402

ASSEMBLERS = (  # file tag -> row label of Table 2
    ('megahit.config0', 'MEGAHIT'),
    ('carpedeam.configSafe', 'CarpeDeam safe'),
    ('carpedeam.configUnsafe', 'CarpeDeam unsafe'),
)
TABLE2_ROWS = (  # row label -> assembler tags pooled in that row
    ('MEGAHIT', ('megahit.config0',)),
    ('CarpeDeam safe', ('carpedeam.configSafe',)),
    ('CarpeDeam unsafe', ('carpedeam.configUnsafe',)),
    ('CarpeDeam (both modes)', ('carpedeam.configSafe', 'carpedeam.configUnsafe')),
    ('all assemblies', ('megahit.config0', 'carpedeam.configSafe', 'carpedeam.configUnsafe')),
)

LOG = None


def say(*args):
    line = ' '.join(str(a) for a in args)
    print(line, flush=True)
    if LOG is not None:
        LOG.write(line + '\n')
        LOG.flush()


# ---------------------------------------------------------------- seqkit tables

def read_seqkit_tabular(path):
    """One-row output of 'seqkit stats -a -T' -> dict (numbers as float)."""
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        rows = [line.rstrip('\n').split('\t') for line in fh if line.strip()]
    if len(rows) != 1:
        raise SystemExit(f'{path}: expected one data row, found {len(rows)}')
    rec = dict(zip(header, rows[0]))
    for key in header[3:]:
        rec[key] = float(rec[key])
    return rec


def read_seqkit_pretty(path):
    """'seqkit stats -a' table (space-aligned, thousands separators) -> list of dicts.

    Empty files have no value in the 'format' column; such rows have one field less."""
    out = []
    with open(path) as fh:
        header = fh.readline().split()
        for line in fh:
            fields = line.split()
            if not fields:
                continue
            if len(fields) == len(header) - 1:
                fields.insert(1, '')
            if len(fields) != len(header):
                raise SystemExit(f'{path}: cannot parse line: {line.rstrip()}')
            rec = dict(zip(header, fields))
            for key in header[3:]:
                rec[key] = float(rec[key].replace(',', ''))
            out.append(rec)
    return out


# ---------------------------------------------------------------- length histograms

def n50(hist):
    """N50 of a length histogram {length: count}: the length L such that sequences of length
    >= L hold at least half of all bases."""
    total = sum(length * count for length, count in hist.items())
    if total == 0:
        return 0
    cum = 0
    for length in sorted(hist, reverse=True):
        cum += length * hist[length]
        if 2 * cum >= total:
            return length
    raise AssertionError('unreachable')


def hist_summary(hist):
    nonzero = [length for length, count in hist.items() if count]
    return {
        'num_seqs': sum(hist.values()),
        'sum_len': sum(length * count for length, count in hist.items()),
        'min_len': min(nonzero) if nonzero else 0,
        'max_len': max(nonzero) if nonzero else 0,
        'N50': n50(hist),
    }


def write_hist(hist, path):
    tmp = path + '.part'
    with gzip.open(tmp, 'wt') as fh:
        fh.write('length\tcount\n')
        for length in sorted(hist):
            fh.write(f'{length}\t{hist[length]}\n')
    os.replace(tmp, path)


def load_hist(path):
    hist = collections.Counter()
    with gzip.open(path, 'rt') as fh:
        fh.readline()
        for line in fh:
            length, count = line.split('\t')
            hist[int(length)] += int(count)
    return hist


def fastq_gz_hist(path, tools):
    """Read-length histogram of a gzipped FASTQ file (4 lines per record), with
    <decompressor> | awk, which is much faster than Python for billions of reads."""
    decompress, awk = tools
    prog = 'NR % 4 == 2 { c[length($0)]++ } END { for (l in c) print l "\\t" c[l] }'
    p1 = subprocess.Popen(decompress + [path], stdout=subprocess.PIPE)
    p2 = subprocess.Popen([awk, prog], stdin=p1.stdout, stdout=subprocess.PIPE, text=True)
    p1.stdout.close()
    out, _ = p2.communicate()
    if p1.wait() != 0 or p2.returncode != 0:
        raise SystemExit(f'counting read lengths failed for {path}')
    hist = collections.Counter()
    for line in out.splitlines():
        length, count = line.split('\t')
        hist[int(length)] += int(count)
    return hist


def fasta_hist(path):
    """Contig-length histogram of a FASTA file (sequences may be wrapped)."""
    hist = collections.Counter()
    opener = gzip.open if path.endswith('.gz') else open
    cur = -1
    with opener(path, 'rb') as fh:
        for line in fh:
            if line[:1] == b'>':
                if cur >= 0:
                    hist[cur] += 1
                cur = 0
            else:
                cur += len(line.rstrip(b'\r\n'))
    if cur >= 0:
        hist[cur] += 1
    return hist


def cached_hist(kind, key, source, outdir, tools):
    cache = os.path.join(outdir, 'length_hist', kind, key + '.tsv.gz')
    if os.path.exists(cache):
        return load_hist(cache), 'cached'
    t0 = time.time()
    hist = fasta_hist(source) if kind == 'contigs' else fastq_gz_hist(source, tools)
    write_hist(hist, cache)
    return hist, f'counted in {time.time() - t0:.0f} s'


def histograms(kind, items, outdir, jobs, tools):
    """items: list of (key, source path, seqkit record). Returns {key: hist}; stops if a
    histogram does not reproduce its file's seqkit values."""
    os.makedirs(os.path.join(outdir, 'length_hist', kind), exist_ok=True)
    result, checks = {}, []

    def work(item):
        key, source, _ = item
        if not os.path.exists(source):
            raise SystemExit(f'missing input: {source}')
        return key, cached_hist(kind, key, source, outdir, tools)

    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        futures = [pool.submit(work, item) for item in items]
        for i, fut in enumerate(concurrent.futures.as_completed(futures), 1):
            key, (hist, how) = fut.result()
            result[key] = hist
            say(f'  {kind} {i}/{len(items)} {key}: {how}')
    bad = 0
    for key, _, rec in items:
        got = hist_summary(result[key])
        for col in ('num_seqs', 'sum_len', 'min_len', 'max_len', 'N50'):
            ok = got[col] == int(rec[col])
            bad += not ok
            checks.append((kind, key, col, int(rec[col]), got[col], 'ok' if ok else 'MISMATCH'))
    return result, checks, bad


# ---------------------------------------------------------------- tables

def pooled_avgqual(recs):
    total = sum(r['sum_len'] for r in recs)
    err = sum(r['sum_len'] * 10 ** (-r['AvgQual'] / 10) for r in recs) / total
    return -10 * math.log10(err)


def weighted_gc(recs):
    recs = [r for r in recs if r['sum_len'] > 0]
    return sum(r['GC(%)'] * r['sum_len'] for r in recs) / sum(r['sum_len'] for r in recs)


def pool(recs, hists=None):
    nonempty = [r for r in recs if r['num_seqs'] > 0]
    row = {
        'files': len(recs),
        'files_nonempty': len(nonempty),
        'num_seqs': int(sum(r['num_seqs'] for r in recs)),
        'sum_len': int(sum(r['sum_len'] for r in recs)),
        'min_len': int(min(r['min_len'] for r in nonempty)),
        'max_len': int(max(r['max_len'] for r in nonempty)),
        'GC': weighted_gc(nonempty),
    }
    row['avg_len'] = row['sum_len'] / row['num_seqs']
    if 'AvgQual' in recs[0]:
        row['AvgQual'] = pooled_avgqual(nonempty)
    if hists is not None:
        merged = collections.Counter()
        for h in hists:
            merged.update(h)
        row['N50'] = n50(merged)
    else:
        row['N50'] = None
    return row


def fmt_int(x):
    return f'{x:,}'


def write_tsv(path, rows, cols):
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for row in rows:
            fh.write('\t'.join('' if row.get(c) is None else str(row.get(c)) for c in cols) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--results', help='pipeline results directory (default $ANCPROT_RESULTS)')
    ap.add_argument('--outdir', help='output directory (default '
                    '$ANCPROT_WORK/00_runs_and_controls/tables_1_2)')
    ap.add_argument('--contig-stats', help='seqkit table of the assemblies (default '
                    '<results>/other-evals/seqkit_stats_contigs.tsv)')
    ap.add_argument('--run-tag', default='KapK', help='runs are the stats files whose name '
                    'contains this tag (default KapK)')
    ap.add_argument('--expect-runs', type=int, default=67, help='stop unless this many runs are '
                    'found (default 67; 0 = no check)')
    ap.add_argument('--skip-n50', action='store_true', help='do not read reads and contigs; the '
                    'N50 values are left empty')
    ap.add_argument('--jobs', type=int, default=1, help='files counted at the same time (each '
                    'read file uses two processes; default 1)')
    args = ap.parse_args()

    results = args.results or paths.RESULTS
    outdir = args.outdir or paths.path('WORK', '00_runs_and_controls', 'tables_1_2')
    contig_stats = args.contig_stats or os.path.join(results, 'other-evals',
                                                     'seqkit_stats_contigs.tsv')
    os.makedirs(outdir, exist_ok=True)
    global LOG
    LOG = open(os.path.join(outdir, 'tables_1_2.log'), 'w')
    say('tables_1_2.py', time.strftime('%Y-%m-%d %H:%M:%S'))
    say('results directory:', results)
    say('output directory :', outdir)

    # ---- runs and per-run read statistics
    stats_dir = os.path.join(results, 'stats')
    suffix = '.raw.stats.txt'
    runs = sorted(os.path.basename(p)[:-len(suffix)]
                  for p in glob.glob(os.path.join(stats_dir, f'*{args.run_tag}*{suffix}')))
    say(f'runs (stats files with "{args.run_tag}"): {len(runs)}')
    if args.expect_runs and len(runs) != args.expect_runs:
        raise SystemExit(f'expected {args.expect_runs} runs, found {len(runs)}')
    merged = {r: read_seqkit_tabular(os.path.join(stats_dir, r + '.raw.stats.txt')) for r in runs}
    derep = {r: read_seqkit_tabular(os.path.join(stats_dir, r + '.raw-derep.stats.txt'))
             for r in runs}

    # ---- per-assembly contig statistics
    tag_re = re.compile(r'\.raw-derep\.assm\.(.+)\.fasta$')
    contigs = {}
    for rec in read_seqkit_pretty(contig_stats):
        name = os.path.basename(rec['file'])
        m = tag_re.search(name)
        run = name.split('.raw-derep.')[0]
        if m and run in merged:
            contigs[(run, m.group(1))] = rec
    tags = [t for t, _ in ASSEMBLERS]
    missing = [(r, t) for r in runs for t in tags if (r, t) not in contigs]
    if missing:
        raise SystemExit(f'{len(missing)} assemblies missing from {contig_stats}, e.g. {missing[:3]}')
    say(f'assemblies: {len(contigs)} ({len(runs)} runs x {len(tags)} configurations); '
        f'empty: {sum(rec["num_seqs"] == 0 for rec in contigs.values())}')

    # ---- length histograms for the N50 values
    read_hists = dedup_hists = contig_hists = None
    checks = []
    if not args.skip_n50:
        decompress = (['pigz', '-dc', '-p', '1'] if shutil.which('pigz') else ['gzip', '-dc'])
        awk = shutil.which('mawk') or shutil.which('awk')
        if awk is None:
            raise SystemExit('awk is needed to count read lengths')
        say('read lengths with:', ' '.join(decompress), '|', os.path.basename(awk))
        items = [(f'{r}.{t}', os.path.join(results, 'assembly', f'{r}.raw-derep.assm.{t}.fasta'),
                  contigs[(r, t)]) for r in runs for t in tags]
        contig_hists, chk, bad_c = histograms('contigs', items, outdir, args.jobs, None)
        checks += chk
        items = [(r, os.path.join(results, 'read-renamed', r + '.fq.gz'), merged[r]) for r in runs]
        read_hists, chk, bad_r = histograms('reads', items, outdir, args.jobs, (decompress, awk))
        checks += chk
        items = [(r, os.path.join(results, 'assembly-input-2', r + '.raw-derep.fastq.gz'), derep[r])
                 for r in runs]
        dedup_hists, chk, bad_d = histograms('reads_dedup', items, outdir, args.jobs,
                                             (decompress, awk))
        checks += chk
        write_tsv(os.path.join(outdir, 'histogram_checks.tsv'),
                  [dict(zip(('kind', 'file', 'value', 'seqkit', 'histogram', 'status'), c))
                   for c in checks], ('kind', 'file', 'value', 'seqkit', 'histogram', 'status'))
        say(f'histogram checks against seqkit: contigs {len(runs) * len(tags) * 5 - bad_c} ok, '
            f'{bad_c} mismatches; merged reads {len(runs) * 5 - bad_r} ok, {bad_r} mismatches; '
            f'deduplicated reads {len(runs) * 5 - bad_d} ok, {bad_d} mismatches')
        if bad_c or bad_r or bad_d:
            raise SystemExit('length histograms do not reproduce the seqkit values; '
                             'see histogram_checks.tsv')

    # ---- Table 1
    t1 = []
    row = pool([merged[r] for r in runs], [read_hists[r] for r in runs] if read_hists else None)
    row['row'] = 'merged'
    t1.append(row)
    row = pool([derep[r] for r in runs], [dedup_hists[r] for r in runs] if dedup_hists else None)
    row['row'] = 'deduplicated'
    t1.append(row)

    # ---- Table 2
    t2 = []
    for label, row_tags in TABLE2_ROWS:
        keys = [(r, t) for r in runs for t in row_tags]
        row = pool([contigs[k] for k in keys],
                   [contig_hists[f'{r}.{t}'] for r, t in keys] if contig_hists else None)
        row['row'] = label
        t2.append(row)

    # ---- outputs
    cols1 = ['row', 'files', 'files_nonempty', 'num_seqs', 'sum_len', 'min_len', 'max_len',
             'avg_len', 'N50', 'AvgQual', 'GC']
    cols2 = ['row', 'files', 'files_nonempty', 'num_seqs', 'sum_len', 'min_len', 'avg_len',
             'max_len', 'N50', 'GC']
    write_tsv(os.path.join(outdir, 'table1_reads.tsv'), t1, cols1)
    write_tsv(os.path.join(outdir, 'table2_contigs.tsv'), t2, cols2)
    per_run = []
    for r in runs:
        per_run.append({'run': r, 'reads_merged': int(merged[r]['num_seqs']),
                        'sum_len_merged': int(merged[r]['sum_len']),
                        'reads_derep': int(derep[r]['num_seqs']),
                        'sum_len_derep': int(derep[r]['sum_len'])})
    write_tsv(os.path.join(outdir, 'per_run_reads.tsv'), per_run,
              ['run', 'reads_merged', 'sum_len_merged', 'reads_derep', 'sum_len_derep'])
    per_asm = []
    for (r, t), rec in sorted(contigs.items()):
        if r in merged and t in tags:
            per_asm.append({'run': r, 'assembler': t, 'num_seqs': int(rec['num_seqs']),
                            'sum_len': int(rec['sum_len']), 'min_len': int(rec['min_len']),
                            'max_len': int(rec['max_len']), 'N50': int(rec['N50']),
                            'GC': rec['GC(%)']})
    write_tsv(os.path.join(outdir, 'per_assembly_contigs.tsv'), per_asm,
              ['run', 'assembler', 'num_seqs', 'sum_len', 'min_len', 'max_len', 'N50', 'GC'])

    def n50_cell(row):  # '--' only with --skip-n50
        return '--' if row['N50'] is None else fmt_int(row['N50'])

    tex = ['% Table 1 (tab:fastq_summary): # reads, sum len, min len, max len, N50, AvgQual, GC(%)']
    for row in t1:
        tex.append(' & '.join([
            row['row'], fmt_int(row['num_seqs']), fmt_int(row['sum_len']),
            str(row['min_len']), str(row['max_len']), n50_cell(row),
            f'{row["AvgQual"]:.2f}', f'{row["GC"]:.2f}']) + r' \\')
    tex.append('% Table 2 (tab:contig_summary): # contigs, sum len, min len, avg len, max len, '
               'N50, GC(%)')
    for row in t2:
        label = row['row']
        for name in ('MEGAHIT', 'CarpeDeam'):
            if label.startswith(name):
                label = r'\texttt{' + name + '}' + label[len(name):]
        tex.append(' & '.join([
            label, fmt_int(row['num_seqs']), fmt_int(row['sum_len']), str(row['min_len']),
            f'{row["avg_len"]:,.1f}', fmt_int(row['max_len']),
            n50_cell(row),
            f'{row["GC"]:.2f}' + r'\%']) + r' \\')
    with open(os.path.join(outdir, 'tables_1_2.tex'), 'w') as fh:
        fh.write('\n'.join(tex) + '\n')
    say('')
    for line in tex:
        say(line)
    LOG.close()


if __name__ == '__main__':
    main()
