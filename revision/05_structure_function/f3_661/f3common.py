# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# DEFS (module definitions of the re-implementation) is removed; step 4 reads the tool's bundled definitions.
# Logic unchanged.
"""Shared paths and helpers for the f3_661 scripts (Fig. 3 / Table 3 / KEGG completeness for the 661-sequence set).

Copied from S2_selection_rerun/f3_663/scripts/f3common.py (GBE revision session 2) on 2026-12-20. What changed:
  - SET / TAG: the selected set. '661' (default) reads the 661 inputs of S3_661/core and writes to S3_661/core/f3_661/.
    '663' (environment F3_SET=663, together with F3_OUT=<check dir>) reads the session-2 inputs of the 663; it is
    used only to check that these copies reproduce the f3_663 outputs. Every file name and column name that carried
    '663' now carries TAG.
  - MODELS, PDBDIR, CLUST: the 661 models table, staged PDBs and Foldseek 11 cluster file of S3_661/core/foldseek_661/.
  - A4B: the per-sequence filter table used by step 8 (sensitivity subset).
  - EXPECT: the counts that the checks of steps 1 and 8 test (they were literals in the scripts).
  - The test override F3_663_TEST_EGG17 is renamed F3_TEST_EGG17. The eggNOG annotation of the 17 exists, so SUF = ''.
All other inputs are those of f3_663 and are only read. Every output goes to OUT, logs to OUT/logs/.
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os

S2 = paths.WORK + '/03_selection/'
S3 = paths.WORK + '/03_selection/661/'
SET = os.environ.get('F3_SET', '661')
if SET not in ('661', '663'):
    raise SystemExit('F3_SET must be 661 or 663')
TAG = SET
if SET == '663' and 'F3_OUT' not in os.environ:
    raise SystemExit('F3_SET=663 is a regression check only: set F3_OUT to a check directory')
OUT = os.environ.get('F3_OUT', paths.WORK + '/05_structure_function/f3_661/')
if not OUT.endswith('/'):
    OUT += '/'
LOGD = OUT + 'logs/'
FIGD = OUT + 'figures/'
F3 = paths.FIRST_VERSION + '/F3_recompute/'                  # original 2,004-based analysis (read-only)
P3 = paths.PROJECT + '/'         # server tree (read-only)
FS = P3 + 'data/results/foldseek/'

if SET == '661':
    MODELS = S3 + 'foldseek_661/models_661.tsv'
    PDBDIR = S3 + 'foldseek_661/pdbs_661/'
    CLUST = S3 + 'foldseek_661/cluster/new661_cluster.tsv'
    A4B = paths.WORK + '/04_filter_provenance/a4b_661/filter_per_orf_661.tsv'
    # n: sequences; lists; new17: folded separately; n_first: first batch (among the 2,004); n_clusters: Foldseek 11
    # clusters (foldseek_661/foldseek_cluster_661.log); clean_subset: A4b clean_subset (a4b_661/summary_tables_661.md)
    EXPECT = dict(n=661, lists={'methanogen': 653, 'methanotroph': 8}, new17=17, n_first=644, n_clusters=445,
                  clean_subset=650)
else:
    MODELS = S2 + 'foldseek_663/models_663.tsv'
    PDBDIR = S2 + 'foldseek_663/pdbs_663/'
    CLUST = S2 + 'foldseek_663/cluster/new663_cluster.tsv'
    A4B = paths.WORK + '/04_filter_provenance/a4b_663/filter_per_orf_663.tsv'
    EXPECT = dict(n=663, lists={'methanogen': 655, 'methanotroph': 8}, new17=17, n_first=646, n_clusters=446,
                  clean_subset=652)
JSON646 = paths.PROJECT + '/scripts/colabfold_results_2.json'   # first batch (all 2,004)
JSON17 = S2 + 'colabfold_17/colabfold_results_17.json'
HITS17 = S2 + 'foldseek_663/search/new17_afdb.tsv'
TPL17 = S2 + 'afdb_pdbout_17/tplddt_17.tsv'
EXCL = paths.FIRST_VERSION + '/recon_damage/folded_2004_id_collision.tsv'
EGG646 = paths.RESULTS + '/eggnog/results/eggnog_output.emapper.annotations'
EGG17 = os.environ.get('F3_TEST_EGG17', S2 + 'eggnog_17/out/eggnog_17.emapper.annotations')
KEGG = paths.RESULTS + '/eggnog/results/keggCompletness/methane_pathways.tsv'   # original tool output (118 modules)
KOLIST_ORIG = paths.RESULTS + '/eggnog/results/KO_list.csv'

ASM_SHORT = {'megahit': 'mega', 'configSafe': 'safe', 'configUnsafe': 'unsafe'}
FSCOLS = ["query", "target", "fident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend",
          "evalue", "bits", "qcov", "tcov", "alntmscore", "qtmscore", "ttmscore", "prob"]

# eggNOG for the 17 newly folded sequences: final only once the 17-annotation file exists (it does since 2026-12-12)
EGG17_PRESENT = os.path.exists(EGG17)
SUF = '' if EGG17_PRESENT else '_PROVISIONAL_646annot'
EGG_STATE = ('FINAL: eggNOG annotations of all %s (first batch from the original run + 17 from %s)' % (TAG, EGG17)
             if EGG17_PRESENT else
             'PROVISIONAL: %s does not exist; KO-dependent outputs use the original annotations of the first batch only, '
             'the 17 newly folded sequences are marked eggnog_pending; KO-dependent files carry the suffix %s'
             % (EGG17, '_PROVISIONAL_646annot'))


def mean_bfactor(path):
    """All-atom mean of the B-factor column (= pLDDT 0-100 for AF2 models); identical to
    F3_recompute/scripts/01_build_tables.mean_bfactor (notebook 08 extract_avg_plddt)."""
    s = 0.0; n = 0
    with open(path) as f:
        for l in f:
            if l.startswith('ATOM'):
                try:
                    s += float(l[60:66].strip()); n += 1
                except ValueError:
                    pass
    return s / n if n else float('nan')


class Logger:
    def __init__(self, name):
        os.makedirs(LOGD, exist_ok=True)
        self.f = open(LOGD + name, 'w')

    def __call__(self, *a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True); self.f.write(s + '\n'); self.f.flush()

    def check(self, name, ok, detail=''):
        self('CHECK %-4s %s%s' % ('PASS' if ok else 'FAIL', name, (' | ' + str(detail)) if detail != '' else ''))
        return ok
