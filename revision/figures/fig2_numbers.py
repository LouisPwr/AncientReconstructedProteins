#!/usr/bin/env python3
# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh, read through revision/common/paths.py),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Output fig2_numbers.tsv goes to $ANCPROT_WORK/figures/fig2/ (was the folder of the script).
"""Numbers for the text around the revised Figure 2 (GBE revision, analysis A1).

Input : A1/orf_table_kapk.tsv.gz (one row per KapK ORF, 1,931,752 rows; see A1/README.md)
Output: fig2_numbers.tsv (quantity, value) next to this script; the same lines on stdout.

Definitions
- authenticated = ancient_own_config (568,158 ORFs; = passed in the A1 tables)
- N >= 100 population = in_k3_report (993,281 ORFs); failed = in_k3_report & not ancient_own_config
- best hit = query-centric top hit = first raw MMseqs2 row of the query (lowest E-value): top_* columns
- has a hit = nr_any_hit (at least one row in the raw nr TSV)
- identity = MMseqs2 fident (3 decimals); "1.000" = fident >= 0.9995
- query coverage = top_qcov (qlen counts Prodigal's trailing '*', so a full-length hit has qcov = L/(L+1))

Run: nice -n 19 python3 -I fig2_numbers.py   (single thread)
"""
import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'common'))
import paths  # ANCPROT_ variables, see config.example.sh  # noqa: E402
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import pandas as pd
from scipy import stats

A1 = paths.WORK + "/01_perorf_damage"
HERE = paths.WORK + "/figures/fig2"   # output folder (was the folder of this script)
os.makedirs(HERE, exist_ok=True)
cols = ["bam_base", "orf_id", "in_k3_report", "ancient_own_config", "nr_any_hit", "nr_n_hits",
        "top_fident", "top_evalue", "top_qcov", "CT5_1"]
t = pd.read_csv(A1 + "/orf_table_kapk.tsv.gz", sep="\t", usecols=cols)
rows = []


def put(q, v):
    rows.append((q, v))
    print("%s\t%s" % (q, v))


def qs(x):
    x = np.asarray(x, float)
    q = np.quantile(x, [0.25, 0.5, 0.75])
    return q


def fmt_q(x, f="%.4g"):
    q = qs(x)
    return ("median " + f + " [Q1 " + f + ", Q3 " + f + "]") % (q[1], q[0], q[2])


# ---------------------------------------------------------------- consistency
put("ORFs in table (all searched)", len(t))
assert (t.nr_any_hit == (t.nr_n_hits > 0)).all()
assert (t.nr_any_hit == t.top_fident.notna()).all()
assert (t.nr_any_hit == t.top_evalue.notna()).all()
assert (t.nr_any_hit == t.top_qcov.notna()).all()
put("check: nr_any_hit == (nr_n_hits > 0) == top_* not null", "PASS")
put("ORF keys (bam_base, orf_id) unique", bool(not t.duplicated(["bam_base", "orf_id"]).any()))

# ---------------------------------------------------------------- (a) authenticated ORFs
a = t[t.ancient_own_config]
ah = a[a.nr_any_hit]
an = a[~a.nr_any_hit]
put("a) authenticated ORFs", len(a))
put("a) authenticated with an nr hit", len(ah))
put("a) authenticated without an nr hit", len(an))
put("a) fraction without a hit", "%.4f" % (len(an) / len(a)))
put("a) distinct orf_id, all authenticated", a.orf_id.nunique())
put("a) distinct orf_id, authenticated without a hit", an.orf_id.nunique())
put("a) distinct orf_id, authenticated with a hit", ah.orf_id.nunique())
put("a) orf_id present both with and without a hit (Safe/Unsafe ID collisions)",
    len(set(ah.orf_id) & set(an.orf_id)))
e = ah.top_evalue.values
put("a) best-hit E-value: " + fmt_q(e, "%.3g"), "")
put("a) best-hit E-value: min, min positive, max", "%.3g, %.3g, %.3g" % (e.min(), e[e > 0].min(), e.max()))
put("a) best-hit E-value = 0: n", int((e == 0).sum()))
put("a) best-hit E-value = 0: fraction of ORFs with a hit", "%.4f" % (e == 0).mean())
le = -np.log10(np.where(e > 0, e, e[e > 0].min()))
put("a) -log10(E) (E = 0 set to the smallest positive E): " + fmt_q(le, "%.1f"), "")
put("a) best-hit E-value <= 1e-10: fraction", "%.4f" % (e <= 1e-10).mean())
qc = ah.top_qcov.values
put("a) best-hit query coverage: " + fmt_q(qc, "%.3f"), "")
put("a) best-hit query coverage >= 0.9: n, fraction", "%d, %.4f" % ((qc >= 0.9).sum(), (qc >= 0.9).mean()))
fi = ah.top_fident.values
put("a) best-hit identity: " + fmt_q(fi, "%.3f"), "")
put("a) best-hit identity = 1.000 (fident >= 0.9995): n, fraction of ORFs with a hit",
    "%d, %.4f" % ((fi >= 0.9995).sum(), (fi >= 0.9995).mean()))
put("a) best-hit identity >= 0.99 (incl. 1.000): n, fraction", "%d, %.4f" % ((fi >= 0.99).sum(), (fi >= 0.99).mean()))
put("a) best-hit identity >= 0.90: n, fraction", "%d, %.4f" % ((fi >= 0.90).sum(), (fi >= 0.90).mean()))
put("a) best-hit identity < 0.5: n, fraction", "%d, %.4f" % ((fi < 0.5).sum(), (fi < 0.5).mean()))
put("a) best-hit identity < 0.3: n, fraction", "%d, %.4f" % ((fi < 0.3).sum(), (fi < 0.3).mean()))

# ---------------------------------------------------------------- (b) all searched ORFs
th = t[t.nr_any_hit]
put("b) searched ORFs with >= 1 nr hit", len(th))
put("b) searched ORFs without a hit", int((~t.nr_any_hit).sum()))
fb = th.top_fident.values
put("b) best-hit identity: " + fmt_q(fb, "%.3f"), "")
put("b) best-hit identity = 1.000: n, fraction", "%d, %.4f" % ((fb >= 0.9995).sum(), (fb >= 0.9995).mean()))
put("b) best-hit identity < 0.5: n, fraction", "%d, %.4f" % ((fb < 0.5).sum(), (fb < 0.5).mean()))
eb = th.top_evalue.values
put("b) best-hit E-value = 0: n, fraction", "%d, %.4f" % ((eb == 0).sum(), (eb == 0).mean()))
qb = th.top_qcov.values
put("b) best-hit query coverage: " + fmt_q(qb, "%.3f") + "; >= 0.9 fraction %.4f" % (qb >= 0.9).mean(), "")

# ---------------------------------------------------------------- (c) damage numbers quoted in the text
pop = t[t.in_k3_report]
assert pop.CT5_1.notna().all()
P = pop[pop.ancient_own_config].CT5_1.values
F = pop[~pop.ancient_own_config].CT5_1.values
put("c) N >= 100 population (in_k3_report)", len(pop))
put("c) passed: n; CT5_1 " + fmt_q(P, "%.3f") + "; > 0.05 %.2f%%" % (100 * (P > 0.05).mean()), len(P))
put("c) failed: n; CT5_1 " + fmt_q(F, "%.3f") + "; > 0.05 %.2f%%" % (100 * (F > 0.05).mean()), len(F))
put("c) passed with CT5_1 <= 0.05: n, %", "%d, %.2f%%" % ((P <= 0.05).sum(), 100 * (P <= 0.05).mean()))
put("c) all N >= 100 with 0.05 < CT5_1 <= 0.10: %",
    "%.2f%%" % (100 * ((pop.CT5_1 > 0.05) & (pop.CT5_1 <= 0.10)).mean()))
c100 = pop[pop.top_fident >= 0.9995]
cP = c100[c100.ancient_own_config].CT5_1.values
cF = c100[~c100.ancient_own_config].CT5_1.values
put("c) 100%-identity cohort (N >= 100): n total / passed / failed", "%d / %d / %d" % (len(c100), len(cP), len(cF)))
put("c) 100% cohort passed: CT5_1 " + fmt_q(cP, "%.3f") + "; > 0.05 %.2f%%" % (100 * (cP > 0.05).mean()), "")
put("c) 100% cohort failed: CT5_1 " + fmt_q(cF, "%.3f") + "; > 0.05 %.2f%%" % (100 * (cF > 0.05).mean()), "")
restP = pop[pop.ancient_own_config & ~(pop.top_fident >= 0.9995)].CT5_1.values
put("c) passed, not 100% cohort: CT5_1 median; > 0.05", "%.3f; %.2f%%" % (np.median(restP), 100 * (restP > 0.05).mean()))
put("c) 100% cohort passed as % of passed ORFs with a hit", "%.2f%%" % (100 * len(cP) / len(ah)))
noh = pop[pop.ancient_own_config & ~pop.nr_any_hit].CT5_1.values
put("c) passed without a hit: n; CT5_1 median", "%d; %.3f" % (len(noh), np.median(noh)))

pd.DataFrame(rows, columns=["quantity", "value"]).to_csv(os.path.join(HERE, "fig2_numbers.tsv"), sep="\t",
                                                         index=False)
print("wrote", os.path.join(HERE, "fig2_numbers.tsv"))
