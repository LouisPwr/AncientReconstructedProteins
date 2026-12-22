# Changed for the deposit: server paths -> ANCPROT_ variables (config.example.sh),
# interpreter paths -> python3 (environment: see README.md in this folder), CPU pinning dropped.
# Logic unchanged.
# Query-centric summary of one raw MMseqs2 easy-search TSV (20 columns, no header):
# query target fident alnlen mismatch gapopen qstart qend tstart tend evalue bits qlen tlen qcov tcov qorfstart qorfend torfstart torfend
# Rows of one query are contiguous and E-value sorted (verified here: re-entries and inversions are counted).
# One output line per query:
#   query n_hits n_hits_aln100
#   top_* (first row = lowest E-value hit; all alignment columns)
#   top100_* (first row with alnlen >= 100 = what notebook 02.AA kept per query), top100_rank
#   besti100_* (row with max fident among alnlen >= 100, ties -> lowest rank), besti100_rank
#   n_rows_higher_bits_than_top, n_evalue_inversions
# Run with: mawk -f nr_tophit.awk -v tag=<bam_base> <file.tsv>  (file stats are printed to stderr)
BEGIN { FS = OFS = "\t"; q = ""; nq = 0; nrows = 0; reent = 0; tinv = 0; thb = 0 }
function flush() {
    if (q == "") return
    print q, n, n100, \
          t2, t3, t4, t5, t6, t7, t8, t9, t10, t11, t12, t13, t14, t15, t16, \
          a2, a3, a4, a11, a12, a15, a16, arank, \
          b2, b3, b4, b11, b12, b15, b16, brank, \
          qhb, qinv
}
{
    nrows++
    if ($1 != q) {
        flush()
        if ($1 in seen) reent++
        seen[$1] = 1
        q = $1; n = 0; n100 = 0; nq++
        t2 = $2; t3 = $3; t4 = $4; t5 = $5; t6 = $6; t7 = $7; t8 = $8; t9 = $9; t10 = $10
        t11 = $11; t12 = $12; t13 = $13; t14 = $14; t15 = $15; t16 = $16
        topbits = $12 + 0
        a2 = a3 = a4 = a11 = a12 = a15 = a16 = arank = "NA"
        b2 = b3 = b4 = b11 = b12 = b15 = b16 = brank = "NA"
        bf = -1
        qhb = 0; qinv = 0; pe = $11 + 0
    }
    n++
    e = $11 + 0
    if (n > 1) {
        if (e < pe) { qinv++; tinv++ }
        if ($12 + 0 > topbits) { qhb++; thb++ }
        pe = e
    }
    if ($4 + 0 >= 100) {
        n100++
        if (n100 == 1) { a2 = $2; a3 = $3; a4 = $4; a11 = $11; a12 = $12; a15 = $15; a16 = $16; arank = n }
        if ($3 + 0 > bf) { bf = $3 + 0; b2 = $2; b3 = $3; b4 = $4; b11 = $11; b12 = $12; b15 = $15; b16 = $16; brank = n }
    }
}
END {
    flush()
    print tag, nrows, nq, reent, tinv, thb > "/dev/stderr"
}
