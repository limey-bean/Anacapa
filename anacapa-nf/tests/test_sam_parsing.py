#!/usr/bin/env python3
"""Check anacapa_blca.py CIGAR/MD decoding against pysam.
Usage: python3 tests/test_sam_parsing.py bin/ aln1.sam [aln2.sam ...]  (SAM files need headers; requires pysam)"""
import sys, numpy as np, pysam
sys.path.insert(0, sys.argv[1])
import anacapa_blca as ab
bad=0; n=0
for path in sys.argv[2:]:
    for r in pysam.AlignmentFile(path):
        if r.is_unmapped: continue
        n+=1
        m=ab.MateAlignment(len(r.query_sequence), r.flag, r.cigarstring, r.get_tag('MD'), r.get_tag('AS'))
        # truth from pysam: per query position state, in SEQ coords
        L=len(r.query_sequence); st=np.zeros(L,dtype=np.int8); dels=[]; last_q=-1
        for qp, rp, rb in r.get_aligned_pairs(with_seq=True):
            if qp is not None and rp is not None:
                st[qp]=1 if rb.isupper() else 2; last_q=qp
            elif qp is not None and rp is None:
                # soft clip vs insertion
                st[qp]=0
            else:
                dels.append(last_q+1)
        for op,ln,qs in [(c[0],c[1],None) for c in r.cigartuples]: pass
        qi=0
        for op,ln in r.cigartuples:
            if op==1: st[qi:qi+ln]=3
            if op in (0,1,4,7,8): qi+=ln
        from collections import Counter
        dc=Counter(dels); truth_dels=sorted(dc.items())
        if r.is_reverse:
            st=st[::-1]; truth_dels=sorted((L-a,k) for a,k in truth_dels)
        mine_dels=sorted(m.deletions)
        if not (np.array_equal(st,m.states) and mine_dels==truth_dels):
            bad+=1
            if bad<4: print('MISMATCH', r.query_name, r.cigarstring, r.get_tag('MD'), mine_dels, truth_dels)
print('alignments checked', n, 'mismatches', bad)
sys.exit(1 if bad else 0)
