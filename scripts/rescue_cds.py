#!/usr/bin/env python3
"""Rescue truncated/spliced CDS boundaries in a gene annotation GFF on transcript sequences.

Recommended use: run on ANNEVO GFF produced from polished transcripts (scripts/polish_transcripts.py).
For each mRNA:
  - map its CDS segments into coding orientation (forward if +, reverse complement if -);
  - search maximal stop-to-stop ORFs in that transcript/strand (default also considers partial ORFs
    at transcript ends: 5' missing start and/or 3' missing stop; use --no-allow-partial for complete
    ATG..stop ORFs only);
  - pick the candidate with maximal nucleotide overlap to the current CDS (>=80% of current CDS
    covered) and replace the mRNA/exon/CDS only if the candidate protein is longer.

Safety / audit:
  - original GFF/protein files are never overwritten;
  - rescued GFF marks partial CDS with GFF attributes `5_prime_partial=true` / `3_prime_partial=true`;
  - per-mRNA rescue table TSV + stats JSON are written for review;
  - intended for own/close reference annotation; verify edits/partial calls with reads before publication.
"""
import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

DNA_COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
CODON = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}


def revcomp(s):
    return s.translate(DNA_COMP)[::-1]


def translate(dna):
    return ''.join(CODON.get(dna[i:i + 3], 'X') for i in range(0, len(dna) - 2, 3))


def read_fasta(path):
    seqs = {}
    h = None
    buf = []
    with open(path) as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('>'):
                if h is not None:
                    seqs[h] = ''.join(buf)
                h = line[1:].split()[0]
                buf = []
            elif line:
                buf.append(line.strip())
        if h is not None:
            seqs[h] = ''.join(buf)
    return seqs


def write_fasta(prots, path):
    with open(path, 'w') as w:
        for k, s in prots.items():
            w.write('>' + k + '\n')
            for i in range(0, len(s), 60):
                w.write(s[i:i + 60] + '\n')


def find_orfs(coding_seq):
    """Complete ATG..stop ORFs: returns (start, end_excl_stop, protein, has_stop=True, start_ok=True)."""
    out = []
    n = len(coding_seq)
    for frame in range(3):
        i = frame
        while i + 3 <= n:
            codon = coding_seq[i:i + 3]
            if codon not in CODON:
                i += 3
                continue
            if codon == 'ATG':
                j = i + 3
                while j + 3 <= n and coding_seq[j:j + 3] not in ('TAA', 'TAG', 'TGA'):
                    if coding_seq[j:j + 3] not in CODON:
                        break
                    j += 3
                if j + 3 <= n and coding_seq[j:j + 3] in ('TAA', 'TAG', 'TGA'):
                    prot = translate(coding_seq[i:j])
                    if prot and '*' not in prot:
                        out.append((i, j, prot, True, True))
                i = j
            else:
                i += 3
    return out


def find_open_segments(coding_seq, min_aa=20):
    """Maximal stop-to-stop coding segments in all 3 frames, allowing partial transcript ends.
    Returns (start, end_excl_stop, protein, has_stop, start_ok)."""
    out = []
    n = len(coding_seq)
    for frame in range(3):
        seg_start = frame
        i = frame
        while i + 3 <= n:
            codon = coding_seq[i:i + 3]
            if codon in ('TAA', 'TAG', 'TGA'):
                if i > seg_start and (i - seg_start) % 3 == 0:
                    prot = translate(coding_seq[seg_start:i])
                    if prot and '*' not in prot and len(prot) >= min_aa:
                        out.append((seg_start, i, prot, True,
                                    coding_seq[seg_start:seg_start + 3] == 'ATG'))
                seg_start = i + 3
                i += 3
            elif codon not in CODON:
                if i > seg_start and (i - seg_start) % 3 == 0:
                    prot = translate(coding_seq[seg_start:i])
                    if prot and '*' not in prot and len(prot) >= min_aa:
                        out.append((seg_start, i, prot, False,
                                    coding_seq[seg_start:seg_start + 3] == 'ATG'))
                seg_start = i + 3
                i += 3
            else:
                i += 3
        if seg_start < n and (n - seg_start) >= 3 * min_aa:
            end = seg_start + ((n - seg_start) // 3) * 3
            prot = translate(coding_seq[seg_start:end])
            if prot and '*' not in prot and len(prot) >= min_aa:
                out.append((seg_start, end, prot, False,
                            coding_seq[seg_start:seg_start + 3] == 'ATG'))
    return out


def parse_attr(attr):
    d = {}
    for a in attr.split(';'):
        if '=' in a:
            k, v = a.split('=', 1)
            d[k] = v
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--fasta', required=True, help='transcript FASTA matching GFF contig names')
    ap.add_argument('--gff', required=True, help='input gene annotation GFF3 (e.g. ANNEVO predictions.gff)')
    ap.add_argument('--proteins', required=True, help='input protein FASTA corresponding to GFF mRNA IDs')
    ap.add_argument('--out-gff', required=True, help='output rescued GFF3')
    ap.add_argument('--out-proteins', required=True, help='output rescued protein FASTA')
    ap.add_argument('--out-table', default=None, help='per-mRNA rescue audit TSV (default: <out-proteins>.table.tsv)')
    ap.add_argument('--stats', default=None, help='stats JSON (default: <out-proteins>.stats.json)')
    ap.add_argument('--allow-partial', action=argparse.BooleanOptionalAction, default=True,
                    help='allow partial stop-to-stop ORFs at transcript ends (default: ON; use --no-allow-partial for complete ATG..stop only)')
    ap.add_argument('--min-partial-aa', type=int, default=20,
                    help='minimum length for partial candidate segments (default: 20 aa)')
    ap.add_argument('--min-overlap-frac', type=float, default=0.8,
                    help='minimum fraction of current CDS bases covered by candidate ORF (default: 0.8)')
    args = ap.parse_args()

    out_table = Path(args.out_table) if args.out_table else Path(args.out_proteins + '.table.tsv')
    out_stats = Path(args.stats) if args.stats else Path(args.out_proteins + '.stats.json')
    for p in (Path(args.out_gff), Path(args.out_proteins), out_table, out_stats):
        p.parent.mkdir(parents=True, exist_ok=True)

    tx = read_fasta(args.fasta)
    prot_seqs = {}
    prot_lengths = {}
    for k, s in read_fasta(args.proteins).items():
        s2 = s.strip().rstrip('*')
        prot_seqs[k] = s2
        prot_lengths[k] = len(s2)

    genes = {}
    mrna = {}
    exons = defaultdict(list)
    cds = defaultdict(list)
    with open(args.gff) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 9:
                continue
            typ = p[2]
            attr = parse_attr(p[8])
            if typ == 'gene':
                gid = attr.get('ID')
                genes[gid] = {'contig': p[0], 'start': int(p[3]), 'end': int(p[4]),
                              'score': p[5], 'strand': p[6], 'attr': attr, 'raw': p}
            elif typ == 'mRNA':
                mid = attr.get('ID')
                mrna[mid] = {'contig': p[0], 'start': int(p[3]), 'end': int(p[4]),
                             'score': p[5], 'strand': p[6], 'attr': attr,
                             'parent': attr.get('Parent')}
            elif typ == 'exon':
                exons[attr.get('Parent')].append((int(p[3]), int(p[4]), p))
            elif typ == 'CDS':
                cds[attr.get('Parent')].append((int(p[3]), int(p[4]), p))

    rescued_prots = {}
    rescued_info = {}
    table_rows = []
    stats = {
        'n_mrna': len(mrna),
        'n_rescued': 0,
        'n_kept': 0,
        'n_no_transcript': 0,
        'n_no_cds': 0,
        'n_no_orf': 0,
        'rescued_complete': 0,
        'rescued_5prime_partial': 0,
        'rescued_3prime_partial': 0,
        'rescued_both_partial': 0,
        'rescued_examples': [],
        'options': {'allow_partial': args.allow_partial, 'min_partial_aa': args.min_partial_aa,
                    'min_overlap_frac': args.min_overlap_frac},
    }

    for mid, m in mrna.items():
        cseq = tx.get(m['contig'])
        cur_len = prot_lengths.get(mid)
        status = 'kept'
        old_cds_len = None
        new_cds_len = None
        frac = None
        start_ok = None
        has_stop = None
        cds_s1 = cds_e1 = None
        if cseq is None:
            status = 'no_transcript'
            stats['n_no_transcript'] += 1
            rescued_prots[mid] = prot_seqs.get(mid, '')
        elif not cds[mid]:
            status = 'no_cds'
            stats['n_no_cds'] += 1
            rescued_prots[mid] = prot_seqs.get(mid, '')
        else:
            L = len(cseq)
            strand = m['strand']
            coding = cseq.upper() if strand == '+' else revcomp(cseq.upper())
            ints = []
            for start, end, _ in cds[mid]:
                s0, e0 = start - 1, end
                if strand == '+':
                    ints.append((s0, e0))
                else:
                    ints.append((L - e0, L - s0))
            ints.sort()
            cur_cds_len = sum(e - s for s, e in ints)
            old_cds_len = cur_cds_len
            if args.allow_partial:
                orfs = find_open_segments(coding, args.min_partial_aa)
            else:
                orfs = find_orfs(coding)
            best = None
            for a, b, p, hs, sok in orfs:
                ov = 0
                for s0, e0 in ints:
                    lo = max(a, s0)
                    hi = min(b, e0)
                    if hi > lo:
                        ov += hi - lo
                frac_i = ov / cur_cds_len if cur_cds_len else 0.0
                if frac_i >= args.min_overlap_frac:
                    score = (ov, len(p))
                    if best is None or score > best[0]:
                        best = (score, a, b, p, frac_i, ov, hs, sok)
            if best is None:
                status = 'no_orf'
                stats['n_no_orf'] += 1
                rescued_prots[mid] = prot_seqs.get(mid, '')
            else:
                _, a, b, prot, frac_i, ov, hs, sok = best
                if cur_len is not None and len(prot) <= cur_len:
                    status = 'kept'
                    stats['n_kept'] += 1
                    rescued_prots[mid] = prot_seqs.get(mid, '')
                else:
                    status = 'rescued'
                    start_ok, has_stop = sok, hs
                    rescued_info[mid] = {'a': a, 'b': b, 'prot': prot, 'strand': strand,
                                         'old_len': cur_len, 'frac': round(frac_i, 3),
                                         'start_ok': sok, 'has_stop': hs, 'old_cds_len': cur_cds_len}
                    rescued_prots[mid] = prot
                    stats['n_rescued'] += 1
                    if sok and hs:
                        stats['rescued_complete'] += 1
                    elif not sok and hs:
                        stats['rescued_5prime_partial'] += 1
                    elif sok and not hs:
                        stats['rescued_3prime_partial'] += 1
                    else:
                        stats['rescued_both_partial'] += 1
                    if len(stats['rescued_examples']) < 10:
                        stats['rescued_examples'].append({
                            'mRNA': mid, 'contig': m['contig'], 'old_len': cur_len,
                            'new_len': len(prot), 'overlap_frac': round(frac_i, 3),
                            'start_ok': sok, 'has_stop': hs,
                        })
                    # GFF coordinates for single-exon CDS; CDS excludes stop codon
                    strand = m['strand']
                    stop_end = b + 3 if hs else b
                    if strand == '+':
                        cds_s1, cds_e1 = a + 1, b
                        exon_s1, exon_e1 = a + 1, stop_end
                    else:
                        cds_s1 = L - b + 1
                        cds_e1 = L - a
                        exon_s1 = L - stop_end + 1
                        exon_e1 = L - a
                    new_cds_len = b - a
                    frac = round(frac_i, 3)
        table_rows.append((mid, m['contig'], m['strand'], status, cur_len,
                           len(rescued_prots.get(mid, '')), old_cds_len, new_cds_len,
                           '' if frac is None else frac,
                           '' if start_ok is None else int(start_ok),
                           '' if has_stop is None else int(has_stop),
                           '' if cds_s1 is None else cds_s1,
                           '' if cds_e1 is None else cds_e1))

    # write rescued GFF
    with open(args.out_gff, 'w') as w:
        w.write('##gff-version 3\n')
        for mid, m in mrna.items():
            gid = m['parent']
            g = genes.get(gid)
            strand = m['strand']
            contig = m['contig']
            cseq = tx.get(contig)
            if mid in rescued_info and cseq is not None:
                ri = rescued_info[mid]
                L = len(cseq)
                a, b = ri['a'], ri['b']
                hs = ri['has_stop']
                stop_end = b + 3 if hs else b
                if strand == '+':
                    cds_s1, cds_e1 = a + 1, b
                    exon_s1, exon_e1 = a + 1, stop_end
                else:
                    cds_s1 = L - b + 1
                    cds_e1 = L - a
                    exon_s1 = L - stop_end + 1
                    exon_e1 = L - a
                g_start, g_end = exon_s1, exon_e1
                m_start, m_end = exon_s1, exon_e1
            else:
                g_start, g_end = (g['start'], g['end']) if g else (m['start'], m['end'])
                m_start, m_end = m['start'], m['end']
            w.write('\t'.join([contig, 'ANNEVO_rescued', 'gene', str(g_start), str(g_end),
                               '.', strand, '.', 'ID=' + gid]) + '\n')
            w.write('\t'.join([contig, 'ANNEVO_rescued', 'mRNA', str(m_start), str(m_end),
                               '.', strand, '.', 'ID=' + mid + ';Parent=' + gid]) + '\n')
            if mid in rescued_info:
                ri = rescued_info[mid]
                attrs = 'ID=' + mid + '.CDS.1;Parent=' + mid
                if not ri['start_ok']:
                    attrs += ';5_prime_partial=true'
                if not ri['has_stop']:
                    attrs += ';3_prime_partial=true'
                w.write('\t'.join([contig, 'ANNEVO_rescued', 'exon', str(exon_s1), str(exon_e1),
                                   '.', strand, '.', 'ID=' + mid + '.exon.1;Parent=' + mid]) + '\n')
                w.write('\t'.join([contig, 'ANNEVO_rescued', 'CDS', str(cds_s1), str(cds_e1),
                                   '.', strand, '0', attrs]) + '\n')
            else:
                for i, (es, ee, p) in enumerate(exons[mid], 1):
                    w.write('\t'.join([contig, 'ANNEVO_rescued', 'exon', str(es), str(ee),
                                       '.', strand, '.', 'ID=' + mid + '.exon.' + str(i) + ';Parent=' + mid]) + '\n')
                for i, (cs, ce, p) in enumerate(cds[mid], 1):
                    phase = p[7] if p[7] in ('0', '1', '2') else '0'
                    w.write('\t'.join([contig, 'ANNEVO_rescued', 'CDS', str(cs), str(ce),
                                       '.', strand, phase, 'ID=' + mid + '.CDS.' + str(i) + ';Parent=' + mid]) + '\n')

    write_fasta(rescued_prots, args.out_proteins)
    with open(out_table, 'w') as w:
        w.write('mRNA\tcontig\tstrand\tstatus\told_len\tnew_len\told_cds_len\tnew_cds_len\toverlap_frac\tstart_ok\thas_stop\tcds_start_gff\tcds_end_gff\n')
        for row in table_rows:
            w.write('\t'.join('' if x is None else str(x) for x in row) + '\n')
    stats['out_gff'] = str(args.out_gff)
    stats['out_proteins'] = str(args.out_proteins)
    stats['out_table'] = str(out_table)
    out_stats.write_text(json.dumps(stats, indent=2) + '\n')
    print(json.dumps(stats, indent=2))


if __name__ == '__main__':
    main()
