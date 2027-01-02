#!/usr/bin/env python3
"""Polish transcript nucleotide sequences using reference-protein miniprot alignments.

Default (recommended):
  - repair 1-2 bp frameshift indels guided by miniprot cs tags (F: delete extra bases;
    G: insert 1-2 bases completing a codon for the aligned amino acid);
  - remove short retained introns (`~` in cs, length >= --min-intron-len, default 20 bp).
Turn intron removal off with --no-remove-introns; intron removal and all edits are
recorded in the edits TSV / stats JSON. Unmodified transcripts are copied unchanged.

Notes / caveats:
  - Intended for own-species or close-reference proteins; for distant references validate
    thresholds separately and check edits against reads.
  - G insertions are chosen to encode the aligned reference AA; prefer read-supported
    verification before publishing polished transcripts as final assemblies.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L', 'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*', 'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L', 'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M', 'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V', 'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E', 'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')


def revcomp(s):
    return s.translate(COMP)[::-1]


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


def write_fasta(seqs, order, path):
    with open(path, 'w') as w:
        for k in order:
            w.write('>' + k + '\n')
            s = seqs[k]
            for i in range(0, len(s), 60):
                w.write(s[i:i + 60] + '\n')


TOK = re.compile(r':(\d+)|\*([acgtn]+)([A-Z])|\+([A-Z]+)|-([acgtn]+)|~([acgtn]{2}\d+[acgtn]{2})')


def parse_cs(cs):
    toks = []
    pos = 0
    while pos < len(cs):
        m = TOK.match(cs, pos)
        if not m:
            raise ValueError('bad cs at %d: %s' % (pos, cs[pos:pos + 40]))
        pos = m.end()
        if m.group(1):
            toks.append(('M', int(m.group(1))))
        elif m.group(3):
            toks.append(('S', m.group(2).upper(), m.group(3)))
        elif m.group(4):
            toks.append(('I', m.group(4)))
        elif m.group(5):
            toks.append(('D', m.group(5).upper()))
        elif m.group(6):
            toks.append(('N', m.group(6)))
    return toks


def choose_insert_seq(nt_run, aa, prefer_suffix=True):
    need = 3 - len(nt_run)
    cands = []
    if need == 1:
        for b in 'ACGT':
            for side in ('suf', 'pre'):
                codon = (nt_run + b) if side == 'suf' else (b + nt_run)
                if CODON_TABLE.get(codon) == aa:
                    cands.append((0 if side == 'suf' else 1, side, b))
    elif need == 2:
        for b1 in 'ACGT':
            for b2 in 'ACGT':
                ins = b1 + b2
                for side in ('suf', 'pre'):
                    codon = (nt_run + ins) if side == 'suf' else (ins + nt_run)
                    if CODON_TABLE.get(codon) == aa:
                        cands.append((0 if side == 'suf' else 1, side, ins))
    if not cands:
        return None
    cands.sort(key=lambda x: (x[0] if prefer_suffix else 1 - x[0], x[2]))
    _, side, ins = cands[0]
    return side, ins


def parse_paf(path):
    recs = []
    with open(path) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            p = line.rstrip('\n').split('\t')
            if len(p) < 12:
                continue
            tags = {}
            for x in p[9:]:
                if len(x) > 5 and x[2:5] == ':Z:':
                    tags[x[:2]] = x[5:]
                elif len(x) > 5 and x[2:5] == ':i:':
                    try:
                        tags[x[:2]] = int(x[5:])
                    except ValueError:
                        pass
            recs.append({
                'qname': p[0], 'qlen': int(p[1]), 'qs': int(p[2]), 'qe': int(p[3]),
                'strand': p[4], 'tname': p[5], 'tlen': int(p[6]),
                'tstart': int(p[7]), 'tend': int(p[8]), 'AS': tags.get('AS', 0),
                'cs': tags.get('cs'), 'fs': tags.get('fs', 0),
            })
    return recs


def pick_best(recs):
    best = {}
    for r in recs:
        old = best.get(r['tname'])
        if old is None or (r['AS'], r['qe'] - r['qs']) > (old['AS'], old['qe'] - old['qs']):
            best[r['tname']] = r
    return best


def apply_repair(r, tx, remove_introns=True, min_intron_len=20):
    cs = r['cs']
    if not cs:
        return None, 'no_cs'
    if '~' in cs and not remove_introns:
        return None, 'intron'
    toks = parse_cs(cs)
    if r['strand'] == '+':
        view = tx[r['tstart']:r['tend']].upper()
    else:
        view = revcomp(tx[r['tstart']:r['tend']].upper())
    pos = 0
    out = []
    last = 0
    edits = []
    for idx, t in enumerate(toks):
        typ = t[0]
        if typ == 'M':
            pos += 3 * t[1]
        elif typ == 'I':
            pass
        elif typ == 'N':
            mnum = re.search(r'\d+', t[1])
            if not mnum:
                return None, 'bad_N'
            nint = int(mnum.group(0))
            if nint < min_intron_len:
                return None, 'short_intron_%d' % nint
            if pos + nint > len(view):
                return None, 'intron_bounds'
            out.append(view[last:pos])
            edits.append(('splice_del', pos, nint, '', ''))
            pos += nint
            last = pos
        elif typ == 'S':
            nts, aa = t[1], t[2]
            if len(nts) == 3:
                if view[pos:pos + 3] != nts:
                    return None, 'cs_mismatch_S3'
                pos += 3
            elif len(nts) < 3:
                if view[pos:pos + len(nts)] != nts:
                    return None, 'cs_mismatch_G'
                if idx + 1 < len(toks) and toks[idx + 1][0] == 'N':
                    pos += len(nts)
                else:
                    sel = choose_insert_seq(nts, aa)
                    if sel is None:
                        return None, 'G_not_completable'
                    side, ins = sel
                    out.append(view[last:pos])
                    if side == 'pre':
                        out.append(ins + nts)
                    else:
                        out.append(nts + ins)
                    edits.append(('G_' + side, pos, len(nts), ins, aa))
                    pos += len(nts)
                    last = pos
            else:
                return None, 'unusual_S%d' % len(nts)
        elif typ == 'D':
            nts = t[1]
            if view[pos:pos + len(nts)] != nts:
                return None, 'cs_mismatch_D'
            if len(nts) in (1, 2):
                if idx > 0 and toks[idx - 1][0] == 'N':
                    pos += len(nts)
                else:
                    out.append(view[last:pos])
                    edits.append(('F_del', pos, len(nts), '', ''))
                    pos += len(nts)
                    last = pos
            else:
                pos += len(nts)
    if pos != len(view):
        return None, 'cs_len_mismatch_%d_%d' % (pos, len(view))
    out.append(view[last:])
    if not edits:
        return None, 'no_fs'
    view_fixed = ''.join(out)
    if r['strand'] == '+':
        tx_fixed = tx[:r['tstart']] + view_fixed + tx[r['tend']:]
    else:
        tx_fixed = tx[:r['tstart']] + revcomp(view_fixed) + tx[r['tend']:]
    return (tx_fixed, edits), 'ok'


def run_miniprot(miniprot, threads, transcripts, ref_proteins, out_paf):
    cmd = [miniprot, '-t', str(threads), '--trans', str(transcripts), str(ref_proteins)]
    with open(out_paf, 'wb') as w:
        p = subprocess.run(cmd, stdout=w, stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise RuntimeError('miniprot failed rc=%d: %s' % (p.returncode, p.stderr.decode(errors='replace')[-500:]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--transcripts', required=True, help='input transcript FASTA (e.g. per-gene longest FASTA)')
    ap.add_argument('--ref-proteins', required=True, help='reference protein FASTA (own/species-close)')
    ap.add_argument('--miniprot', default='miniprot', help='miniprot executable (default: miniprot in PATH; pin 0.18)')
    ap.add_argument('--threads', type=int, default=4, help='miniprot threads (default: 4)')
    ap.add_argument('--out-fasta', required=True, help='output polished transcript FASTA')
    ap.add_argument('--out-edits', default=None, help='edit audit TSV (default: <out-fasta>.edits.tsv)')
    ap.add_argument('--out-stats', default=None, help='stats JSON (default: <out-fasta>.stats.json)')
    ap.add_argument('--miniprot-paf', default=None, help='reuse an existing miniprot --trans PAF file (skip running miniprot)')
    ap.add_argument('--keep-miniprot-paf', action='store_true', help='keep intermediate miniprot PAF when running miniprot')
    ap.add_argument('--remove-introns', action=argparse.BooleanOptionalAction, default=True,
                    help='remove short retained introns found by miniprot (~ tokens, >= --min-intron-len; default: ON)')
    ap.add_argument('--min-intron-len', type=int, default=20,
                    help='minimum retained-intron length to remove in --remove-introns mode (default: 20 bp)')
    args = ap.parse_args()

    out_fasta = Path(args.out_fasta)
    out_edits = Path(args.out_edits) if args.out_edits else Path(str(out_fasta) + '.edits.tsv')
    out_stats = Path(args.out_stats) if args.out_stats else Path(str(out_fasta) + '.stats.json')
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    out_edits.parent.mkdir(parents=True, exist_ok=True)
    out_stats.parent.mkdir(parents=True, exist_ok=True)

    tmp_paf = None
    if args.miniprot_paf:
        paf = Path(args.miniprot_paf)
    else:
        if args.keep_miniprot_paf:
            paf = Path(str(out_fasta) + '.miniprot.paf')
        else:
            fd, name = tempfile.mkstemp(prefix='polish_', suffix='.paf', dir=str(out_fasta.parent))
            os.close(fd)
            tmp_paf = Path(name)
            paf = tmp_paf
        run_miniprot(args.miniprot, args.threads, args.transcripts, args.ref_proteins, paf)

    try:
        seqs = read_fasta(args.transcripts)
        recs = parse_paf(paf)
        best = pick_best(recs)
        repaired = {}
        edit_rows = []
        stats = Counter()
        skipped = Counter()
        per_edit_counts = Counter()
        for name in seqs:
            r = best.get(name)
            if r is None:
                skipped['no_alignment'] += 1
                continue
            res, reason = apply_repair(r, seqs[name], args.remove_introns, args.min_intron_len)
            if reason != 'ok':
                skipped[reason] += 1
                continue
            tx_fixed, edits = res
            repaired[name] = tx_fixed
            stats['repaired_transcripts'] += 1
            stats['n_edits'] += len(edits)
            per_edit_counts[len(edits)] += 1
            for e in edits:
                stats[e[0]] += 1
                edit_rows.append((name, r['strand'], e[0], e[1], e[2], e[3], e[4],
                                  len(seqs[name]), len(tx_fixed)))
        out_seqs = {name: repaired.get(name, seqs[name]) for name in seqs}
        write_fasta(out_seqs, list(seqs), out_fasta)
        with open(out_edits, 'w') as w:
            w.write('tx\tstrand\ttype\tview_pos\tlen\tins\taa\told_len\tnew_len\n')
            for row in edit_rows:
                w.write('\t'.join(str(x) for x in row) + '\n')
        info = {
            'options': {
                'remove_introns': args.remove_introns,
                'min_intron_len': args.min_intron_len,
                'miniprot': args.miniprot,
                'threads': args.threads,
            },
            'n_transcripts': len(seqs),
            'n_with_alignment': len(best),
            'n_edited_transcripts': stats['repaired_transcripts'],
            'n_edits': stats['n_edits'],
            'edit_counts': {k: int(stats[k]) for k in ('splice_del', 'F_del', 'G_pre', 'G_suf') if stats[k]},
            'edits_per_transcript_distribution': {str(k): v for k, v in sorted(per_edit_counts.items())},
            'skipped': dict(skipped),
            'out_fasta': str(out_fasta),
            'out_edits': str(out_edits),
        }
        out_stats.write_text(json.dumps(info, indent=2) + '\n')
        print(json.dumps(info, indent=2))
    finally:
        if tmp_paf is not None and tmp_paf.exists():
            tmp_paf.unlink()


if __name__ == '__main__':
    main()
