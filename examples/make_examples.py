#!/usr/bin/env python3
"""Rebuild the example dataset in this directory.

    python examples/make_examples.py

The files it writes are committed, so you do not need to run this. It is here
so that the examples are reproducible and so that you can see exactly what
each one is: every sequence, coordinate and variant below is constructed, and
the answers the pipeline should give are therefore known rather than guessed.

The miniature genome, chrEX, 7 kb:

    DEMO1   + strand, three coding exons at 1001-1150, 1501-1650, 2001-2150
    DEMO2   - strand, two coding exons at 2601-2750, 3001-3150
    LINC00EX  a lincRNA at 4001-4150 and 4301-4450, no protein
    MSTRG.1   a single-exon transcript at 5601-5900 overlapping no gene,
              and more than --unannotated-pad away from the nearest one
    TE_INTRON a single-exon transcript at 1201-1450, inside DEMO1's intron:
              it overlaps no reference exon but does sit inside the gene
              span, so it is reached only by --unannotated-vs exon

What each example input is for:

    reference.gtf     the annotation. Exons, CDS and biotypes.
    assembled.gtf     what StringTie would hand you: DEMO1 with exon 2
                      skipped, which is a novel junction the annotation does
                      not have; DEMO2 unchanged; and MSTRG.1, which overlaps
                      no reference gene and so is the unannotated class.
    genome.fa         chrEX, matching both GTFs base for base.
    proteome.fa       the reference proteins, UniProt-style with GN=.
    tpm.tsv           one abundance per gene.
    counts_matrix.tsv four samples, two groups, for --matrix/--group.
    variants.vcf      five variants, one of each interesting kind.
    fusions.tsv       one Arriba-style in-frame fusion call.
"""
from __future__ import annotations

import importlib.util
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
AA20 = "ACDEFGHIKLMNPQRSTVWY"


def load_np():
    spec = importlib.util.spec_from_file_location(
        "novel_peptides", os.path.join(ROOT, "novel_peptides.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    np_ = load_np()
    codons = {}                      # amino acid -> every codon for it
    for c, aa in np_.CODONS.items():
        codons.setdefault(aa, []).append(c)
    first = {aa: sorted(cs)[0] for aa, cs in codons.items()}
    nt = lambda prot: "".join(first[x] for x in prot)

    random.seed(20261217)
    rp = lambda n: "".join(random.choice(AA20) for _ in range(n))
    filler = lambda n: "".join(random.choice("ACGT") for _ in range(n))

    # ---- proteins -------------------------------------------------------
    d1e1, d1e2, d1e3 = "M" + rp(49), rp(50), rp(50)
    demo1_prot = d1e1 + d1e2 + d1e3
    d2e1, d2e2 = "M" + rp(49), rp(50)
    demo2_prot = d2e1 + d2e2

    demo1_cds = nt(demo1_prot)       # 450 nt, three 150-nt exons
    demo2_cds = nt(demo2_prot)       # 300 nt, two 150-nt exons

    # DEMO2 is on the minus strand, so the genome carries the reverse
    # complement, and its exon 1 is the RIGHTMOST block.
    demo2_genomic = np_.revcomp(demo2_cds)

    # ---- the unannotated ORF ---------------------------------------------
    inter_prot = "M" + rp(60)
    inter_nt = nt(inter_prot)

    # ---- lincRNA: an ORF with no annotated protein -----------------------
    # One 9mer of this ORF is planted from frame +3 of DEMO1's transcript: a
    # frame nothing translates in vivo, and absent from the proteome. It is
    # the test that excluding lincRNA transcripts from the six-frame haystack
    # does not switch the check off: that peptide must still be dropped,
    # because its hit is in a CODING transcript.
    f3 = np_.translate(demo1_cds[2:])
    planted = next(f3[i:i + 9] for i in range(len(f3) - 8)
                   if set(f3[i:i + 9]) <= set(AA20)
                   and f3[i:i + 9] not in demo1_prot
                   and f3[i:i + 9] not in demo2_prot)
    linc_prot = "M" + rp(12) + planted + rp(12)
    linc_nt = nt(linc_prot)
    print(f"  planted in the lincRNA ORF, from frame +3 of DEMO1: {planted}")

    # ---- lay out chrEX ---------------------------------------------------
    g = []
    g.append(filler(1000))                       # 1-1000
    g.append(demo1_cds[:150])                    # 1001-1150  DEMO1 exon 1
    # An ORF inside DEMO1's intron, at 1201-1290. It overlaps no reference
    # EXON but sits inside the gene span, so it is the test case for
    # --unannotated-vs: excluded in gene mode, included in exon mode. This is
    # the TE case, where an intronic copy is as novel as an intergenic one.
    intronic_prot = "M" + rp(29)
    intronic_nt = nt(intronic_prot)
    g.append(filler(50))                         # 1151-1200
    g.append(intronic_nt)                        # 1201-1290
    g.append(filler(300 - len(intronic_nt)))     # 1291-1500
    g.append(demo1_cds[150:300])                 # 1501-1650  DEMO1 exon 2
    g.append(filler(350))                        # 1651-2000
    g.append(demo1_cds[300:])                    # 2001-2150  DEMO1 exon 3
    g.append(filler(450))                        # 2151-2600
    # DEMO2 is on the minus strand: the pipeline concatenates exons in
    # ascending genomic order and then reverse complements, so ascending
    # order has to spell revcomp(CDS) from its start.
    g.append(demo2_genomic[:150])                # 2601-2750  DEMO2 3' exon
    g.append(filler(250))                        # 2751-3000
    g.append(demo2_genomic[150:])                # 3001-3150  DEMO2 5' exon
    g.append(filler(850))                        # 3151-4000
    assert len(linc_nt) <= 150, "the lincRNA ORF must fit in exon 1"
    g.append((linc_nt + filler(300))[:150])      # 4001-4150  lincRNA exon 1
    g.append(filler(150))                        # 4151-4300
    g.append(filler(150))                        # 4301-4450  lincRNA exon 2
    # The intergenic transcript has to sit more than --unannotated-pad
    # (default 1 kb) away from every annotated gene, or it is treated as a
    # possible unannotated end of its neighbour rather than as a locus of its own.
    g.append(filler(1150))                       # 4451-5600
    g.append((inter_nt + filler(300))[:300])     # 5601-5900  unannotated
    g.append(filler(1100))                       # 5901-7000
    genome = "".join(g)
    assert len(genome) == 7000, len(genome)
    # the slices above must land where the GTF says they do
    assert genome[1000:1150] == demo1_cds[:150]
    assert genome[3000:3150] == demo2_genomic[150:]
    assert np_.revcomp(genome[2600:2750] + genome[3000:3150]) == demo2_cds

    def w(name, text):
        with open(os.path.join(HERE, name), "w") as fh:
            fh.write(text)
        print(f"wrote examples/{name}")

    w("genome.fa", ">chrEX\n" + "\n".join(
        genome[i:i + 60] for i in range(0, len(genome), 60)) + "\n")

    # ---- annotation ------------------------------------------------------
    def gtfline(chrom, feat, s, e, strand, tid, gid, extra=""):
        return (f'{chrom}\texample\t{feat}\t{s}\t{e}\t.\t{strand}\t0\t'
                f'gene_id "{gid}"; transcript_id "{tid}"; '
                f'gene_name "{gid}";{extra}\n')

    d1 = [(1001, 1150), (1501, 1650), (2001, 2150)]
    d2 = [(2601, 2750), (3001, 3150)]
    lincx = [(4001, 4150), (4301, 4450)]
    ref = ""
    for s, e in d1:
        ref += gtfline("chrEX", "exon", s, e, "+", "DEMO1-201", "DEMO1",
                       ' gene_type "protein_coding";')
        ref += gtfline("chrEX", "CDS", s, e, "+", "DEMO1-201", "DEMO1",
                       ' gene_type "protein_coding";')
    for s, e in d2:
        ref += gtfline("chrEX", "exon", s, e, "-", "DEMO2-201", "DEMO2",
                       ' gene_type "protein_coding";')
        ref += gtfline("chrEX", "CDS", s, e, "-", "DEMO2-201", "DEMO2",
                       ' gene_type "protein_coding";')
    for s, e in lincx:
        ref += gtfline("chrEX", "exon", s, e, "+", "LINC00EX-201",
                       "LINC00EX", ' gene_type "lincRNA";'
                                   ' transcript_type "lincRNA";')
    w("reference.gtf", ref)

    asm = ""
    # DEMO1 with exon 2 skipped: the novel junction (1150, 2001)
    for s, e in (d1[0], d1[2]):
        asm += gtfline("chrEX", "exon", s, e, "+", "MSTRG.1.1", "DEMO1")
    for s, e in d1:
        asm += gtfline("chrEX", "exon", s, e, "+", "MSTRG.1.2", "DEMO1")
    for s, e in d2:
        asm += gtfline("chrEX", "exon", s, e, "-", "MSTRG.2.1", "DEMO2")
    asm += gtfline("chrEX", "exon", 5601, 5900, "+", "MSTRG.3.1", "MSTRG.1")
    # inside DEMO1's intron: reached only by --unannotated-vs exon
    asm += gtfline("chrEX", "exon", 1201, 1450, "+", "MSTRG.4.1", "TE_INTRON")
    w("assembled.gtf", asm)

    # ---- proteome and transcript FASTA -----------------------------------
    def fasta(recs, width=60):
        out = []
        for name, seq in recs:
            out.append(">" + name)
            out += [seq[i:i + width] for i in range(0, len(seq), width)]
        return "\n".join(out) + "\n"

    w("proteome.fa", fasta([
        ("sp|E00001|DEMO1_HUMAN Example protein 1 GN=DEMO1", demo1_prot),
        ("sp|E00002|DEMO2_HUMAN Example protein 2 GN=DEMO2", demo2_prot)]))
    w("reference_transcripts.fa", fasta([
        ("DEMO1-201", demo1_cds), ("DEMO2-201", demo2_cds),
        ("LINC00EX-201", genome[4000:4150] + genome[4300:4450])]))

    # ---- abundance -------------------------------------------------------
    w("tpm.tsv", "gene_symbol\ttpm\nDEMO1\t84.2\nDEMO2\t31.7\n"
                 "LINC00EX\t12.4\nMSTRG.1\t6.9\nTE_INTRON\t4.3\n")
    w("counts_matrix.tsv",
      "gene_symbol\tWT_1\tWT_2\tMut_1\tMut_2\n"
      "DEMO1\t80.1\t88.3\t91.0\t84.2\n"       # expressed in both
      "DEMO2\t0.1\t0.0\t30.4\t33.0\n"         # unique to Mut
      "LINC00EX\t2.1\t1.8\t12.4\t14.9\n"      # differential
      "MSTRG.1\t0.0\t0.2\t6.9\t7.4\n"         # unique to Mut
      "TE_INTRON\t0.0\t0.0\t4.3\t0.0\n")      # on in one Mut sample only

    # ---- variants --------------------------------------------------------
    # Positions are 1-based genomic, as in a VCF. Each one is chosen so that
    # its effect is known.
    def aa_at(cds_offset):
        return demo1_prot[cds_offset // 3]

    # (a) missense in DEMO1 exon 2. CDS offset of genomic 1501 is 150, so
    #     codon 50 starts there. Change its first base to something that
    #     codes for a different residue.
    off_mis = 150
    ref_codon = demo1_cds[off_mis:off_mis + 3]
    alt_base = next(b for b in "ACGT"
                    if b != ref_codon[0]
                    and np_.CODONS.get(b + ref_codon[1:], "X") not in
                    (np_.CODONS[ref_codon], "*", "X"))
    v_mis = (1501, ref_codon[0], alt_base,
             f"{np_.CODONS[ref_codon]}{off_mis // 3 + 1}"
             f"{np_.CODONS[alt_base + ref_codon[1:]]}")

    # (b) synonymous in DEMO1 exon 1: third base of a codon, same residue.
    # Methionine and tryptophan have one codon each, so not every position
    # can carry a synonymous change: take the first that can.
    off_syn, syn_codon, syn_alt = None, None, None
    for off in range(30, 140, 3):
        c0 = demo1_cds[off:off + 3]
        alt = next((c[2] for c in codons[np_.CODONS[c0]]
                    if c[:2] == c0[:2] and c[2] != c0[2]), None)
        if alt:
            off_syn, syn_codon, syn_alt = off, c0, alt
            break
    assert syn_alt, "no synonymous third-base change available in exon 1"
    v_syn = (1001 + off_syn + 2, syn_codon[2], syn_alt, "synonymous")

    # (c) one-base deletion in DEMO2, which is on the minus strand: a
    #     frameshift, and a test that strand handling is right.
    #     The position is chosen so that the shifted frame runs on for a
    #     useful number of residues before the next stop: a frameshift whose
    #     novel tail is two amino acids long makes a poor example.
    def fs_tail(pos):
        """How many residues the deletion at `pos` makes novel."""
        gseq = genome[2600:2750] + genome[3000:3150]
        cds = np_.revcomp(gseq)
        exons = [(2601, 2750), (3001, 3150)]
        o1 = np_.genomic_to_tx(exons, pos, "-")
        o2 = np_.genomic_to_tx(exons, pos + 1, "-")
        if o1 is None or o2 is None:
            return -1, None
        off = min(o1, o2)
        mut = cds[:off] + np_.revcomp(genome[pos - 1]) + cds[off + 2:]
        prot = np_.translate(mut)
        stop = prot.find("*")
        prot = prot[:stop] if stop != -1 else prot
        return len(prot) - off // 3, off
    del_pos, best = None, -1
    for cand in range(3010, 3141):
        n, _ = fs_tail(cand)
        if n > best:
            del_pos, best = cand, n
    v_del = (del_pos, genome[del_pos - 1:del_pos + 1], genome[del_pos - 1],
             f"frameshift, {best} novel residues")
    print(f"  frameshift example at chrEX:{del_pos}: "
          f"{best} novel residues before the next stop")

    # (d) intronic: no CDS contains it, so it must be skipped and counted.
    v_int = (1300, genome[1299], "ACGT".replace(genome[1299], "")[0],
             "intronic")

    # (e) a call that did not pass filtering.
    v_filt = (2050, genome[2049], "ACGT".replace(genome[2049], "")[0],
              "low quality")

    vcf = ["##fileformat=VCFv4.2",
           "##source=example, built by examples/make_examples.py",
           "##reference=examples/genome.fa",
           '##FILTER=<ID=weak_evidence,Description="too few reads">',
           '##INFO=<ID=NOTE,Number=1,Type=String,Description="what this '
           'example variant is for">',
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
           '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele '
           'fraction">',
           "##contig=<ID=chrEX,length=7000>",
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR_1"]
    rows = [(v_mis, "PASS", "0/1", "0.42", "missense in DEMO1"),
            (v_syn, "PASS", "0/1", "0.38",
             "synonymous: the peptide is in the reference, so the novelty "
             "check drops it"),
            (v_del, "PASS", "0/1", "0.27",
             "one-base deletion in DEMO2 on the minus strand: frameshift"),
            (v_int, "PASS", "0/1", "0.31",
             "intronic: no CDS contains it, so it is skipped and counted"),
            (v_filt, "weak_evidence", "0/1", "0.05",
             "not PASS, so it is skipped unless you give --keep-filtered")]
    for (pos, r, alt, label), flt, gt, af, note in rows:
        vcf.append(f"chrEX\t{pos}\t.\t{r}\t{alt}\t60\t{flt}\t"
                   f"NOTE={note.replace(' ', '_')}\tGT:AF\t{gt}:{af}")
    w("variants.vcf", "\n".join(vcf) + "\n")

    # ---- a fusion call ---------------------------------------------------
    # Arriba's columns, with the ones this tool reads filled in. The fused
    # protein is the first 30 residues of DEMO1 joined to a stretch that is
    # not in the reference, so the peptides spanning the join are novel and
    # the ones either side of it are not.
    tail = rp(30)
    fus_cols = ["#gene1", "gene2", "strand1(gene/fusion)",
                "strand2(gene/fusion)", "breakpoint1", "breakpoint2",
                "site1", "site2", "type", "split_reads1", "split_reads2",
                "discordant_mates", "coverage1", "coverage2", "confidence",
                "reading_frame", "tags", "retained_protein_domains",
                "closest_genomic_breakpoint1", "closest_genomic_breakpoint2",
                "gene_id1", "gene_id2", "transcript_id1", "transcript_id2",
                "direction1", "direction2", "filters", "fusion_transcript",
                "peptide_sequence", "read_identifiers"]
    fus_row = ["DEMO1", "DEMO2", "+/+", "-/-", "chrEX:1150", "chrEX:3100",
               "splice-site", "splice-site", "translocation", "14", "11",
               "23", "61", "44", "high", "in-frame", ".", ".", ".", ".",
               "DEMO1", "DEMO2", "DEMO1-201", "DEMO2-201", "downstream",
               "upstream", ".", ".",
               demo1_prot[:30] + "|" + tail, "."]
    w("fusions.tsv", "\t".join(fus_cols) + "\n" + "\t".join(fus_row) + "\n")

    print("\nthe example dataset is self-consistent by construction: "
          "the GTFs, the genome and the VCF all refer to the same chrEX")
    return 0


if __name__ == "__main__":
    sys.exit(main())
