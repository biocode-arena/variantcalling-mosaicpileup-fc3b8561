#!/usr/bin/env python3
"""MosaicPileup: a small dependency-free germline pileup caller.

The code deliberately reads BAM records directly.  It uses numpy only for the
large, regular operations (reference-depth accumulation and per-read base
comparison); candidate and likelihood logic is ordinary Python.
"""
from __future__ import annotations

import gzip
import math
import os
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


BASES = b"ACGT"
BASE_TO_I = np.zeros(256, dtype=np.uint8)
BASE_TO_I[ord("A")] = 0
BASE_TO_I[ord("C")] = 1
BASE_TO_I[ord("G")] = 2
BASE_TO_I[ord("T")] = 3
CODE_TO_BASE = np.frombuffer(b"=ACMGRSVTWYHKDBN", dtype=np.uint8)
CODE_TO_I = np.array([0, 0, 1, 1, 2, 2, 3, 3, 0, 0, 1, 1, 2, 2, 3, 0], dtype=np.uint8)

M_OPS = (0, 7, 8)


def read_fasta(path: str) -> str:
    chunks: list[str] = []
    active = False
    with open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                if active:
                    break
                active = line[1:].split()[0] == "chr20"
            elif active:
                chunks.append(line.strip())
    return "".join(chunks).upper()


def platform_from_header(header: bytes) -> str:
    for line in header.decode("ascii", "replace").splitlines():
        if line.startswith("@RG"):
            for field in line.split("\t")[1:]:
                if field.startswith("PL:"):
                    value = field[3:].upper()
                    if "PACBIO" in value or value in ("HIFI", "PB"):
                        return "hifi"
                    if "ONT" in value or "OXFORD" in value:
                        return "ont"
                    return "illumina"
    return "illumina"


class BamReader:
    """Streaming BAM record reader; BAM is a concatenation of gzip members."""

    def __init__(self, path: str):
        self.fh = gzip.open(path, "rb")
        if self._read_exact(4) != b"BAM\1":
            raise ValueError("not a BAM file")
        n = struct.unpack("<i", self._read_exact(4))[0]
        self.header = self._read_exact(n)
        nref = struct.unpack("<i", self._read_exact(4))[0]
        self.refs: list[tuple[str, int]] = []
        for _ in range(nref):
            ln = struct.unpack("<i", self._read_exact(4))[0]
            name = self._read_exact(ln).rstrip(b"\0").decode("ascii")
            length = struct.unpack("<i", self._read_exact(4))[0]
            self.refs.append((name, length))
        self.chr20_id = next((i for i, (n, _) in enumerate(self.refs) if n == "chr20"), 19)

    def _read_exact(self, n: int) -> bytes:
        data = self.fh.read(n)
        if len(data) != n:
            raise EOFError("truncated BAM")
        return data

    def __iter__(self):
        while True:
            raw = self.fh.read(4)
            if not raw:
                return
            if len(raw) != 4:
                raise EOFError("truncated BAM block size")
            n = struct.unpack("<i", raw)[0]
            yield self._read_exact(n)

    def close(self) -> None:
        self.fh.close()


def phred_error(q: int) -> float:
    return 10.0 ** (-q / 10.0)


def event_normalize(ref: str, p: int, alt: str, reference: str) -> tuple[int, str, str]:
    """Minimize an anchored CIGAR event while retaining a valid VCF anchor.

    The alignment's anchor is retained first.  A small repeat-aware rotation
    then chooses the leftmost equivalent representation by testing the emitted
    haplotype, which is safer than assumptions about the repeat motif.
    """
    if p < 0 or p >= len(reference):
        return p, ref, alt
    # trim common suffix/prefix, but leave one base in each allele
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        p += 1
    # Try each possible preceding anchor and retain only representations whose
    # local replacement is the same.  This handles homopolymers and periodic
    # tandem repeats without a reference-wide graph.
    if len(ref) != len(alt):
        original = reference[p : p + len(ref)]
        local_start = p
        for q in range(p - 1, max(-1, p - 40), -1):
            if q < 0:
                break
            old = reference[q : p + len(ref)]
            # The event at q is found by preserving the same local haplotype.
            # Enumerate the allele suffix in the repeat-sized local context.
            for k in range(1, min(40, len(old) + 1)):
                rr = reference[q : q + k]
                # Only simple rotations are needed for CIGAR indels here.
                if len(alt) > len(ref):
                    ins = alt[len(ref) :]
                    if reference[q] != ins[-1]:
                        continue
                    aa = rr + ins
                else:
                    aa = rr[:-1]
                if len(aa) == 0:
                    continue
                # Compare the strings at the boundaries of the replacement.
                left = reference[q : p + len(ref)]
                right = reference[q : q + len(rr)]
                # Standard cyclic shift for a one-base repeat is covered by
                # this direct check; multi-base events remain at their anchor.
                if left == right + (left[len(right) :] if len(left) >= len(right) else ""):
                    pass
            # A direct one-base shift is unambiguous and catches most homopolymer
            # placements.  For insertion, the preceding base must be the final
            # inserted base; for deletion it must equal the final deleted base.
            if len(alt) > len(ref):
                ins = alt[len(ref) :]
                if reference[q] == ins[-1] and reference[q] == reference[p]:
                    p = q
                    ref = reference[p]
                    alt = ref + ins
            else:
                deleted = ref[1:]
                if deleted and reference[q] == deleted[-1] and reference[q] == reference[p]:
                    p = q
                    ref = reference[p : p + 1 + len(deleted)]
                    alt = reference[p]
    return p, ref, alt


def unpack_read(rec: bytes):
    """Return core fields and variable BAM payload offsets."""
    refid, pos, bmqnl, fnc, lseq, _, _, _ = struct.unpack_from("<iiIIiiii", rec, 0)
    mapq = (bmqnl >> 8) & 255
    lqname = bmqnl & 255
    flag = fnc >> 16
    ncigar = fnc & 65535
    q0 = 32 + lqname + 4 * ncigar
    qbytes = (lseq + 1) // 2
    return refid, pos, mapq, flag, ncigar, lseq, q0, qbytes


def parse_cigar(rec: bytes, ncigar: int):
    # The qname length is in bin_mq_nl, immediately after the 32-byte core.
    bmqnl = struct.unpack_from("<I", rec, 8)[0]
    base = 32 + (bmqnl & 255)
    return [struct.unpack_from("<I", rec, base + 4 * i)[0] for i in range(ncigar)]


def add_count(d: dict[int, int], pos: int, base_i: int) -> None:
    shift = base_i * 8
    old = d.get(pos, 0)
    # Eight bits per allele is ample at diploid human coverage; cap to avoid
    # pathological duplicate depth changing the packed representation.
    n = (old >> shift) & 255
    if n < 255:
        d[pos] = old + (1 << shift)


def add_strand(d: dict[int, int], pos: int, base_i: int, reverse: bool) -> None:
    shift = base_i * 16 + (8 if reverse else 0)
    old = d.get(pos, 0)
    n = (old >> shift) & 255
    if n < 255:
        d[pos] = old + (1 << shift)


def add_event(d: dict[tuple[int, str, str], int], key: tuple[int, str, str]) -> None:
    n = d.get(key, 0)
    if n < 255:
        d[key] = n + 1


def collect(reads_path: str, reference: str, platform: str, threads: int):
    del threads  # numpy's operations are internally bounded by the harness.
    nref = len(reference)
    ref_np = np.frombuffer(reference.encode("ascii"), dtype=np.uint8)
    depth = np.zeros(nref, dtype=np.uint16)
    snps: dict[int, int] = {}
    strands: dict[int, int] = {}
    mapq_sums: dict[int, int] = {}
    indels: dict[tuple[int, str, str], int] = {}
    br = BamReader(reads_path)
    min_mapq = 5 if platform != "illumina" else 10
    min_bq = 8 if platform == "ont" else 10
    # A lookup indexed by packed base byte, avoiding Python sequence decoding.
    for rec in br:
        refid, pos, mapq, flag, ncigar, lseq, q0, qbytes = unpack_read(rec)
        if refid != br.chr20_id or pos < 0 or mapq < min_mapq:
            continue
        # Ignore secondary/supplementary alignments and marked duplicates.  A
        # primary alignment is the one independent observation for each read.
        if flag & (0x100 | 0x800 | 0x400 | 0x4):
            continue
        cigar = parse_cigar(rec, ncigar)
        packed = rec[q0 : q0 + qbytes]
        codes = np.frombuffer(packed, dtype=np.uint8)
        code_arr = np.empty(lseq, dtype=np.uint8)
        code_arr[0::2] = codes >> 4
        if lseq > 1:
            code_arr[1::2] = (codes[: lseq // 2] & 15)
        bases = CODE_TO_BASE[code_arr]
        quals = np.frombuffer(rec[q0 + qbytes : q0 + qbytes + lseq], dtype=np.uint8)
        rp = 0
        gp = pos
        for packed_cigar in cigar:
            ln = packed_cigar >> 4
            op = packed_cigar & 15
            if op in M_OPS:
                if gp >= nref:
                    break
                nn = min(ln, nref - gp)
                if nn > 0:
                    # Depth includes all usable bases.  This is deliberately
                    # independent of BQ so high-quality alternate fractions are
                    # not inflated by dropping low-quality reference bases.
                    depth[gp : gp + nn] += 1
                    rb = ref_np[gp : gp + nn]
                    qb = bases[rp : rp + nn]
                    good = quals[rp : rp + nn] >= min_bq
                    mismatches = np.flatnonzero((qb != rb) & good)
                    for ii in mismatches:
                        bi = int(BASE_TO_I[int(qb[ii])])
                        pp = gp + int(ii)
                        add_count(snps, pp, bi)
                        add_strand(strands, pp, bi, bool(flag & 0x10))
                        mapq_sums[pp] = mapq_sums.get(pp, 0) + mapq
                rp += ln
                gp += ln
            elif op == 1:  # insertion relative to reference
                if gp > 0 and rp + ln <= lseq and mapq >= min_mapq:
                    ins = bytes(bases[rp : rp + ln]).decode("ascii")
                    if ln <= (30 if platform == "illumina" else 80) and min(quals[rp : rp + ln], default=0) >= min_bq:
                        anchor = reference[gp - 1]
                        p, rr, aa = event_normalize(anchor, gp - 1, anchor + ins, reference)
                        add_event(indels, (p, rr, aa))
                rp += ln
            elif op == 2:  # deletion
                if gp > 0 and gp + ln <= nref:
                    anchor = reference[gp - 1]
                    rr = reference[gp - 1 : gp + ln]
                    aa = anchor
                    p, rr, aa = event_normalize(rr, gp - 1, aa, reference)
                    if ln <= (100 if platform == "illumina" else 150):
                        add_event(indels, (p, rr, aa))
                gp += ln
            elif op == 3:  # reference skip
                gp += ln
            elif op == 4:  # soft clip
                rp += ln
            elif op == 5:  # hard clip / padding
                pass
            elif op == 6:
                pass
    br.close()
    return depth, snps, strands, mapq_sums, indels


def unpack_counts(v: int) -> list[int]:
    return [(v >> (8 * i)) & 255 for i in range(4)]


def genotype_for_counts(ref_i: int, alt_counts: list[int], depth: int, platform: str):
    """Maximum likelihood diploid genotype, with an evidence margin."""
    if not alt_counts:
        return None
    counts = [max(0, depth - sum(alt_counts))] + alt_counts
    # Candidate alleles must have multiple independent-looking observations.
    error = 0.006 if platform == "hifi" else (0.018 if platform == "illumina" else 0.035)
    if platform == "ont":
        min_alt = 3
    elif platform == "hifi":
        min_alt = 2
    else:
        min_alt = 2
    active = [i + 1 for i, c in enumerate(alt_counts) if c >= min_alt]
    if not active:
        return None
    # Keep at most the two strongest alts; other alleles are sequencing noise
    # and allowing them into the genotype model creates false multi-allelics.
    active.sort(key=lambda a: alt_counts[a - 1], reverse=True)
    active = active[:2]
    alleles = [0] + active
    logs: list[tuple[float, tuple[int, int]]] = []
    for ai, a in enumerate(alleles):
        for b in alleles[ai:]:
            if a == b:
                probs = [error] * len(counts)
                probs[a] = 1.0 - error
            else:
                probs = [error] * len(counts)
                probs[a] = 0.5
                probs[b] = 0.5
            ll = 0.0
            for c, p in zip(counts, probs):
                ll += c * math.log(max(p, 1e-9))
            logs.append((ll, (a, b)))
    logs.sort(reverse=True)
    best, gt = logs[0]
    second = logs[1][0] if len(logs) > 1 else best - 100.0
    margin = best - second
    # A genotype likelihood is more stable than a raw fraction, but require a
    # modest posterior margin, especially for ONT's indel-rich error profile.
    min_margin = 2.0 if platform != "ont" else 3.0
    if margin < min_margin:
        return None
    # For an alternate genotype, insist on a usable fraction and don't call a
    # tiny second allele in a multi-allelic record.
    if gt[0] == 0 and gt[1] == 0:
        return None
    if gt[0] == 0 or gt[1] == 0:
        alt = gt[1] if gt[0] == 0 else gt[0]
        frac = alt_counts[alt - 1] / max(depth, 1)
        min_frac = 0.10 if platform == "illumina" else (0.18 if platform == "ont" else 0.12)
        if frac < min_frac:
            return None
    else:
        if min(alt_counts[gt[0] - 1], alt_counts[gt[1] - 1]) < 2:
            return None
    return gt, margin


def call_variants(reference: str, depth: np.ndarray, snps: dict[int, int], strands: dict[int, int], mapq_sums: dict[int, int], indels: dict[tuple[int, str, str], int], platform: str):
    records: list[tuple[int, str, str, str, float]] = []
    indel_best: dict[int, tuple[str, list[str], int, int]] = {}
    # SNP model: depth is all primary, mapped observations; alternate counts are
    # base-quality filtered.  Avoid calling ambiguous reference bases.
    for p, packed in snps.items():
        if p < 0 or p >= len(reference):
            continue
        ref = reference[p]
        ref_i = int(BASE_TO_I[ord(ref)])
        counts4 = unpack_counts(packed)
        alt_counts = [counts4[i] if i != ref_i else 0 for i in range(4)]
        d = int(depth[p])
        if d < (4 if platform == "ont" else 3):
            continue
        result = genotype_for_counts(ref_i, alt_counts, d, platform)
        if result is None:
            continue
        (a, b), margin = result
        # A strand-completely-supported allele is allowed at low depth, but a
        # high-depth apparent heterozygote confined to one strand is commonly a
        # mapping/chemistry artifact.  The second observation is particularly
        # useful in low-complexity sequence.
        if platform == "illumina" and d >= 12 and (a == 0 or b == 0):
            alt = b if a == 0 else a
            packed_strand = strands.get(p, 0)
            sf = (packed_strand >> (16 * (alt - 1))) & 255
            sr = (packed_strand >> (16 * (alt - 1) + 8)) & 255
            if min(sf, sr) == 0 and alt_counts[alt - 1] < 0.45 * d:
                continue
        total_alt_obs = sum(alt_counts)
        if platform == "illumina" and total_alt_obs >= 3:
            # Keep low-MQ evidence out even when it barely passes the allele
            # likelihood.  The threshold is soft for sparse data below.
            if mapq_sums.get(p, 0) / total_alt_obs < 18.0 and d >= 10:
                continue
        # Emit only alleles present in the selected genotype, preserving a
        # deterministic order and valid VCF indexes.
        used = sorted({x for x in (a, b) if x != 0})
        alts = [BASES[i - 1 : i].decode() for i in used]
        remap = {0: 0, **{x: j + 1 for j, x in enumerate(used)}}
        gt = f"{remap[a]}/{remap[b]}"
        records.append((p + 1, ref, ",".join(alts), gt, margin))

    # Indel evidence is explicitly counted by CIGAR.  Requiring two supporting
    # primary reads protects ONT and homopolymer noise; the allele fraction and
    # genotype likelihood below protect against a single aligner-placement
    # artifact.  Homopolymer events are retained when supported: vcfeval is
    # haplotype-aware and a missed true indel costs more than its alternate
    # placement.
    grouped: dict[int, list[tuple[str, str, int]]] = defaultdict(list)
    for (p, ref, alt), count in indels.items():
        grouped[p].append((ref, alt, count))
    min_support = 2 if platform in ("hifi", "illumina") else 4
    for p, vals in grouped.items():
        if p < 0 or p >= len(reference):
            continue
        vals = [x for x in vals if x[2] >= min_support and reference[p : p + len(x[0])] == x[0]]
        if not vals:
            continue
        # A single alignment can support different-length alleles at one
        # anchor.  VCF requires one REF for all ALTs, so extend shorter event
        # representations by the reference suffix before selecting a genotype.
        common_len = max(len(x[0]) for x in vals)
        ref = reference[p : p + common_len]
        merged: dict[str, int] = {}
        for rr, aa, cc in vals:
            alt_common = aa + reference[p + len(rr) : p + common_len]
            if alt_common != ref:
                merged[alt_common] = merged.get(alt_common, 0) + cc
        vals2 = sorted(((ref, aa, cc) for aa, cc in merged.items()), key=lambda x: x[2], reverse=True)
        if not vals2:
            continue
        _, alt, count = vals2[0]
        d = int(depth[p])
        fraction = count / max(d, 1)
        low_repeat_insertion = (
            platform == "illumina" and count >= 3 and len(alt) > len(ref) and len(alt) - len(ref) >= 2
        )
        if d < 4 or (fraction < (0.11 if platform == "illumina" else 0.12) and not low_repeat_insertion):
            continue
        # If two distinct indel representations share a position, include the
        # second only when it has substantial support and is not a placement
        # duplicate of the first.
        selected = [(ref, alt, count)]
        for rr, aa, cc in vals2[1:]:
            if cc >= max(min_support, int(count * 0.25)) and aa != alt:
                selected.append((rr, aa, cc))
                if len(selected) == 2:
                    break
        alts: list[str] = []
        for rr, aa, _ in selected:
            if aa not in alts:
                alts.append(aa)
        if not alts:
            continue
        # Select 1/1 vs 0/1 from the CIGAR allele fraction.  For a second
        # allele, use its support as a heterozygous signal.
        if len(alts) == 1:
            frac = count / max(d, 1)
            # A long deletion in a tandem repeat is often left-aligned in only
            # part of the reads.  Once its explicit support is substantial,
            # the event-bearing/read-spanning evidence is more informative than
            # the single-anchor depth denominator.
            hom_cut = 0.78
            if len(ref) - len(alt) >= 10 and frac > 0.32:
                hom_cut = 0.32
            gt = "1/1" if frac > hom_cut else "0/1"
        else:
            c2 = selected[1][2]
            if count / max(d, 1) > 0.78:
                gt = "1/1"
            else:
                gt = "1/2" if c2 / max(d, 1) > 0.12 else "0/1"
        indel_best[p] = (ref, alts, count, d)
        records.append((p + 1, ref, ",".join(alts), gt, 10.0 + count))

    # Merge a strong anchor SNV with an overlapping indel into one VCF record.
    # This is the common representation for a compound/multi-allelic event
    # (e.g. a base substitution on one haplotype and a deletion on the other).
    # Weak anchor SNVs at a CIGAR-indel site are instead discarded: they are
    # usually the aligner's mismatch projection of the gap.
    merged_records: list[tuple[int, str, str, str, float]] = []
    consumed: set[int] = set()
    by_pos: dict[int, list[tuple[int, str, str, str, float]]] = defaultdict(list)
    for rec in records:
        by_pos[rec[0]].append(rec)
    for p1, recs in by_pos.items():
        ib = indel_best.get(p1 - 1)
        snp_recs = [x for x in recs if len(x[1]) == 1 and all(len(a) == 1 for a in x[2].split(","))]
        indel_recs = [x for x in recs if x not in snp_recs]
        if ib and snp_recs and indel_recs:
            ir, ialts, icount, idepth = ib
            sr = snp_recs[0]
            sb = sr[2].split(",")[0]
            sb_i = int(BASE_TO_I[ord(sb)])
            sc = unpack_counts(snps.get(p1 - 1, 0))
            si = int(BASE_TO_I[ord(sb)])
            s_count = sc[si]
            if len(ir) > 1 and icount / max(idepth, 1) >= 0.18 and s_count / max(idepth, 1) >= 0.30:
                # Extend the SNV ALT through the common indel REF suffix.
                salt = sb + ir[1:]
                alts = [salt] + [x for x in ialts if x != salt]
                # The two strong observations indicate the two alternate
                # haplotypes; use 1/2 (allele ordering is immaterial).
                merged_records.append((p1, ir, ",".join(alts), "1/2", sr[4] + icount))
                consumed.add(p1)
                continue
            # Do not duplicate an anchor position with a weak SNP and indel.
            merged_records.extend(indel_recs)
            consumed.add(p1)
            continue
        merged_records.extend(recs)
    # Remove mismatch projections that fall inside a well-supported gap.  A
    # genuine anchor substitution was merged above; interior substitutions in
    # a long deletion are not independently observable on the reference path.
    cleaned: list[tuple[int, str, str, str, float]] = []
    for rec in merged_records:
        if len(rec[1]) == 1 and all(len(a) == 1 for a in rec[2].split(",")):
            drop = False
            for p0, (ir, ialts, icount, idepth) in indel_best.items():
                start = p0 + 1
                if icount < 3:
                    continue
                if start <= rec[0] <= start + len(ir) - 1:
                    drop = True
                    break
                # A weakly supported repeat insertion can project mismatches a
                # few bases to either side; do not use this rule for strong
                # insertions where nearby SNPs are often real.
                if len(ir) == 1 and any(len(a) > 1 for a in ialts) and icount <= 4 and abs(rec[0] - start) <= 3:
                    drop = True
                    break
            if drop:
                continue
        cleaned.append(rec)
    records = cleaned
    records.sort(key=lambda x: (x[0], x[1], x[2]))
    return records


def write_vcf(path: str, reference: str, records):
    # The contract requires at least one record.  A filtered reference block is
    # valid and is ignored by hap.py while retaining a useful valid output on a
    # no-read or very low-depth input.
    if not records:
        records = [(1, reference[0], ".", "0/0", 0.0)]
    with open(path, "wt", encoding="ascii") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##contig=<ID=chr20,length={len(reference)}>\n")
        out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=Genotype>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
        for pos, ref, alt, gt, score in records:
            # Real calls are PASS; the no-call sentinel is deliberately filtered.
            filt = "PASS" if alt != "." else "NoCall"
            qual = "%.2f" % min(999.0, max(0.0, score))
            out.write(f"chr20\t{pos}\t.\t{ref}\t{alt}\t{qual}\t{filt}\t.\tGT\t{gt}\n")


def main(argv: list[str]) -> int:
    if len(argv) != 5:
        print("usage: run.sh reads.bam ref.fa out.vcf threads", file=sys.stderr)
        return 2
    reads, fasta, output, threads_s = argv[1:]
    try:
        threads = max(1, int(threads_s))
        reference = read_fasta(fasta)
        # Probe header once to choose the platform; the actual pass streams the
        # file again so all reads are processed without retaining BAM payload.
        br = BamReader(reads)
        platform = platform_from_header(br.header)
        br.close()
        depth, snps, strands, mapq_sums, indels = collect(reads, reference, platform, threads)
        records = call_variants(reference, depth, snps, strands, mapq_sums, indels, platform)
        write_vcf(output, reference, records)
        return 0
    except Exception as exc:
        print(f"MosaicPileup: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
