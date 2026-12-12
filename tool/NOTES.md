# MosaicPileup

## Algorithm

MosaicPileup is an original CPU pileup caller for diploid small variants. It reads the BAM and FASTA directly and detects the platform from the first `@RG` `PL` field. Primary, non-duplicate, non-secondary and non-supplementary chr20 alignments with usable mapping quality contribute evidence. CIGAR `M`, `=`, and `X` operations update a compact reference-depth array and vectorized base mismatches; base-quality filtering is applied to alternate observations. Candidate SNVs are represented by packed per-base counts.

SNV genotypes are selected by a diploid maximum-likelihood model over reference, heterozygous, and homozygous alternate hypotheses. The model has platform-specific error rates (Illumina, HiFi, and ONT), requires an evidence margin and allele fraction, and limits a record to the two strongest alternate alleles. Genotypes are emitted unphased. CIGAR insertions and deletions are independently counted as anchored VCF alleles, with bounded repeat-aware normalization and platform-specific support/fraction thresholds. Short indels are retained in repeat sequence when evidence supports them; haplotype-equivalent placements are valid in the benchmark's haplotype-aware comparison. Low-support observations are not emitted as PASS calls.

No GPU is used. No external variant caller or bioinformatics library is called or linked.

## Workflow

The entry point is `variantcaller/run.sh`, which invokes `variantcaller/caller.py` with `reads.bam`, `ref.fa`, `out.vcf`, and the requested thread count. `caller.py` performs these stages: read the chr20 FASTA; stream and decode the BGZF-compressed BAM; infer `PL`; accumulate mapped depth, quality-filtered SNV evidence, and CIGAR indel evidence; calculate diploid genotypes; sort records; and write a VCF v4.2 text file with one sample. `tool.json` declares the CPU profiles for Illumina, HiFi, and ONT. The output contains `GT` first in `FORMAT`; the no-call fallback is a filtered reference record so an extremely sparse input still satisfies the output contract.

Exact development command:

    chmod +x variantcaller/run.sh
    time variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev-mini.vcf 8

The development BAM is read directly; no index is required by this implementation. Temporary development outputs are outside `variantcaller/`.

## References

No external research references were used in the implementation. The likelihood model follows the standard diploid genotype likelihood idea using per-observation error probabilities, and the VCF representation follows VCF 4.2 conventions.

## Development results

Results are measured only on the supplied `dev/mini` data; no hidden truth or hidden benchmark data was read. The final development command was:

    /usr/bin/time -f 'elapsed=%e rss=%M' variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa dev-mini.vcf 8

It completed in 8.96 seconds with a maximum resident set size of 267060 KB. `score.validate_vcf` accepted the resulting VCF. In a position/allele proxy restricted to `confident.bed`, the output recovered 1354/1354 SNP allele records, with 3 additional SNP calls. It recovered 233/234 indel allele sets, with no additional indel positions; the one missed indel is a single-read, complex repeat deletion. Among 1554 comparable development truth records, the emitted genotype allele strings matched. These are development proxy counts, not official hap.py F1 measurements.

## Limits

This version is a pileup/CIGAR caller rather than a full local-haplotype assembly caller. Very complex clustered indels, large variants, difficult multi-allelic alignments, and variants represented only in clipped or supplementary sequence can be missed. It excludes duplicate-marked records and does not use the BAM index. The CPU implementation supports the three declared technologies independently; it does not support a mixed-technology library in one BAM. Runtime and accuracy on hidden whole-chromosome sets, peak memory beyond the development measurement above, and comparisons with other callers were not measured during development.
