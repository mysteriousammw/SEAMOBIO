# SEAMOBIO analysis catalogue: the bigger picture (7 Dec 2026 draft)

Today the site covers one family: sequence-level analysis of a few sequences (check, align, tree, variants from an alignment, BLAST, domains).
Working bioinformaticians also handle raw instrument output. This page lists what to add, which free tool does it, what a correct answer looks like, and what has been tested so far.
Status words: TESTED = run here against a known answer; PLANNED = not run yet.

## Tier 1: runs on a small server (2 cores, 7 GB), minutes per job
| Data | Analysis | Free tool (version to pin) | Truth to test against | Status |
|---|---|---|---|---|
| Sanger .ab1 | Read trace, base quality, trim ends, export FASTA | Biopython (abi parser) | Biopython's own test files | Parsing works on 3730 file (1,165 bases, mean Q 44.8, 1,076 kept after trimming); the 310-instrument file has no quality values (all 0), so the site must say so or re-call bases |
| Sanger .ab1 | Quality trim, mixed-peak flags, SNV and indel list against a reference (either strand) | `seamobio-sanger-report.py` (Biopython) | Real trace with injected, known edits in the reference | TESTED on one real trace: 60 of 60 SNVs and all 10 indel events found, no false calls (5 seeds, both strands). Self-consistency test; accuracy of the instrument's own base calls and heterozygous-peak thresholds is NOT validated |
| Sanger .ab1 | Forward + reverse contig, Tracy-style comparison | Tracy | Tracy's test traces (not found on GitHub raw) | PLANNED |
| Short sequences | Primer and adapter removal, noise removal | Cutadapt | Spiked adapters in simulated reads | PLANNED |
| Protein / DNA sets | Alignment, trees, model choice, BLAST, domains | MAFFT, IQ-TREE 2, BLAST+ | Paper data, BAliBASE, Zika, NCBI website | TESTED (see validation log) |
| Small genome NGS (virus, plasmid, up to ~100 kb) | Read QC and trimming, mapping, variant calling | fastp, BWA-MEM, samtools, bcftools | Simulated reads from a mutated reference | TESTED: 46 known variants (40 SNVs, 6 indels), 3 seeds, 30x: recall 1.000, precision 1.000 each time |

## Tier 2: needs more memory or time (university VM), hours per job
| Data | Analysis | Free tool | Truth to test against | Status |
|---|---|---|---|---|
| Bacterial/viral Illumina reads | De novo assembly, assembly quality | SPAdes, QUAST | Public reference genomes (assembly vs known genome) | PLANNED (SPAdes installed here) |
| Long reads (Nanopore, PacBio) | Assembly, polishing, mapping | Flye, minimap2 | Public benchmark reads | PLANNED |
| RNA-seq | Mapping, counts, differential expression | HISAT2 or STAR, Salmon, DESeq2 | Published count tables with known fold changes | PLANNED |
| Amplicon (16S, ITS) | Denoising, taxonomy | DADA2 or QIIME 2 | Mock-community datasets | PLANNED |
| Metagenomes | Taxonomic classification | Kraken2, Bracken | Mock communities | PLANNED |
| Variant annotation | Effect of each variant on genes | SnpEff | Known variants with documented effects | PLANNED |
| Report | One HTML summary of all steps | MultiQC | n/a | PLANNED |

## Not realistic without a bigger server
Human whole-genome or exome calling (GATK, DeepVariant): hundreds of GB of reference, hours to days per sample, tens of GB RAM. Offer as "bring your own server" workflow files (Nextflow, nf-core) instead of running them on the site.

## Rules for adding anything to the site
1. A tool enters the catalogue only after a test with a known answer (published data, a simulation with exact truth, or agreement with the tool's own website), and the test script goes into the project.
2. Every results page prints tool versions and parameters (the NCBI protein check showed that unlisted parameters explain apparent disagreement).
3. Each input type gets size limits stated on the submit form; anything larger is routed to the VM queue or refused with a clear message.
4. Simulated tests prove the wiring is correct, not that real data (messy, repetitive, contaminated) will behave: add one real public dataset per data type before release.

## Next steps (in order)
1. Sanger: wire the report script into the job engine; find a second real trace with a published answer (Tracy's own examples were not reachable); add forward/reverse contigs.
2. NGS tier 1: add adapter trimming and a real public read set (nf-core test data) beside the simulation.
3. Decide Tier 2 scope with the supervisor once a VM is confirmed.
