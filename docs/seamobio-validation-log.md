# SEAMOBIO validation log (updated 7 Dec 2026)

Purpose: check that the tools behind the site give correct results, compare them with a published paper's own data, and record every gap.
One-command check against the paper: `seamobio-run-validation.sh` (about 80 s; prints PASS or FAIL per check).

## Environment
MAFFT 7.505, IQ-TREE 2.0.7, BLAST+ 2.12.0, Cutadapt 5.2, Biopython 1.88, numpy 2.5.3, scipy 1.18.1, pyvolve 1.1.0. These are distro or pip versions. The deployed server must pin official releases, and every results page must print the versions that ran. Machine: 2 cores, 7 GB RAM.

## Paper used
Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS. ModelFinder: fast model selection for accurate phylogenetic estimates. Nat Methods 14(6):587-589 (2017). doi 10.1038/nmeth.4285, PMID 28481363. Journal impact factor 28.2 (2025), per Nature's own page citing Clarivate. (Molecular Biology and Evolution was rejected: OUP lists 5.3 for 2024.)
Data source: the paper's project page (iqtree.github.io/ModelFinder), whose files are in the GitHub repository iqtree/iqtree.github.io under ModelFinder/. Retrieved: Figure_2.zip (md5 57257cfcc728360059de9f7b4a5297cc) and Supplementary_Table_1.zip (md5 91c4ebab7090276999bb742a52e5a2af). Not retrievable (404 on every path tried): Figure_1.zip and Table_1.zip.

## A. Match with the paper's own data (Figure 2: 353-species protein alignment, 6,597 sites)
Method: each of the paper's six models is fitted with IQ-TREE 2.0.7 on that model's own published tree (Six_Trees.nwk, same order as its BIC labels), parameters and branch lengths optimised. A full tree search was not run (the paper's runs used 10-core nodes and up to 80 hours).

1. Tree distances among the paper's six trees: my 6 x 6 matrix is identical to its TreeDist printout (all 36 entries, maximum 66).
2. BIC per model:

| Model | Paper (tree label) | This run | Difference |
|---|---|---|---|
| WAG+I+G5 | 3,896,739.8243 | 3,896,739.8463 | +0.02 |
| LG+I+G5 | 3,865,145.8935 | 3,865,145.7631 | -0.13 |
| LG+I+G4 | 3,873,249.5287 | 3,873,249.3966 | -0.13 |
| LG+G4 | 3,876,336.0315 | 3,876,335.8964 | -0.14 |
| LG+G14 | 3,855,698.6444 | 3,855,698.5759 | -0.07 |
| LG+R14 | 3,854,989.8112 (table: 3,855,046.0) | about 3,855,022 (see below) | not matched exactly |

LG+R14: the run was stopped at round 16 of the free-rate optimisation (log-likelihood -1,924,305.59, still gaining under 1 unit per round). The BIC above is computed by me from that log-likelihood with 729 parameters, using the same formula that reproduces IQ-TREE's reported LG+G14 BIC exactly. It is an estimate, not an IQ-TREE-reported value. The paper itself warns that these models stall in local optima and repeats each analysis 100 times.

3. BIC differences quoted in the paper's text:

| Quoted difference | Paper text | This run |
|---|---|---|
| LG+G4 to LG+I+G4 | 3,086 | 3,086.50 |
| LG+I+G4 to LG+I+G5 | 8,104 | 8,103.63 |
| WAG+I+G5 to LG+I+G5 | 31,954 | 31,594.08 |
| LG+I+G5 to LG+R14 | 10,100 | about 10,124 (estimate) |
| LG+G14 to LG+R14 | 711 | about 676 (estimate) |

The 31,954 in the paper's text disagrees with the paper's own spreadsheet (31,593.93); my value agrees with the spreadsheet, so the text figure looks like a typo (31,594 with digits transposed). The last two rows differ from the text because the text uses the spreadsheet values from an earlier run (3,855,046.0 and 3,855,757.35), while the tree file holds better trees found later.

## B. Survey claim (paper: ModelFinder improved the BIC in 122 of 130 TreeBASE alignments, 111 significantly, delta BIC above 10)
The zip holds the 130 alignments only; the paper's per-dataset results table is not in it, so only the aggregate claim can be tested. The 130 alignments are 51 protein and 79 DNA; median 2,333 sites and 204 taxa.

- First sample (the paper's own commands, `-m TEST` vs `-m MFP`, both with tree search): 12 of the 14 smallest alignments finished (126 to 624 sites, the shortest 21% of the set). MFP improved the BIC in 1 of 12 (significantly in 1). Free-rate models were chosen in 2 of 12. Not completed: prot_M2593_56_386 and dna_M23317_134_484 (stopped for time).
- Second sample (random, 8 alignments of 714 to 2,295 sites and 50 to 249 taxa; one `-m MF` run each, best BIC with vs without free-rate models on the same starting tree): free-rate models chosen and BIC improved significantly in 6 of 8 (delta BIC 59 to 1,389). Not run for cost: prot_M13804_78_1889, prot_M4318_78_2295.
- Reading: the benefit depends on alignment length. The paper's 85% to 94% is consistent with the mid-sized result (6 of 8, wide uncertainty) and is not contradicted by the short sample, which the paper's set does not resemble. This is a partial, small-sample check using a cheaper protocol for the second sample; it does not reproduce the paper's counts.

## C. Simulation accuracy test (paper's Figure 1: 100 alignments, 100 tips, 10,000 sites, LG+R4)
Figure 1 data was not retrievable, so this uses my own simulation (pyvolve; R4 rates and weights and the tree are my choices):

| Design | Tips x sites | Replicates | True LG+R4 chosen (AIC / AICc / BIC) |
|---|---|---|---|
| A: first guess (two classes with 10% of sites each) | 30 x 10,000 | 4 | 2 / 2 / 0 |
| B: better separated | 30 x 10,000 | 5 | 2 / 2 / 2 |
| B: same, at the paper's tree size | 100 x 10,000 | 2 | 2 / 2 / 2 |

Design A diagnosis: adding the fourth rate class improved the log-likelihood by only 0.4 to 4.4, and BIC needs more than 9.2, so ModelFinder was right. Tree distance to the true tree was 0 of 54 in all four runs where the tree was built. These runs used the script before the seeding fix below, so they cannot be regenerated exactly.

## D. Real data check: 34 published Zika genomes (added 6 Nov 2026)
Data: nextstrain/zika-tutorial on GitHub (`data/sequences.fasta`, `metadata.tsv`; real GenBank genomes, sources include Pettersson 2016 mBio). Run: `seamobio-realdata-zika.sh` (15 s): MAFFT --auto, IQ-TREE MFP + UFBoot2 (chose TN+F+I), TreeTime clock on the ML tree.
Compared with published facts:
| Check | Published | This run | Result |
|---|---|---|---|
| Americas genomes (24) form one clade | Americas outbreak is one lineage nested in Asian lineage (Pettersson 2016) | one clade, no extra tips | match |
| Clock rate, subs/site/yr | Asian lineage 1.02e-3 (HPD 0.82e-3 to 1.2e-3, Pettersson 2016); Americas outbreak 1.15e-3 (CI 0.98e-3 to 1.33e-3, Metsky 2017 Nature) | TreeTime root-to-tip 1.01e-3 (runner) or 1.10e-3 (with --confidence, R2 0.70) | within both intervals |
| My own quick root-to-tip regression | same | 1.7e-3 | does not match; crude (rooting chosen by best R2, tip dates imprecise). Not used. |
Limits: published rates come from Bayesian clock models, mine from least-squares root-to-tip, so agreement is approximate. The rate varied 1.01e-3 to 1.10e-3 between two TreeTime settings. Region-level monophyly of Oceania, North and South America separately was NOT recovered (not expected: Americas clade is mixed). Not tested: the paper's dated tree (Nextstrain's JSON output is not in the repository), MEGA, NCBI BLAST.
Still no gold-standard alignment benchmark (BAliBASE etc.) reachable from this machine.

## E. Alignment accuracy on a gold standard: balifam100 (added 6 Nov 2026)
Data: github.com/rcedgar/balifam, balifam100 (59 sets: BAliBASE v3 reference alignments plus Pfam homologs, 105-189 sequences per set; uppercase = core columns). Script: `seamobio-balifam-test.py` (about 3 minutes, needs only mafft and python3); output `seamobio-balifam-result.txt`.
Method: MAFFT 7.505 `--auto` on each set's input sequences; Q = fraction of reference core residue pairs that MAFFT also aligns (the SP/Q score that qscore reports). My own implementation of the metric, not qscore itself.
Result: 59 of 59 sets scored; mean Q 0.884, median 0.947, lowest 0.238 (PF11427, 5 reference sequences), next lowest 0.472 and 0.483. Spread: most sets above 0.9, a few hard ones low.
Not compared: I found no published MAFFT figure on balifam100 in the sources I could read (the MUSCLE5 paper reports percent columns correct on a different set: MAFFT 47%, Muscle5 59%), so this is a measured result, not a match with a paper. qscore itself was not run, so the metric implementation is unchecked against it.

## F. Independent rerun on Google Colab (user ran it, 6 Nov 2026)
IQ-TREE 2.0.7 and MAFFT 7.505 on the user's Colab: LG+G4 BIC 3,876,335.8964, identical to my run (3,876,335.8964). Zika: Americas one clade (PASS). Clock rate 1.304e-3 on Colab versus 1.01e-3 to 1.10e-3 here, same method (TreeTime), so the estimate depends on the TreeTime version or settings. 1.304e-3 is inside Metsky's interval (0.98e-3 to 1.33e-3) but above Pettersson's (0.82e-3 to 1.2e-3); my PASS window (0.82e-3 to 1.33e-3) is loose. Treat the clock check as approximate. BAliBASE page on lbgi.fr listed no links (cell 3 printed none), replaced by section E.

## G. NCBI BLAST website vs local BLAST+ 2.12.0 (user ran the website, 6 Nov 2026)
Pairwise "Align two sequences", Zika KY785433 vs KY241697, default settings, no database.
| Test | NCBI website | Local BLAST+ (unrounded) | Result |
|---|---|---|---|
| megablast | max 8877, total 18008, cover 97%, identity 99.05%, E 0.0 | bit scores 8877.97 + 7252.91 + 1877.32 = 18008.2; cover 96.8%; identity 99.05% | match |
| blastn | max 8708, total 17666, cover 97%, identity 99.05%, E 0.0 | 8708.85 + 7112.87 + 1844.33 = 17666.05 | match |
Note: tabular output prints bit scores cut to whole numbers, so summing them gave 18006 and 17664 (2 below NCBI); the unrounded JSON values give NCBI's totals exactly. The NCBI max score shown is also truncated (8877.97 shown as 8877). Individual aligned ranges were not compared (Alignments tab not sent). The protein test follows.

SUPERSEDED by the resolution below (first reading, kept for the record). Protein blastp (Test 3, user ran the website): query A0A452HWX8_9SAUR/30-374 (345 aa) vs subject S7VS26_9FLAO/435-600 (166 aa). NCBI: top block query 6-147 / subject 6-116, 43.1 bits, E 4e-9, identities 38/142 (27%), gaps 31/142, compositional matrix adjustment; 9 blocks in all, total score 129, cover 68%. Local BLAST+ 2.12.0: one block query 6-177 / subject 6-138, 48.5 bits (E 8.9e-12), or 42.0 bits (E 1.6e-9, 42/172 identities, 39 gap columns) with low-complexity filtering on. Column-by-column the NCBI block equals the first 116 subject residues of my alignment (same pairing and gaps in all three alignment lines compared by eye); NCBI ends it at subject 116 and reports the remainder as separate lower-scoring blocks, mine continues to 138. Reading: same homology and same core alignment, different end point and statistics, probably because NCBI runs a newer BLAST+ than 2.12.0 (not confirmed). Verdict: DNA tests exact; protein partial match, not resolved.

SUPERSEDED by the resolution below. Protein follow-up (6 Nov, evening): the "newer BLAST version" explanation was tested and is refuted. BLAST+ 2.17.0 (bioconda) gives the same result as 2.12.0 (48.5 bits, query 6-177; 42.0 bits with low-complexity filtering). Setting variants tried (comp_based_stats 0-3, seg on/off, soft masking, word size 5, threshold, window size, Smith-Waterman traceback): none reproduces NCBI's block (query 6-147 / subject 6-116, 43.1 bits, E 4e-9). One variant gives 43.1 bits (seg filter on, no composition adjustment, E 6.5e-10) but over query 6-177, and NCBI states it used compositional matrix adjustment, so this may be coincidence. STATUS: protein difference NOT resolved; cause unknown. Consequence for the site: the site must show the BLAST+ version and parameters used, and weak protein hits (about 25% identity) can differ from the NCBI website in end points and E value.

## H. UGENE comparison (user ran it, 6 Nov 2026)
12 Zika genomes (first 12 of the Nextstrain set), UGENE "Align with MAFFT" defaults, exported as FASTA, vs my MAFFT 7.505 (`mafft --auto`). Result: 12 sequences x 10,812 columns in both, same 2,558 gap characters, every sequence byte-identical; all 691,130 aligned residue pairs shared (agreement 1.0000). The UGENE MAFFT version was not recorded, so the exact match is evidence the two builds agree on this input, not an independent method. Earlier attempts sent UGENE project files (.uprj) that held unaligned sequences only.

## I. Aligner comparison on balifam100 (partial, 6 Nov 2026)
Script `seamobio-aligner-compare.py`; versions: MAFFT 7.526, MUSCLE 5.3, Clustal Omega 1.2.4, Kalign 3.6.0. Same Q metric as section E (my own implementation). PARTIAL: the background job died when the session went idle; 16 of 59 sets finished for all seven fast tools, 14 of those also for `muscle5 -align`. The first 16 sets in the list are not a random sample.
| Aligner | mean Q (16 sets) | mean seconds/set |
|---|---|---|
| MAFFT G-INS-i | 0.907 | 16.7 |
| MAFFT L-INS-i | 0.890 | 18.7 |
| MAFFT --auto | 0.882 | 5.6 |
| MUSCLE5 super5 | 0.879 | 42.5 |
| Clustal Omega | 0.839 | 49.0 |
| MAFFT FFT-NS-2 | 0.830 | 0.6 |
| Kalign 3 | 0.756 | 0.3 |
On the 14 sets with MUSCLE5 `-align`: MUSCLE5 align 0.906 (105 s/set), MAFFT G-INS-i 0.914, L-INS-i 0.901, --auto 0.897. Differences of 0.01 are within noise on this sample; the clear gaps are Clustal Omega, FFT-NS-2 and Kalign below the top group. Not tested: T-Coffee, ProbCons, DNA alignments, nucleotide accuracy.

### G (continued): protein difference resolved
PROTEIN DIFFERENCE RESOLVED (6 Nov, 22:57). The user's NCBI "Search Summary" showed the website had NOT used standard blastp settings: matrix PAM30, gap costs 9,1, word size 3, expect 200000, filter off, window 40, threshold 11, composition-based stats 2 (the website's short-sequence preset; it was carried over from the user's first, mistyped run via Edit Search). Local BLAST+ with exactly those settings reproduces the website result: 9 hits; block 1 query 6-147 / subject 6-116, 43.1 bits (94 raw), E 3.88e-9 (site: 4e-9), 26.761% identity (38/142), 31 gap columns; blocks 2-4 match too (14.2 bits E 2.6; 12.1 bits E 13; 12.1 bits E 13). Identical output from BLAST+ 2.12.0 and 2.17.0. So the earlier "different version" explanation was wrong, and BLAST+ agrees with the NCBI website once parameters are the same. Lesson: compare tools only after reading the website's own parameter listing (Search Summary), and print parameters on every results page. Verdict for section G: DNA exact, protein exact when settings match.

## J. NGS small-genome variant calling, simulated truth (7 Dec 2026)
Script `seamobio-ngs-variant-test.py`. Reference: SARS-CoV-2 MT192765.1 (29,829 bp) from nf-core/test-datasets. 40 SNVs and 6 indels inserted (truth list kept), 2x150 reads at 30x with 1% error (wgsim), then fastp, BWA-MEM, samtools, bcftools (haploid), truth left-aligned the same way as the calls. Seeds 1, 2, 3: 46 of 46 recovered, 0 false positives each time. First scoring attempt reported 1 to 2 false positives and misses per run; these were the same indels written at different positions (left-alignment), a scoring error of mine, fixed by normalising the truth. Limits: simulated reads, haploid, even coverage, variants 300 bp or more apart, no real contamination or repeats. Tool versions not recorded in the output (add before release).

## K. Sanger trace parsing (7 Dec 2026)
Biopython abi parser on two test files from Biopython's repository: 3730.ab1 parsed (1,165 bases, mean Phred 44.8, 1,076 bases kept after a quality trim, 4 data channels); 310.ab1 parsed (868 bases) but every quality value is 0, so quality trimming is impossible for it. No variant calling from traces tested yet.

## L. Sanger report script test (3 Dec 2026)
Script `seamobio-sanger-report.py`, test `seamobio-sanger-test.py`. Real trace: Biopython's 3730.ab1 (1,076 bases kept after quality trimming). Reference = the trimmed read with injected known edits (6 SNVs, one 3-base insertion in the reference, one 2-base deletion in the reference) plus 200 random bases each side; tested forward and reverse-complement, 5 seeds. Result: 60 of 60 SNVs found at the right position with the right bases, 10 of 10 indel events with the right type and length, 0 false calls, strand detected correctly. Bugs found on the way: numpy integers broke JSON output; indel lengths used the wrong block coordinate (reported a 293-base insertion). Fixed, then retested. Limits: the truth is derived from the same read, so this tests alignment and reporting, not the accuracy of base calls; the mixed-peak cutoff (second peak at least 0.30 of the main one) is my choice, not a validated threshold; one trace only; no forward/reverse contig yet.

## Reproducibility status
| Item | Status |
|---|---|
| Test 1 (simulated truth, `seamobio-simbench.py`) | Rerun with the same seed: true tree, alignments, MAFFT output and ML tree byte-identical. |
| Paper-match runner | End to end from a clean folder: checksum OK, matrix identical, LG+G4 BIC 3,876,335.8964 (identical to the earlier run). PASS in 78 s. |
| Test 2 simulation (`seamobio-repro-modelfinder.py`) | Bug found and fixed (below). After the fix: alignment, tree and results byte-identical across two runs (small case, 12 tips, 1,000 sites). The replicate tallies in section C came from the unfixed script and were not regenerated. |
| Survey runs | Fixed seed (`-seed 1`) and fixed inputs; not rerun to confirm identical output. |
| LG+R14 estimate | Not reproducible as reported: run stopped before convergence. |

## Mistakes found and the rule that follows
- Assumed Molecular Biology and Evolution had impact factor above 10; its official 2024 value is 5.3. Rule: confirm the impact factor on the publisher's page first.
- First simulation had too little signal to separate R3 from R4. Rule: run a power check (likelihood gain vs penalty) before judging a method.
- Tips matter as much as sites for rate-model selection. Rule: scale the design to the published one before comparing success rates.
- Parser read AIC and AICc from the wrong file. Rule: parse from `*.log` and fail loudly on a missing value.
- Simulator seeding: pyvolve's evolver ignores numpy's and Python's global seeds and needs `seed=` in its call, so same-seed reruns gave different alignments. Rule: rerun every stochastic step twice and compare bytes before trusting a result.
- My first survey sample was the shortest alignments, a biased sample. Rule: check the size distribution of the full set before choosing a subset.
- Background jobs were killed when a polling call ended or the session idled, and two workers once ran the same dataset into the same files. Rule: launch with `setsid nohup`, give each job its own output prefix, and never pattern-kill with a pattern that appears in my own command.
- Time: tree search dominates run time; time a smoke test first and use `-m MF` when only the model choice is needed.

## Not done
See also `seamobio-analysis-catalogue.md` for the NGS and Sanger plan. Figure 1 and Table 1 of the paper (data not retrievable); the speed claim against jModelTest and ProtTest; full tree searches and 100 repeats on the 353-species alignment; converged LG+R14; the 130-dataset count; comparison against MEGA and NCBI BLAST on real data; BLAST, domain and structure comparisons (to run on the production server through the permitted APIs).
