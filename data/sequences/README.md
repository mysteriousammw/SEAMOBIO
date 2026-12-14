# Sample inputs

Small files for trying SEAMOBIO and for the checks in `tests/`. `tests/seamobio-make-test-data.py` rebuilds them (it downloads the real ones from GitHub and simulates the NGS set).

| File | What it is | Use it for |
|---|---|---|
| `zika34.fasta` | 34 real Zika virus genomes (Nextstrain Zika tutorial data) | Sequence check, alignment, tree |
| `nt_query.fa`, `nt_subject.fa` | Zika genomes KY785433 and KY241697 | Pairwise BLAST (DNA) |
| `aa_query.fa`, `aa_subject.fa` | Two protein sequences from balifam100 (PF00009) | Pairwise BLAST (protein, not part of the 4-job check) |
| `trace.ab1` | Real Sanger trace (Biopython's 3730.ab1 test file) | Sanger trace report |
| `ngs_ref.fa`, `ngs_r1.fq`, `ngs_r2.fq` | SARS-CoV-2 reference MT192765.1 (29.8 kb) with simulated paired reads | NGS variant calling |
| `ngs_truth.tsv` | The 46 variants (40 SNVs, 6 indels) put into the simulated reference | Checking the calls |

Note on the NGS set: the reads are simulated from a copy of the reference that carries the 46 known changes (30x, paired 2x150, 1% error), so it proves the pipeline is wired correctly; it is not real sequencing data.
