# SEAMOBIO job engine and web layer, prototype 0.1 (engine 8 Dec 2026; web layer 11 Dec 2026)

Files in the project: `seamobio_engine.py` (runner), `seamobio_sanger.py` (Sanger step), `seamobio-make-test-data.py` (test inputs), `seamobio-run-validation-iq3.sh` (paper check with IQ-TREE 3), `seamobio_web.py` (web layer), `seamobio-Dockerfile`, `seamobio-docker-compose.yml`, `seamobio-env-lock.txt` (exact tool versions), `seamobio-lab-setup.md` (setup steps for the lab computer). In a folder, name the container files `Dockerfile`, `docker-compose.yml` and keep the others as listed.
Keep `seamobio_engine.py` and `seamobio_sanger.py` in the same folder (the engine imports the second by name).

## What it does
`python3 seamobio_engine.py run JOB.json OUTDIR` runs the ticked analyses in order and writes:
- `progress.json`: state (starting, running, finished, finished_with_errors, failed), percent, current step, per-step status and estimates, ETA in seconds. Rewritten every second while running; the progress page polls this file.
- `results.json`: per-step results, commands that ran, parameters, tool versions, SHA-256 of every input, timings. The Results board reads this file.
Analyses: sequence check, MAFFT alignment, IQ-TREE tree (ModelFinder + UFBoot), pairwise BLAST, Sanger trace report, NGS variant calling (fastp, BWA, samtools, bcftools). A failed step does not stop independent steps; steps that depend on it are marked skipped with the reason.

## Tool versions in this build (installed 8 Dec 2026 from bioconda)
MAFFT 7.526, IQ-TREE 3.1.4, BLAST+ 2.17.0, fastp 1.4.0, Biopython 1.88; BWA, samtools, bcftools as resolved by conda (printed in each results.json).
IQ-TREE decision (open question in the blueprint): IQ-TREE 3.1.4 reproduces the ModelFinder paper's data exactly as 2.0.7 did (LG+G4 BIC 3,876,335.8964 on the paper's own tree, 0.135 below the paper's 3,876,336.0315; tree-distance matrix identical). Use IQ-TREE 3 and update the Tools page, the Cite page and the Methods text together. The Cite page still cites IQ-TREE 2 (Minh et al. 2020); an IQ-TREE 3 reference must be checked in PubMed before it is changed.

## Tests run (all on the new build)
| Test | Input | Result |
|---|---|---|
| Zika 34 genomes: check, align, tree | real GenBank genomes (Nextstrain tutorial data) | 15.5 s total; 34 sequences, 10,812 columns, model TN+F+I (same as the IQ-TREE 2.0.7 run), log-likelihood -18,092.09 (2.0.7: -18,092.08) |
| Pairwise BLAST, DNA | KY785433 vs KY241697 | 3 blocks, total 18,008.2 bits, same as the NCBI website (18,008) |
| Pairwise BLAST, protein | balifam PF00009 pair | 48.52 bits, 24.42% identity, same as my earlier local default run; differs from the NCBI web result only because the web run used its short-sequence settings (see validation log, section G) |
| Sanger report | Biopython 3730.ab1 | 1,076 bases kept, mean Phred 47.7, one mixed position (read position 1055, G/A 0.48): identical to the earlier script |
| NGS variants | simulated, 46 known variants, 30x | 46 of 46 found, 0 false (scored against a normalised truth); 100% reads mapped, mean depth 30.0; about 2.4 s |
| Failure handling | single sequence, empty file, text file, random bytes as .ab1, two proteins, missing inputs, unknown analysis, missing file, missing tools | each ends with a clear message and the right state; no crashes |
| Repeatability | same job twice | BLAST, Sanger, NGS, alignment, check: identical results. Tree with 2 threads: same topology, 5 of 31 bootstrap supports differed by up to 1 point. Tree with 1 thread (now the default): byte-identical, 12.7 s vs 13.4 s |

Bugs found and fixed during testing: a job whose steps were all skipped was reported as "finished" (now "failed" with the reasons); a random file given as a trace gave a raw Python error (now a plain message).

## Web layer (11 and 12 Dec 2026): for lab use
`seamobio_web.py` is one Python program with no packages to install. Lab members open it in a browser, sign in with a shared lab password (no personal accounts, by decision), tick analyses, upload files and leave. A queue runs one job at a time; the progress page shows each step, percent and estimated time left; results stay on disk.
Built: submit form (shows only the fields the ticked analyses need), upload progress bar, queue with position, live progress page (polls every 2 s), results page (check table, coloured alignment preview, drawn tree with bootstrap values, BLAST blocks, Sanger summary, NGS variant table, tool versions, commands, input SHA-256, settings), downloads from a fixed list, lab job list with free disk space, tools-and-versions page. Settings are environment variables listed at the top of the file.
Large tasks (12 Dec): uploads stream straight to disk (a 90 MB upload used 35 MB of server memory), default limits 2 GB per submission and 24 hours per job, a free-disk check before accepting, no second copy of inputs (hard link), samtools depth streamed, result tables capped (variants 5,000 stored, full VCF kept), memory-cap and timeout messages in plain words.
E-mail (12 Dec): optional address box (shown only when SMTP is set). On finish the server sends the link; the outcome ("sent" or "not sent (reason)") is shown on the job page; a mail-server failure never fails the job. The link opens a page with an "Open the results" button, and only the button uses it up, so a mail scanner or preview cannot. Header-injection attempts in the address are refused.
Safety: refuses to start without a password; signed session cookie (HttpOnly, SameSite Strict); lockout after 8 wrong passwords in 5 minutes (per address, so everyone behind one Docker address shares it); same-site check on every post; strict content-security policy; uploaded names never used as paths; downloads from a fixed list; per-job time limit kills the process group; optional memory cap; connection timeout of 120 s; restart recovery.
Container files: `Dockerfile`, `docker-compose.yml`, `env.example`, `seamobio-env-lock.txt` (94 checksummed packages), `seamobio-environment.yml` (for use without Docker; a dry run resolves). Container: non-root user, read-only program folder, no extra privileges, memory/CPU/process limits. Setup, email, FAQ and troubleshooting: `seamobio-lab-setup.md`.

### Web tests
Run with `python3 seamobio-web-test.py TEST_DATA_DIR --browser --big` (starts its own server and a test mail server). Final run, 12 Dec 2026: **85 of 85 checks pass.**
| Area | Result |
|---|---|
| Access control | signed-out pages, API, results and downloads refused; wrong password and cross-site sign-in refused; path tricks never served; engine.log, inputs and secret.key not downloadable |
| Form checks | nothing ticked, missing file, non-form post, over-limit upload each give a clear message |
| Zika 34 genomes through the web | finished, alignment added automatically, model TN+F+I, tree drawn, input SHA-256 equals the uploaded file, run flagged bit-for-bit repeatable |
| Single-use link | visiting only shows a confirm page; of 8 simultaneous presses exactly one wins; the winner's browser can read and download; others get 410; link holder cannot browse other jobs |
| Other analyses, four jobs at once | queued and run one at a time; DNA BLAST 18,008.2 bits (same as NCBI); NGS 46 of 46 variants, 100% mapped, 30x; protein BLAST and Sanger render |
| Upload integrity | 1 byte to 3 MB blobs containing form-like text come back byte-identical; a cut-off upload leaves no half job |
| E-mail | address check; hidden-header address refused; mail sent with the right recipient, subject and link; link works; mail server down gives "not sent" and the job still finishes |
| Failures | random bytes as a trace, one sequence, text file as FASTA, 60 MB memory cap, 3 s time limit, server killed mid-job (jobs ran again and gave identical trees) |
| Big uploads | 90 MB accepted and checked in 3 s, peak server memory 35 MB; 12 in a row and 6 at once all finish |
| Real browser (Chromium) | sign-in, stopped submit without a file, fields appear per ticked analysis, progress page and bar, Open results, single-use link shown, closing the tab mid-job and reopening, no sideways scroll at phone width, no console errors |
| 1 Mb genome, 30x, paired 150 bp (scale test, not an accuracy test) | 13 s; 100% mapped; diploid calling found 1,026 variants for about 1,000 simulated (357 homozygous, 669 heterozygous, as the simulator makes); haploid calling found 595 because most simulated variants are heterozygous, so choose the ploidy that matches the organism |

### Bugs found by this testing, all fixed
1. Engine progress file race (present since 8 Dec): the one-second progress ticker and the step runner wrote the same temporary file; about half of fast 90 MB jobs crashed. Now locked, uniquely named, and a failed progress write cannot stop a job.
2. Real browsers sent `Origin: null` because of the `no-referrer` policy, so sign-in and submit were refused (scripted tests had missed it). Policy changed to `same-origin`; a real-browser test now covers it. An early refusal also left the unread body to be read as the next request; the connection is now closed.
3. Missing Biopython gave a raw Python error; now a plain message.
4. Out-of-memory ends with a plain message; disk-full during upload cleans up and says so; two simultaneous opens of the single-use link could both succeed (now atomic); stalled connections now time out.

Not tested: the Docker image build (no Docker daemon where this was written), Windows and macOS, use from a second computer, a real mail account, https, genomes larger than 1 Mb or inputs above about 100 MB through NGS, many people at once.

## Limits (prototype)
- The engine itself has no sandbox. The web layer is for a trusted lab network; for the public, run it in the container and also block its outbound network, add https and user accounts. Size limits (web 2 GB, engine 5 GB, 24 hours) are defaults to be set with the lab.
- ETA is a rough guess from input size, corrected by how fast finished steps ran. On the tree step it under-estimated (the progress sat at 97% for about 10 s). It needs calibration on more data.
- One job at a time (queue in the web layer). One shared lab password, no personal accounts (decision, 12 Dec). Sessions are not revoked individually; deleting `secret.key` signs everyone out. No https.
- Pairwise BLAST only (two sequences). Database search needs a local database or the NCBI service; decision pending with the supervisor.
- Single-end and paired-end reads are supported; the NGS test was simulated, haploid, even coverage.
- No protein-structure, domain (InterPro) or Entrez steps yet.

## Next steps
1. Run the container on the lab computer, confirm one example job, then try email with the lab's mail settings.
2. Put the code in a GitHub repository (code only; no data), with the test script as a check.
3. Calibrate ETA on more data (the tree step is under-estimated).
4. Update the Tools, Cite and Methods pages for IQ-TREE 3 (check the reference in PubMed first); verify the Cutadapt citation.
5. Public version later: https, accounts, outbound-network block, ads, search-engine pages, a proper server.
