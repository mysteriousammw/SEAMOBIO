# SEAMOBIO blueprint (updated 2026-11-04)

## Goal
A researcher-friendly web platform for sequence analysis. The user uploads sequences, ticks analyses, and the site runs everything in the background, shows live progress with time estimates, emails results with a single-use link, and keeps results available for years. The idea comes from the supervisor.

## Hosting finding
- GitHub Pages is static only (no server-side code, 1 GB site limit). It cannot run jobs, send email or store results. Use it for the public site only.
- GitHub Actions terms say it should not be used for serverless computing, so it is not a safe job runner for user uploads.
- Hugging Face Docker Spaces now need a paid plan to create. Static Spaces are free.
- Oracle Always Free Ampere A1 was reported cut to 2 OCPU / 12 GB (older docs said 4 / 24). Capacity errors and idle reclamation are common. Prototype only.
- Cloudflare free tier is good glue: R2 object storage (10 GB, no egress fees), Workers, Queues. Not for heavy compute.

## Recommended architecture
1. Public site (home, tools, cite, help, submit form): static, GitHub Pages or Cloudflare Pages. This is what Google indexes. Job and result pages are noindex.
2. Engine on one real server (university VM preferred; small VPS or Oracle free tier for a prototype): Docker, API, job queue, workflow engine (Nextflow or Snakemake), SQLite or Postgres for job state, SMTP for email.
3. Results on server disk with a retention policy, backed up to object storage. Offer Zenodo deposit for a permanent DOI.
4. The progress page polls the API by job ID. The job runs server-side, so closing the tab changes nothing.
5. Results links are single-use. The way back is: save the job to the browser, or use Find a job, which emails a new single-use link to the job's notification address. The response is identical for known and unknown IDs, so IDs cannot be probed. Link tokens are at least 128 bits and stored hashed.

## Tool shortlist (all free)
MAFFT and MUSCLE5 (alignment), IQ-TREE 3 (trees), FastTree (quick trees), BLAST+ and NCBI Entrez (related records), Biopython (variant calling from alignments and translation), InterPro REST (domains), AlphaFold DB lookup for known proteins. Structure prediction for new sequences needs a GPU or a public prediction server; nf-core/proteinfold covers AlphaFold2, ColabFold and ESMFold. EMBL-EBI Job Dispatcher has a REST API that can back up heavy tools.

Tools as named on the design pages (Tools and versions, How to cite): Biopython, Cutadapt, MAFFT, BLAST+, IQ-TREE with ModelFinder and UFBoot2, InterProScan, ColabFold (AlphaFold 2).
Decision needed: the shortlist says IQ-TREE 3 and the pages cite IQ-TREE 2 (Minh et al. 2020). Choose the deployed release, then update the Tools page, the Cite page and the Methods text together.

## References on the Cite page (checked 2026-11-04)
The page lists ten references. Nine link to PubMed records (Biopython, MAFFT, BLAST+, IQ-TREE 2, ModelFinder, UFBoot2, InterProScan, ColabFold, AlphaFold). All nine were checked against the PubMed records for journal, year, volume, pages and authors, and they match. The Cutadapt reference (Martin 2011, EMBnet.journal 17:10-12, linked by DOI) is not in PubMed and has not been checked.

## Design direction: calm minimalism for the whole site
Decision (2026-11-03): calm minimalism on every page, with exactly one raised panel per screen. The earlier spatial effects (blurred colour blobs, glass surfaces, stacked layers, 3D-tilted sequence plane, lifted row shadows) were removed. The sequence preview is now a flat grid with differences outlined.

Rules, in priority order:
1. One raised panel per screen, always on the right in a sticky rail (static below 980 px; `rail-first` puts it first on small screens). Everything else is flat: hairlines and whitespace.
2. Colour carries meaning only: teal = action and progress; nucleotide colours = bases; amber = non-synonymous; pLDDT bands = structure confidence.
3. Never colour alone: outline, weight, text or icon accompany every state.
4. Motion is minimal: press feedback, colour changes, progress via `transform: scaleX`. Reduced motion respected. Hover gated to fine pointers.
5. Type: Bricolage Grotesque (headings), Instrument Sans (body), JetBrains Mono (sequences, IDs, file names). Rem sizes, 44 px targets, 68ch line length.

Tokens (full CSS in `claude/seamobio-base.css`): bg #F5F7FA, surface #FFFFFF, inset #EEF2F7, hairline #DCE2EA, control border #78849A, ink #13203A, body #2E3A52, muted #566177, accent #0A7C78 (hover #074F4C, link #0A6B67), focus #2C6BD8, highlight #FFF3D1.

Text and control contrast (computed, WCAG formula): ink on bg 15.1, body on bg 10.6, muted on bg 5.8 (6.2 on white), link on bg 5.9, white on accent 5.0, white on accent hover 9.4, focus ring on white 5.0, control border on white 3.8.

Nucleotide colours were run through the data-visualisation palette validator. The original pastels failed the lightness, chroma and separation checks. The strong set passes all of them except contrast against the surface: A #6FC293, C #7BA7EC, G #DEA826, T #E56F86 (used for differences and legends). Contrast against white is A 2.1, C 2.5, G 2.2, T 3.0. A contrast warning obliges visible labels, so every cell prints its letter (ink on these fills is 5.4 to 7.6) and differences also carry an ink outline. The soft pastels (#CDEBD8, #CBDDF8, #F8E3B2, #F6CFCB) are used only as backgrounds for matching bases.

## Site map and URL plan
```
/                      Home (index)
/analyze               New analysis, the submit form (index)
/jobs/find             Find a job (noindex, follow)
/jobs/{id}             Progress (noindex)
/results/{token}       Results (noindex, single use)
/tools                 Tools and versions (index)
/cite                  How to cite (index)
/help                  Help and FAQ (index)
/privacy               Privacy (index)
```
Header nav: New analysis, Find a job, Tools and versions, How to cite, Help (five items). Logo links home. Footer: Privacy, Source code, Contact.
Next SEO step (hub and spoke): one page per analysis under `/analyses/{name}` (multiple sequence alignment, maximum-likelihood phylogeny, variant calling, domain annotation, structure prediction), each linking back to `/tools` and forward to `/analyze`.
The design canvas links boards by file name (Home.dc.html and so on). Map them to the URLs above at build time.

## SEO checklist for the build
- Unique title and meta description per page (drafts are in the canvas boards). One h1 per page.
- Canonical URL, sitemap.xml and robots.txt; `noindex` on /jobs and /results, and exclude them from the sitemap.
- Structured data: `SoftwareApplication` (or `WebApplication`) and `Organization` on Home, `BreadcrumbList` on inner pages. Do not add FAQPage markup expecting Google rich results (Google stopped showing them in May 2026).
- Register with Google Search Console and submit the sitemap. Give each page a stable permanent URL, since the site is meant to last decades.

## Interface copy conventions
Scientific terms (HGVS protein notation, UFBoot, IUPAC codes, pLDDT, SNP, indel, ORF), sentence case, active voice, one name per thing (job, job ID, report, results link, result bundle). Unconfirmed facts stay as bracketed placeholders:
[RETENTION PERIOD], [MAXIMUM FILE SIZE], [MAXIMUM NUMBER OF RECORDS], [CONTACT ADDRESS], [VERSION] (each tool and the pipeline), [DATE], [DOMAIN], [TOKEN], [AUTHORS], [YEAR], [DOI OR URL], and [CONFIRM BEFORE RELEASE: local copy or NCBI web service] for the homology search. Per-run values such as Phred, UFBoot support, E-values, step times and accession examples in the mock-ups are illustrative and need the supervisor's review.

## Design canvas
"SEAMOBIO design direction" holds nine boards: Home, Submit, Progress, Results (row 1) and Find a job, Tools and versions, How to cite, Help, Results email (row 2). Boards are built from one shared stylesheet (`claude/seamobio-base.css`) and one header and footer by `claude/seamobio-build.py`, so a token change is made once.
Not yet previewed in a browser: sticky behaviour of the raised panel, the responsive collapse at 980 px, and the print stylesheet. Not yet designed: failed-job state, expired-link state, upload errors, mobile artboards. The worst-case data check (long names, 0 and 1 counts, 1,000 rows) has not been run.

## Skills proposed for reuse
`seamobio-calm-design-system`, `seamobio-scientific-ui-copy`, `seamobio-job-engine-spec` (review cards shown in the session; save them to enable).

## Open questions
- Can the supervisor get a university server or VM, with outbound email?
- Expected users (lab only or public) and maximum input size.
- Retention period and privacy needs for unpublished sequences.
- Homology search: local NCBI database copy or the NCBI web service?
- IQ-TREE 2 or 3 as the deployed release?
- Who maintains the pipeline after the thesis?

## Before launch
Security test uploads and the API, sandbox every tool in containers, rate-limit lookups (especially Find a job), pin tool versions for reproducibility, test with a screen reader and keyboard only, and run the worst-case data check.
