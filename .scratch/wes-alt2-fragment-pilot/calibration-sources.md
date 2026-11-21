# Independent WES and RNA calibration sources

No source below has been released to the pilot. Calibration needs tumor and matched normal WES, bulk RNA from a documented compatible specimen, benchmark truth with complete callable territory, and donor and replicate groups disjoint from training and final scoring.

| Priority | Source | Evidence available | Needed before use |
| --- | --- | --- | --- |
| 1 | St. Jude Clinical Pilot | The study reports WES tumor and normal, tumor RNA, and WGS for 78 cases. Prior research WGS and targeted validation provide a route to independent DNA evidence for a subset. The paper reports 20 with clinical and prior research sequencing from the same specimen. | Obtain institutional data-use authorization. Join DNA, RNA, prior WGS and validation by specimen. Identify the overlap with DNA capture-validated cases and check low-ALT sensitivity. Candidate-targeted validation does not establish a complete negative territory. Combined WES/RNA-informed calls cannot be independent primary truth. |
| 2 | CPTAC | The cohort reports WES/RNA for 1,064 individuals and WGS for 779. | Obtain controlled data access, verify aliquot relationships, and identify a DNA-only orthogonally supported callable frame. Published workflow calls alone do not establish the ALT2 truth denominator. |
| 3 | SEQC2 UHRR | The public pool A IDT WES run is `SRR13076395`; male control B is `SRR13084975`. Pool A has bulk RNA runs `SRR24510080` and `SRR24511773` and published GRCh38 variant and callable-region references. | Exploratory analytical control only. The normal control is unrelated to the cancer-cell line pool and the pools have different biological composition. Pool-private alleles can be germline. |
| 4 | BostonGene HCC1143 and independent GEO RNA | The BostonGene WES deposit contains five cell line reference pairs with variant truth. GEO has separately generated bulk HCC1143 RNA. | Verify stocks, passage and dilution compatibility and ensure the truth definition documents any RNA contribution. The listed WES deposit has no same-assay bulk RNA. |

[St. Jude study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6160438/), [WES EGAD00001004287](https://ega-archive.org/datasets/EGAD00001004287), [RNA EGAD00001004280](https://ega-archive.org/datasets/EGAD00001004280), [WGS EGAD00001004290](https://ega-archive.org/datasets/EGAD00001004290). The RNA dataset title identifies its assay. The archive description currently repeats WGS boilerplate, so verify file-level assay metadata after access.

[CPTAC study](https://doi.org/10.1016/j.cell.2025.03.026), [NCI GDC](https://gdc.cancer.gov/about-gdc/contributed-genomic-data-cancer-research/clinical-proteomic-tumor-analysis-consortium-cptac).

[UHRR WES](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA673156), [bulk RNA](https://www.ncbi.nlm.nih.gov/sra/?term=SRP437076), [GRCh38 reference data](https://doi.org/10.6084/m9.figshare.13511829).

[BostonGene WES and truth study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12170858/), [independent HCC1143 bulk RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1897294).

Before fitting, bind the specimen-level identity and exact alignments, normalized truth, low-VAF ascertainment and callable territory. Count independently supported ALT2 truth SNVs across donors before fixing a recall margin. Check candidate and benchmark sample aliases against every already used split. Only the lock built from those verified inputs can enter the primary pilot.

## Data access handoff

The St. Jude DAC calls for a separate Data Access Agreement for each EGAD dataset, a principal investigator or department head as the lead applicant, and institutional signature by an authorized representative. Check whether the institution already has approved access to the three datasets and whether prior PCGP WGS and targeted-validation callability files are included. The useful first delivery is a de-identified, approved specimen-join manifest plus validation inputs for the same-specimen subset. Prefer this smaller subset over requesting raw data by default. [St. Jude DAC instructions](https://ega-archive.org/datasets/EGAD00001004280).

The public UHRR runs verified through ENA require approximately 187 GB of compressed FASTQ for one WES pool/control and one RNA library. The source registry and release-four truth metadata were verified without staging raw reads. [Truth release 4](https://doi.org/10.6084/m9.figshare.13511829.v4).

The downloaded GRCh38 release-four files were checked against the publisher checksums. The callable-region BED has 165,370 rows spanning 21,438,356 bp by interval-length sum, and the positive VCF has 42,317 records after the publisher liftover. This is the basis for a future analytical control, with scope limited to the pool and assay. [Verified public file inventory](/t9k/mnt/.codex/artifacts/wes-alt2/followup-20261121.kBuqHI/public-catalog/uhrr-truth-inventory.json).
