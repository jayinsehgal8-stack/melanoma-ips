# Data access and handling

**Raw data are intentionally not distributed here.** The study draws on the published Hugo, Riaz, Gide, Liu, and PUCH melanoma cohorts. Access requirements and redistribution licenses vary.

Before regenerating patient-level analyses, obtain each study's expression data and clinical metadata from its original publication, accession, or authors, and document:
- Source URL/accession, access date, source file checksum and permissions.
- Patient matching and pretreatment biopsy eligibility.
- Expression units (TPM, FPKM, normalized counts), transformation, and measured gene universe.
- Gene identifiers and annotation versions, including duplicated and absent genes.
- Outcome definition (CR/PR versus SD/PD).

The PUCH authors' published expression matrix and clinical data have been linked in prior analysis materials at https://github.com/xmuyulab/ims_gene_signature/tree/main/data ; this does **not** verify their original RSEM TPM/FPKM provenance.

The Riaz source data require particular attention to the historical Entrez-to-symbol mapping and sample-wise scoring universe. The alternate Riaz reconstruction is a sensitivity analysis, not a historical baseline match.

Never commit patient-level source data unless redistribution rights and privacy review are established.
