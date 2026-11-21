# Microbiome-wide PheWAS links gut microbial SNVs to health and exposures

## Project Overview

This repository provides the analysis workflow for a gut microbial single-nucleotide variant (SNV)-based metagenome-wide association study (SNV-MWAS). The study examines associations between microbial SNVs and host health phenotypes and environmental exposures, providing insights into host–microbiome interactions.

**Published article:** Wang, D., Goumagias, A., Andreu-Sánchez, S. *et al.* [Microbiome-wide PheWAS links gut microbial SNVs to health and exposures](https://doi.org/10.1038/s41586-026-11220-0). *Nature* (2026; published online 4 November 2026).

## Updates

### 21 November 2026 — Author Correction: Supplementary Information (v21.0, clean version)

This second update adds the [clean version of Supplementary Information (v21.0)](AuthorCorrection/Supplementary_Information_v21.0_clean.pdf) associated with the Author Correction of our published *Nature* article.

- **Supplementary Note 5:** Revised the description of fine-mapping results to distinguish 282 single-SNV signals (not subjected to fine-mapping) from 658 multi-SNV signals, including the number of successful SuSiE analyses and SNVs with PIP > 0.8.
- **Supplementary Fig. 6:** Updated the figure and legend to clarify that the phenotype-level bars combine high-PIP SNVs from fine-mapped multi-SNV signals with SNVs from single-SNV signals.
- **Other supplementary updates:** Refined figure/panel references and cross-references, alongside minor text and formatting revisions.

Only the **clean** Supplementary Information file is included in this second update. The associated analysis code and phenotype-level count table were provided in the preceding update below. These changes do not alter the original association analyses, SuSiE fine-mapping computations, or the main conclusions of the study.

### 21 November 2026 — Author Correction: Fine-mapping summary code and Supplementary Fig. 6 counts

This update documents revisions to the fine-mapping summary code and the phenotype-level counts used for Supplementary Fig. 6. The summary distinguishes high-PIP SNVs obtained from SuSiE-RSS fine-mapping from single-SNV signals that were not fine-mapped.

- **Fine-mapping signal categories:** Of 940 independent association signals, 282 contained only one SNV and were treated as having a putative independent contribution by default; these were not fine-mapped and their PIP was recorded as NA. The other 658 signals contained multiple SNVs, of which 657 yielded SuSiE results and one (containing three SNVs) did not.
- **High-PIP results:** Among the 657 successfully fine-mapped signals, 609 contained at least one SNV with PIP > 0.8, representing 2,476 distinct SNVs and 2,597 SNV–phenotype associations; the remaining 48 contained no SNVs with PIP > 0.8.
- **Code — [`Rscripts/s11.MWAS_summ.Rmd`](Rscripts/s11.MWAS_summ.Rmd):** Updated the fine-mapping summary to match PIP values by individual SNV identifier rather than propagating the tag SNV's PIP across a signal. Supplementary Fig. 6 plotting counts combine high-PIP SNVs from multi-SNV signals with one SNV per single-SNV signal; multi-SNV signals without SuSiE results are excluded.
- **Counts — [`AuthorCorrection/Supplementary_Fig_6_counts.tsv`](AuthorCorrection/Supplementary_Fig_6_counts.tsv):** Added the updated phenotype-level counts for Supplementary Fig. 6.

These changes affect the fine-mapping summary and its visualization, not the original SNV-MWAS association testing or the SuSiE fine-mapping computations. The main conclusions of the study remain unchanged.

## Analysis Workflow Overview

```mermaid
---
config:
      theme: redux
---
graph TB
    %% Define nodes
    phen["<b style='font-size:24px;'>Host phenotype</b><br><span style='font-size:24px;color:gray;'>./data/phen</span>"] 
    rawData["<b style='font-size:24px;'>Raw MGS data</b><br><span style='font-size:24px;color:gray;'>./data/rawMGS</span>"] 
    reference["<b style='font-size:24px;'>Reference genomes</b><br><span style='font-size:24px;color:gray;'>./data/reference</span>"]
    snvCalling["<b style='font-size:24px;'>SNV calling</b><br><span style='font-size:24px;color:gray;'>./snvCalling</span>"]
    qc["<b style='font-size:24px;'>Quality control</b><br><span style='font-size:24px;color:gray;'>./qc</span>"]
    popStruct["<b style='font-size:24px;'>Strain population structure</b><br><span style='font-size:24px;color:gray;'>./popStruct</span>"]
    prepareMWAS["<b style='font-size:24px;'>Prepare inputs for SNV-MWAS</b><br><span style='font-size:24px;color:gray;'>./prepareMWAS</span>"]
    mwas["<b style='font-size:24px;'>SNV-MWAS analysis</b><br><span style='font-size:24px;color:gray;'>./mwas</span>"]
    clump["<b style='font-size:24px;'>Signal clumping</b><br><span style='font-size:24px;color:gray;'>./clump</span>"]
    permTest["<b style='font-size:24px;'>Permutation test</b><br><span style='font-size:24px;color:gray;'>./permTest</span>"]
    fineMapping["<b style='font-size:24px;'>Fine mapping</b><br><span style='font-size:24px;color:gray;'>./fineMapping</span>"]
    
    gtdbtk["<b style='font-size:24px;'>Taxonomy annotation by GTDB-tk</b><br><span style='font-size:24px;color:gray;'>./gtdbtk</span>"]
    geneAnno["<b style='font-size:24px;'>Gene function annotation</b><br><span style='font-size:24px;color:gray;'>./geneAnno</span>"]
    speAbun["<b style='font-size:24px;'>Species abundance estimation</b><br><span style='font-size:24px;color:gray;'>./speAbun</span>"]
    
    snpAnno["<b style='font-size:24px;'>SNV impact annotation</b><br><span style='font-size:24px;color:gray;'>./snpAnno</span>"]

    setAssoc["<b style='font-size:24px;'>Functional set-based association</b><br><span style='font-size:24px;color:gray;'>./setAssoc</span>"]

    %% Define workflows
    reference --> gtdbtk
    reference --> geneAnno
    reference --> speAbun

    phen --> prepareMWAS
    speAbun --> prepareMWAS
    snpAnno --> prepareMWAS
    
    gtdbtk --> mwas
    geneAnno --> mwas

    rawData --> snvCalling
    snvCalling --> qc
    qc --> popStruct
    popStruct --> prepareMWAS
    prepareMWAS --> mwas
    mwas --> clump
    clump --> permTest
    permTest --> fineMapping

    geneAnno --> setAssoc
    mwas --> setAssoc

    snvCalling --> snpAnno

subgraph "Data Preparation"
        rawData
        phen
        snvCalling
        qc
        popStruct
        reference
        gtdbtk
        geneAnno
        speAbun
        snpAnno
        prepareMWAS
    end

subgraph "SNV-MWAS analysis"
        mwas
    end

subgraph "Post-MWAS analysis"
        clump
        permTest
        fineMapping
        setAssoc
    end
```

## Directory Structure

```
SNV-MWAS/
├── bin/                   # Analysis scripts (R, Python, Perl, Shell)
├── qc/                    # SNV data quality control
├── prepareMWAS/           # MWAS input data preparation
├── popStruct/             # Population structure analysis
├── mwas/                  # Core MWAS analysis
├── clump/                 # LD-based clumping
├── fineMapping/           # Fine mapping analysis
├── geneAnno/              # Gene functional annotation
├── crossSpe/              # Cross-species analysis (MSA-based consensus signal)
├── permTest/              # Permutation test
├── setAssoc/              # Set-based association analysis
├── gtdbtk/                # GTDB-tk taxonomy annotation
├── snpAnno/               # SNV impact annotation (SnpEff)
├── speAbun/               # Species abundance estimation (CoverM)
├── Rscripts/              # Downstream statistical analysis and visualization in R
└── AuthorCorrection/      # Author Correction-related summary data and supplementary materials
```

## Software Dependencies

### Core Software

| Software Name | Version | Website | Purpose |
|---------------|---------|---------|---------|
| PLINK2 | - | https://www.cog-genomics.org/plink/2.0/ | Genotype data processing and association analysis |
| PLINK1.9 | 1.9 | https://www.cog-genomics.org/plink/1.9/ | Traditional format genotype data processing |
| BCFtools | 1.19-GCC-13.2.0, 1.16-GCCcore-7.3.0, 1.17-GCCcore-11.3.0 | https://samtools.github.io/bcftools/ | VCF file processing and manipulation |
| GATK | 4.2.4.1 | https://gatk.broadinstitute.org/ | Genome analysis toolkit |
| VCFtools | 0.1.16-foss-2018b-Perl-5.28.0 | https://vcftools.github.io/ | VCF file filtering and statistics |
| SAMtools | 1.9-GCCcore-7.3.0 | http://www.htslib.org/ | Sequence alignment file processing |
| Tabix | - | http://www.htslib.org/doc/tabix.html | Index VCF/SNP files |
| EMMAX | - | https://genome.sph.umich.edu/wiki/EMMAX | Linear mixed model association analysis |
| GCTA | 1.94.1 | https://yanglab.westlake.edu.cn/software/gcta/#Download | Genome-wide association analysis and heritability estimation |
| Regenie | - | https://rgcgithub.github.io/regenie/ | Large-scale phenotype association analysis |
| R | - | https://www.r-project.org/ | Statistical analysis and data visualization |
| Python | - | https://www.python.org/ | Data processing and script writing |
| Perl | 5.28.0 | https://www.perl.org/ | Text processing and script writing |
| EMBOSS transeq | - | http://emboss.sourceforge.net/ | DNA to protein sequence translation |
| FAMSA | - | https://github.com/refresh-bio/FAMSA | Multiple sequence alignment |
| gffread | - | https://github.com/gpertea/gffread | GFF3 file processing and sequence extraction |
| GTDB-Tk | - | https://github.com/Ecogenomics/GTDBTk | Genome classification tool |
| BAKTA | v5.1 | https://github.com/oschwengers/bakta | Genome annotation |
| ShortBRED | - | https://github.com/biobakery/shortbred | Gene abundance quantification |
| BLAST+ | ≥2.10 | https://blast.ncbi.nlm.nih.gov/Blast.cgi | Sequence alignment and similarity search |
| USEARCH | 10.0.240 | https://www.drive5.com/usearch/ | Sequence clustering and search |
| CD-HIT | - | http://weizhong-lab.ucsd.edu/cd-hit/ | Sequence clustering |
| Picard | 3.0.0-Java-17 | https://broadinstitute.github.io/picard/ | BAM file processing |
| Java | 17 | https://www.java.com/ | Run Java applications |
| BWA | - | https://bio-bwa.sourceforge.net/ | Sequence alignment |
| Bowtie2 | - | http://bowtie-bio.sourceforge.net/bowtie2/ | Sequence alignment |
| Kraken2 | - | https://ccb.jhu.edu/software/kraken2/ | Species classification |
| Bracken | - | https://ccb.jhu.edu/software/bracken/ | Species abundance estimation |
| csvtk | - | https://bioinf.shenwei.me/csvtk/ | CSV file processing |
| bgenix | - | https://enkre.net/cgi-bin/code/bgen/trac | BGEN format file indexing |
| susieR | - | https://github.com/stephenslab/susieR | Fine mapping analysis |

## HPC Environment Configuration

### 1. Clump Analysis (`clump/s01.clump.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.clump | Job name |
| --mem | 120gb | Memory requirement |
| --time | 20:00:00 | Runtime limit |
| --cpus-per-task | 8 | Number of CPU cores |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 2. Cross-species Multiple Sequence Alignment (`crossSpe/s01.msa.v3.0.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.msa.{gwas}.{orthoName} | Job name (dynamically generated) |
| --mem | 10gb | Memory requirement |
| --time | 5:00:00 | Runtime limit |
| --cpus-per-task | 1 | Number of CPU cores |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 3. ShortBRED Gene Identification (`geneAbun/s02.shortbredIdentify.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s02.shortbredIdentify | Job name |
| --mem | 10gb | Memory requirement |
| --time | 72:00:00 | Runtime limit |
| --cpus-per-task | 20 | Number of CPU cores |

### 4. ShortBRED Gene Quantification (`geneAbun/s03.shortbredQuantify.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s03.shortbredQuantify.{sample} | Job name (dynamically generated) |
| --mem | 5gb | Memory requirement |
| --time | 2:00:00 | Runtime limit |
| --cpus-per-task | 4 | Number of CPU cores |

### 5. GTDB-Tk Classification (`gtdbtk/s01.classify.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.classify | Job name |
| --mem | 128gb | Memory requirement |
| --time | 24:00:00 | Runtime limit |
| --cpus-per-task | 1 | Number of CPU cores |
| --constraint | "tmp01" | Node constraint |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 6. MWAS Analysis (`mwas/s01.mwas.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.mwas.{cohort}.{spe} | Job name (dynamically generated) |
| --mem | 20gb (dmp cohort) / 5gb (others) | Memory requirement (adjusted by queue) |
| --time | 48:00:00 (dmp cohort) / 20:00:00 (others) | Runtime limit |
| --cpus-per-task | 1 | Number of CPU cores |
| --constraint | "tmp01" | Node constraint |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 7. Fine Mapping Analysis (`fineMapping/s01.fineMapping.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.fineMapping.{phen}.{tagSNV} | Job name (dynamically generated) |
| --mem | 20gb | Memory requirement |
| --time | 02:00:00 | Runtime limit |
| --cpus-per-task | 4 | Number of CPU cores |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 8. Gene Annotation (`geneAnno/s01.geneAnno.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.geneAnno.{tax} | Job name (dynamically generated) |
| --mem | 10gb | Memory requirement |
| --time | 04:00:00 | Runtime limit |
| --cpus-per-task | 1 | Number of CPU cores |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

### 9. Format Conversion (`qc/s01.formatConversion.sh`)
| Parameter | Value | Description |
|-----------|-------|-------------|
| --job-name | s01.formatConversion.{cohort} | Job name (dynamically generated) |
| --mem | 5gb | Memory requirement |
| --time | 72:00:00 | Runtime limit |
| --cpus-per-task | 1 | Number of CPU cores |
| --export | NONE | Environment variable export settings |
| --get-user-env | L | User environment acquisition |

## Citation

If you use this analysis pipeline, please cite the published article and the relevant software:

```bibtex
@article{Wang2026MicrobiomePheWAS,
  author  = {Wang, Daoming and Goumagias, Archontis and Andreu-S{\'a}nchez, Sergio and Peng, Haoran and others},
  title   = {Microbiome-wide PheWAS links gut microbial SNVs to health and exposures},
  journal = {Nature},
  year    = {2026},
  doi     = {10.1038/s41586-026-11220-0},
  url     = {https://doi.org/10.1038/s41586-026-11220-0}
}
```


## Contact Information

- **Project Maintainer**: Daoming Wang; Jingyuan Fu
- **Email**: d.wang@umcg.nl; j.fu@umcg.nl
- **Institution**: University Medical Center Groningen

## License

This project is licensed under the MIT License. See LICENSE file for details.

