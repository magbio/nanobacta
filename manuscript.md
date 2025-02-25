## Manuscript Data

### Basecalled Nanopore FASTQ data

- Basecall command

```bash
# dorado v0.5.0

# FLO-MIN114
dorado basecaller --kit-name SQK-NBD114-24 --sample-sheet <sample_sheet> -r dna_r10.4.1_e8.2_400bps_sup@v4.3.0 <sequencing_run> > calls.bam

# FLO-FLG114 
dorado basecaller --kit-name SQK-NBD114-24 --sample-sheet <sample_sheet> -r dna_r10.4.1_e8.2_400bps_sup@v4.3.0 <sequencing_run> > calls.bam

samtools fastq calls.bam | seqkit rmdup -o <sample_fastq>

```

|DNA replicates (Nanopore)|Flowcell   |Sequencing kit|SRA accession                                                    |
|:------------------------|:----------|:-------------|:----------------------------------------------------------------|
|ATCC25922_Rep1_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655755](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655755)|
|ATCC25922_Rep2_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655754](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655754)|
|ATCC25922_Rep3_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655753](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655753)|
|ATCC25922_Rep4_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655752](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655752)|
|ATCC25922_Rep5_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655751](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655751)|
|ATCC25922_Rep6_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896192](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896192)|
|ATCC25922_Rep7_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896181](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896181)|
|ATCC25922_Rep8_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896175](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896175)|
|ATCC35218_Rep1_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655749](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655749)|
|ATCC35218_Rep2_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655748](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655748)|
|ATCC35218_Rep3_ONT       |FLO-MIN114 |SQK-NBD114.24 |[SRR30655746](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655746)|
|ATCC35218_Rep4_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655745](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655745)|
|ATCC35218_Rep5_ONT       |FLO-FLG114 |SQK-NBD114.24 |[SRR30655744](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655744)|
|ATCC35218_Rep6_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896232](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896232)|
|ATCC35218_Rep7_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896231](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896231)|
|ATCC35218_Rep8_ONT       |FLO-MIN114 |SQK-RBK114.24 |[SRR31896230](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896230)|
|DSM18211_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655747](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655747)|
|DSM18211_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655736](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655736)|
|DSM18211_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655735](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655735)|
|DSM18211_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655759](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655759)|
|DSM18211_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655758](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655758)|
|DSM18211_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896223](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896223)|
|DSM18211_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896222](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896222)|
|DSM18211_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896221](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896221)|
|DSM30007_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655742](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655742)|
|DSM30007_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655741](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655741)|
|DSM30007_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655740](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655740)|
|DSM30007_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655739](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655739)|
|DSM30007_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655738](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655738)|
|DSM30007_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896215](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896215)|
|DSM30007_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896213](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896213)|
|DSM30007_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896212](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896212)|
|DSM30104_Rep1_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655733](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655733)|
|DSM30104_Rep2_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655732](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655732)|
|DSM30104_Rep3_ONT        |FLO-MIN114 |SQK-NBD114.24 |[SRR30655731](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655731)|
|DSM30104_Rep4_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655730](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655730)|
|DSM30104_Rep5_ONT        |FLO-FLG114 |SQK-NBD114.24 |[SRR30655757](https://www.ncbi.nlm.nih.gov/sra/?term=SRR30655757)|
|DSM30104_Rep6_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896206](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896206)|
|DSM30104_Rep7_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896205](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896205)|
|DSM30104_Rep8_ONT        |FLO-MIN114 |SQK-RBK114.24 |[SRR31896204](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896204)|


### Illumina MiSeq Data

|DNA replicates (Illumina)|SRA accession                                                    |
|:------------------------|:----------------------------------------------------------------|
|17Y0242_Rep1_ILL         |[SRR31896202](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896202)|
|17Y0242_Rep2_ILL         |[SRR31896201](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896201)|
|17Y0242_Rep3_ILL         |[SRR31896200](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896200)|
|17Y0242_Rep4_ILL         |[SRR31896199](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896199)|
|17Y0242_Rep5_ILL         |[SRR31896198](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896198)|
|17Y0243_Rep1_ILL         |[SRR31896197](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896197)|
|17Y0243_Rep2_ILL         |[SRR31896196](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896196)|
|17Y0243_Rep3_ILL         |[SRR31896195](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896195)|
|17Y0243_Rep4_ILL         |[SRR31896194](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896194)|
|17Y0243_Rep5_ILL         |[SRR31896193](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896193)|
|13RY0008_Rep1_ILL        |[SRR31896191](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896191)|
|13RY0008_Rep2_ILL        |[SRR31896190](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896190)|
|13RY0008_Rep3_ILL        |[SRR31896189](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896189)|
|13RY0008_Rep4_ILL        |[SRR31896188](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896188)|
|13RY0008_Rep5_ILL        |[SRR31896187](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896187)|
|18Y0001_Rep1_ILL         |[SRR31896186](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896186)|
|18Y0001_Rep2_ILL         |[SRR31896185](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896185)|
|18Y0001_Rep3_ILL         |[SRR31896184](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896184)|
|18Y0001_Rep4_ILL         |[SRR31896183](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896183)|
|18Y0001_Rep5_ILL         |[SRR31896182](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896182)|
|14RY0049_Rep1_ILL        |[SRR31896180](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896180)|
|14RY0049_Rep2_ILL        |[SRR31896179](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896179)|
|14RY0049_Rep3_ILL        |[SRR31896178](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896178)|
|14RY0049_Rep4_ILL        |[SRR31896177](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896177)|
|14RY0049_Rep5_ILL        |[SRR31896176](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31896176)|

### Assemblies from long read only approach

[Genome assemblies (Chromosome only) using long read only approach](https://zenodo.org/records/14601976)


### Assemblies from short and long read approach

[Genome assemblies (Chromosome only) using combined short and long read approach](https://zenodo.org/records/14601976)
