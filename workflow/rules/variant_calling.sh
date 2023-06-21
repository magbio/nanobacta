#! /bin/bash -e

required
clair3 + minimap2

#assemble with skesa
#download clair3_models
git clone https://github.com/nanoporetech/rerio
#recent models from ont
#all clair3_models
./download_model.py --clair3
#specific model
./download_model.py clair3_models/r1041_e82_400bps_sup_g615_model

#other models from clair3
wget http://www.bio8.cs.hku.hk/clair3/clair3_models/clair3_models.tar.gz
tar xzvf clair3_models.tar.gz


#mapping
minimap2  -t 64 -ax map-ont ATCC13124.fasta N0006-16S0523-D1_barcode13.fastq.gz | samtools view -hb -@ 64 | samtools sort -@ 64 -o output.bam


#indexing
samtools index output.bam

#ref -Reference index fai
samtools faidx ATCC13124.fasta


export PERL5LIB=""


#run clair3
X_ run_clair3.sh --bam_fn=output.bam --ref_fn=ATCC13124.fasta --output=OUTPUT_DIR --threads=64 --platform=ont --model_path=../basecall_models/r1041_e82_400bps_sup_g615/

#2nd call
run_clair3.sh --bam_fn=output.bam --ref_fn=ATCC13124.fasta --output=OUTPUT_DIR2 --threads=64 --platform=ont --model_path=../basecall_models/r1041_e82_400bps_sup_g615/ --no_phasing_for_fa --include_all_ctgs --min_coverage=10 --call_snp_only


run_clair3.sh --bam_fn=output.bam --ref_fn=contigs.fa  --output=OUTPUT_DIR3 --threads=64 --platform=ont --model_path=../basecall_models/r1041_e82_400bps_sup_g615/ --no_phasing_for_fa --include_all_ctgs --min_coverage=10 --call_snp_only --haploid_precise --remove_intermediate_dir --chunk_size=100000 --min_contig_size=1500


bcftools consensus --fasta-ref ATCC13124.fasta --haplotype 1 OUTPUT_DIR3/merge_output.vcf > OUTPUT_DIR3/merge_output.vcf.fasta.fasta


<< 'COMMENT':
#published data: https://www.microbiologyresearch.org/content/journal/mgen/10.1099/mgen.0.000545
COMMENT

#get data
fasterqdump SRR7477813 SRR9987849 SRR9987850 SRR9987851 #ont
fasterq-dump --split-files SRR6052868 SRR7223105 SRR6001344 SRR6052929 #illumina

ln -sf SRR9987849.fastq case_A.ont
ln -sf SRR7477813.fastq case_D.ont
ln -sf SRR9987850.fastq case_C.ont
ln -sf SRR9987851.fastq case_B.ont
for i in SRR6001344; do ln -s "$i"_1.fastq case_C_1.fastq && ln -s "$i"_2.fastq case_C_2.fastq; done
for i in SRR6052868; do ln -s "$i"_1.fastq case_A_1.fastq && ln -s "$i"_2.fastq case_A_2.fastq; done
for i in SRR7223105; do ln -s "$i"_1.fastq case_B_1.fastq && ln -s "$i"_2.fastq case_B_2.fastq; done
for i in SRR6052929; do ln -s "$i"_1.fastq case_D_1.fastq && ln -s "$i"_2.fastq case_D_2.fastq; done
#run skesa on illumina
for i in  case_A case_B case_C case_D; do skesa --reads "$i"_1.fastq,"$i"_2.fastq > "$i".fasta; done
#align to same sample assembly w illumina
for i in case_A case_B case_C case_D ; do minimap2  -t 64 -ax map-ont "$i".fasta "$i".ont | samtools view -hb -@ 64 | samtools sort -@ 64 -o "$i".bam ; done
#index bam & ref
for i in case_A case_B case_C case_D ; do samtools index "$i".bam ; done
for i in case_A case_B case_C case_D ; do samtools faidx "$i".fasta ; done
#call variants with clair3
for i in case_A case_B case_C case_D ; do run_clair3.sh --bam_fn="$i".bam --ref_fn="$i".fasta  --output="$i" --threads=64 --platform=ont --model_path=../../clair3_models/ont_guppy5/ --no_phasing_for_fa --include_all_ctgs --min_coverage=10 --call_snp_only --haploid_precise --remove_intermediate_dir --min_contig_size=1500 chunk_size=10000; done


#map with minimap2
for i in SRR7477813 SRR9987849 SRR9987850 SRR9987851 ; do mkdir -p  $i; minimap2  -t 64 -ax map-ont BA000007.3.fasta "$i".fastq | samtools view -hb -@ 64 | samtools sort -@ 64 -o "$i"/"$i".bam ; done
#index bam and ref
for i in SRR7477813 SRR9987849 SRR9987850 SRR9987851 ; do samtools index "$i"/"$i".bam ; done
samtools faidx BA000007.3.fasta
#perl conflict
export PERL5LIB=""
#call variants with clair3
for i in SRR7477813 SRR9987849 SRR9987850 SRR9987851 ; do run_clair3.sh --bam_fn="$i"/"$i".bam --ref_fn=BA000007.3.fasta  --output="$i" --threads=64 --platform=ont --model_path=../clair3_models/ont_guppy5/ --no_phasing_for_fa --include_all_ctgs --min_coverage=10 --call_snp_only --haploid_precise --remove_intermediate_dir --min_contig_size=1500 ; done
#build pseudgenome -> reference seeded with sample variants



Table S4: For each of the 100 simulated-read genomes, we conducted a Kendall-rank correlation test using all available assemblies between the assembly's known identity (as determined by alignment to the reference) and 10 different potential predictors. Per-genome Kendall rank correlation coefficients (tau) for each predictor are shown here as a heatmap, ranging from -1 (red) to 1 (blue). The mean Kendall rank correlation coefficient (tau) for each predictor was then calculated to determine which of the predictors was overall most correlated with assembly identity. Three of the predictors were based on Prodigal gene predictions: prodigal_count, total_prodigal_length and mean_prodigal_length. Two of the predictors were based on totals from a SAM file of short-read alignments to the assembly: total_mapq and total_alignment_score. Five of the predictors came from the ALE (Assembly Likelihood Estimator) tool: ale_score, ale_place_avg, ale_insert_avg, ale_kmer_avg and ale_depth_score_avg.
