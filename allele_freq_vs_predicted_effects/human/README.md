### Human analysis

Commands run to explore allele frequencies of non-synonymous mutations in human proteins.

1. Prepare Gencode proteins matching RaSP predictions

First, downloaded all gnomAD v4.1 exome VCFs and the Gencode protein FASTA.

Then parsed out Gencode protein sequences that match RaSP sequences. Keep only one matching protein per gene (which resulted in six matching proteins being excluded).

```
# First, to get RaSP protein FASTA.
python aa_distance_explore/allele_freq_vs_predicted_effects/human/rasp_human_seqs_to_fasta.py
gzip aa_distance/prerun_struc_prefs/rasp_preds_alphafold_UP000005640_9606_HUMAN_v2.fasta

# Then to run main command.
python rasp_seqs_vs_gencode.py
```

That command produced 'gencode.v45.pc_translations_rasp.fa', which contains the Gencode proteins of interest (intersecting with RaSP predictions).

2. Parse non-synonymous mutations per chromosome

```
cd ~/projects/aa_selection/human_variants/nonsyn_snvs/
mkdir by_chrom

for VCF in ~/projects/aa_selection/human_variants/gnomAD_v4.1/vcfs/*.vcf.bgz; do
	BASENAME=$( basename $VCF .vcf.bgz )
	CHR=${BASENAME/gnomad.exomes.v4.1.sites./}
	echo "python ~/scripts/aa_distance_explore/allele_freq_vs_predicted_effects/human/parse_gnomAD_vcf.py \
	        -v $VCF \
	        -f ~/projects/aa_distance/human_variants/gencode/gencode.v45.pc_translations_rasp.fa.gz \
	        > ~/projects/aa_distance/human_variants/nonsyn_snvs/by_chrom/$CHR.tsv" \
        >> parse_gnomAD_cmds.sh
done

cat parse_gnomAD_cmds.sh | parallel -j 32 --joblog parse_gnomAD_cmds.log '{}'

python ~/local/parallel_joblog_summary/joblog_summary.py --cmds parse_gnomAD_cmds.sh --log parse_gnomAD_cmds.log

parallel -j 24 --eta 'gzip {}' ::: by_chrom/*tsv
```


3. Restrict to variants that passed gnomAD's filters

The above script does not check the VCF FILTER field, so this was done as a separate step later. First, pulled the FILTER value for every qualifying missense SNV out of the VCFs, writing one file per chromosome to 'sitefilters/'

```
mkdir -p sitefilters

cat > get_sitefilters.sh << 'EOF'
#!/bin/bash
set -euo pipefail
CHR=$1
curl -sSf https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.${CHR}.vcf.bgz \
  | zcat \
  | awk -F'\t' '!/^#/ && $7!~/AC0/ && length($4)==1 && length($5)==1 && index($8,"missense_variant") {print $1"\t"$2"\t"$4"\t"$5"\t"$7}' \
  | gzip > sitefilters/${CHR}.tsv.gz
EOF

for CHR in chr{1..22} chrX chrY; do
    echo "bash get_sitefilters.sh $CHR"
done > get_sitefilters_cmds.sh

cat get_sitefilters_cmds.sh | parallel -j 8 --joblog get_sitefilters_cmds.log '{}'

awk -F'\t' 'NR>1 && ($7!=0 || $8!=0)' get_sitefilters_cmds.log
```

Then subset the parsed tables to PASS sites only:
```
mkdir by_chrom_filt

for chrfile in ~/aa_distance/human_variants/gnomAD_v4.1/sitefilters/*.tsv.gz; do
	basefile=$( basename $chrfile )
	echo $basefile
	python ~/scripts/aa_distance_explore/allele_freq_vs_predicted_effects/human/keep_passed_sites_only.py \
		$chrfile \
		by_chrom/${basefile} \
		by_chrom_filt/${basefile}
done
```

4. Prepare FASTAs of proteins with called SNVs

Parse the non-synonymous mutations identified, output a new FASTA of the protein sequences of all proteins with at least one non-synonymous mutation called (written to 'gencode_w_snv.faa').
Also, output a FASTA with the corresponding gencode CDS (nucleotide) sequences for these proteins, which will be downloaded (written to 'gencode_w_snv.fna').

These files were produced with this command:
```
python ~/aa_distance_explore/allele_freq_vs_predicted_effects/human/prep_gencode_fastas_w_snvs.py
```


5. Infer amino acid preferences per site

Infer amino acid preferences per site based on consensus sequences, with VespaG, RaSP, and ThermoMPNN.

VespaG threw error due to X residues. Ran this command to convert all X residues to M (which were in the beginning of sequence). Note that predictions for these sites should be skipped, just added to get it working. Also replaced all 'U' residues with 'C' (which again was just to get VespaG running, and predictions for these sites were ignored in downstream analyses). Written to `gencode_w_snv_noambig.faa`.

```
python ~/aa_distance_explore/allele_freq_vs_predicted_effects/human/check_ambig_and_replace.py
```

Then ran VespaG.

```
# Internal note: On SP5000
cd /mfs/gdouglas/local/prg/VespaG

python -m vespag predict \
	--input /mfs/gdouglas/projects/aa_distance/vespag/human/gencode_w_snv_noambig.faa \
	--output /mfs/gdouglas/projects/aa_distance/vespag/human/vespag_out \
	--normalize

parallel -j 60 --eta 'gzip {}' ::: /mfs/gdouglas/projects/aa_distance/vespag/human/vespag_out/*csv
```

Then (in the same folder as in earlier commands) to get the VespaG predictions in preference-format:
```
python ~/scripts/aa_distance_explore/compute_prefs/vespag_to_pref.py \
	-i vespag_out \
	-o prefs/vespag \
	--ref_fill NA \
    --no_sum_scale
```

To get RASP scores per protein:
```
mkdir /home6/gmdougla/projects/aa_distance/human_variants/nonsyn_snvs/tmp

python ~/scripts/aa_distance_explore/allele_freq_vs_predicted_effects/human/raw_rasp_scores_per_protein.py

mv tmp/ prefs/rasp
```

Then to get ThermoMPNN preferences too.
```
python ~/scripts/aa_distance_explore/compute_prefs/thermoMPNN_to_pref.py \
        -i /home6/gmdougla/projects/aa_distance/human_variants/UP000005640_9606_HUMAN_v4_ThermoMPNN_out/ \
        -o prefs/thermoMPNN \
        --ref_fill NA \
        --no_sum_scale
```

6. Identify buried vs. exposed residues of proteins

Cross-referenced the focal proteins against the human AlphaFold proteome, for which I had computed DSSP values (for classifying sites as buried or exposed). This first involved processing the proteome data with scripts in `identify_buried_vs_exposed/`.

```
python ../identify_buried_vs_exposed/human_find_matching_pdb_vs_focal_sequences.py
```

7. Combine substitutions, preferences, and DSSP values

```
python combine_subs_and_prefs_human.py \
	> ~/projects/aa_distance/human_variants/nonsyn_snvs/human_snvs_w_prefs.tsv

gzip ~/projects/aa_distance/human_variants/nonsyn_snvs/human_snvs_w_prefs.tsv
```

For convenience in terms of how I developed the pipeline, I wrote a separate script for adding the ThermoMPNN preferences and the DSSP-based buried/exposed classifications to this table. It is hardcoded and writes to 'human_snvs_w_prefs_dssp.tsv.gz'.
```
python combine_subs_prefs_and_dssp_human.py
```

8. Polarize variants with outgroups

Variants were polarized against chimpanzee, gorilla, and Sumatran orangutan using the workflow described in the "polarize_allele_workflows" section of our Zenodo repository. We provide this separately as we wanted this workflow to be modular, as we expect this polarization step could be useful for many other analyses.

That workflow ends by adding the ancestral amino acid to the table from above, producing 'human_snvs_w_prefs_dssp_anc_aa.tsv.gz'.


9. Prepare final table and fit models

```
human_prep_final_snv_anc_table.R
```

The final table is 'human_snvs_w_prefs_dssp_anc_aa_prep.tsv.gz', which was analyzed in R using `human_pref_vs_AF_models.R` to produce the results table 'human_pref_vs_AF_model_results.tsv.gz'.
