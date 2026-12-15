### _E. coli_ analysis

The original E. coli analysis was based on the Vigue 2022 dataset, but this was made up of only protein domains. It was also hard to link these to the alphafold-based structure proteins based on the E. coli K12 strain proteome. Accordingly, I re-ran the E. coli allele frequency workflow based on the "allelome" dataset from Catoiu and colleagues (2023): https://doi.org/10.1073/pnas.2218835120.

This dataset is actually much more convenient to process as it provides the segregating codons and allele frequencies directly.

1. Parse allelome files to get single table

Did so locally with this R script:
```
parse_allelome_seg_subs.R
```

Which produces `parsed_allelome_variants.tsv.gz`

2. *VespaG*
Ran commit version 660b17c6964eb6db8e3f3bee2b8bbd3f9f574d23.

Note that option that normalized predictions to be between 0-1 is set.

Also, VespaG needs to be run from the tool directory (currently anyway).

```
cd /mfs/gdouglas/local/prg/VespaG

python -m vespag predict \
	--input /mfs/gdouglas/projects/aa_selection/vespag/ecoli/translated_aligned_consensus.faa \
	--output /mfs/gdouglas/projects/aa_selection/vespag/ecoli/vespag_out \
	--normalize

gzip /mfs/gdouglas/projects/aa_selection/vespag/ecoli/vespag_out/*csv
```

Then (in the same folder as in earlier commands) to get the VespaG predictions in preference-format:
```
python ~/scripts/aa_distance_explore/compute_prefs/vespag_to_pref.py \
	-i Ecoli_focal_seqs_vespag_output \
	-o prefs/vespag \
	--ref_fill NA \
	--no_sum_scale
```

And same idea to get ThermoMPNN preferences:
```
python ~/scripts/aa_distance_explore/compute_prefs/thermoMPNN_to_pref.py \
        -i Ecoli_focal_seqs_ThermoMPNN_output \
        -o prefs/thermoMPNN \
        --ref_fill NA \
        --no_sum_scale
```


3. Identify buried vs. exposed residues of proteins

Used this script to cross-reference allelome proteins against the E. coli AlphaFold proteome, for which I had computed DSSP values (for classifying sites as buried or exposed). This first involved processing the proteome data with scripts in `identify_buried_vs_exposed/`.
```
python cross_ref_ecoli_alphafold_vs_allelome_proteins.py
```

4. Combine substitutions, preferences, and DSSP values

```
python combine_subs_prefs_and_dssp_Ecoli.py
```

Output table written to "parsed_allelome_variants_w_prefs_dssp.tsv.gz".

5. Polarized variants with outgroups

The variants were polarized using outgroup amino acid states with the workflow described in the "polarize_allele_workflows" sections of our Zenodo repository. We provide this separately as we wanted this workflow to be modular, as we expect this polarization step could be useful for many other analyses.

We used the script `add_likely_ancestral_AA.py` to add in the ancestral amino acid to the table, producing `parsed_allelome_variants_w_prefs_dssp_w_anc.tsv.gz`.


6. Prepare final table and fit models

```
ecoli_prep_final_snv_anc_table.R
```

The final table is `parsed_allelome_variants_w_prefs_dssp_w_anc_prep.tsv.gz`, which was analyzed in R using `ecoli_pref_vs_maf_models.R` to produce the results table `ecoli_pref_vs_AF_model_results.tsv.gz`.
