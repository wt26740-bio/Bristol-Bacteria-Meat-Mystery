# Bacteria in meat outbreak: sequence analysis pipeline



## Overview

This project analyses 100 bacterial DNA sequences collected from food outlets.

The pipeline groups the sequences, identifies each group with BLASTP, and builds a phylogenetic tree.



## Requirements

* R 4.6.1 with the packages msa, Biostrings, ape, cluster and ggplot2

Python 3.13.17 with Biopython 1.88



## Data

The raw course data is not uploaded. To run the code, put the outlet folders in data/sequences_by_outlet/.



## How to run

Run everything from the project folder, in this order (steps 01 to 08).

Manual steps are done between the scripts: Manual step 1 before Step 01, Manual steps 2 and 3 after Step 03 and before Step 04, and Manual step 4 after Step 04 and before Step 05.

Step 01: bash code/01_prepare_data.sh (copies the FASTA files and adds the outlet name to each header)

Step 02: Rscript code/02_identify_groups.R (aligns the sequences, makes the two PCoA plots and finds the 5 groups)

Step 03: python code/03_find_orfs.py (finds the protein in each group's representative sequence)

Step 04: python code/04_fetch_references.py results/references_seq033.fasta WP_012751038.1 WP_345360685.1 WP_278856784.1 WP_481737786.1 (downloads the reference proteins from NCBI; repeat for each of the 5 groups with its own accessions from results/reference_notes.txt)

Step 05: python code/05_rename.py (renames the sequences using results/names.txt)

Step 06: Rscript code/06_align_tree.R (aligns the 26 proteins)

Step 07: Rscript code/07_tree.R (builds the rooted tree and saves results/tree.png)

Step 08: Rscript code/08_fisher_test.R (tests whether Group 1 is linked to outlets 01 and 02)



## Manual steps

Some steps were done by hand and are not in the scripts.

1. Renamed the course zip file with mv and unzipped it with unzip, then moved the outlet folders to data/sequences_by_outlet/.
2. Ran BLASTP on the NCBI website for the representative protein of each group, and saved the best matches in results/reference_notes.txt
3. Chose four reference proteins for each group from the BLASTP results (the best hit plus three other genera found with an exclusion search), and E. coli RpoB (NP_418414.1) as the outgroup.
4. Joined the representative proteins, the reference proteins and the outgroup into results/all_proteins.fasta, and wrote results/names.txt (old name, new name) with echo.



## Why these tools

1. Clustal Omega (R package msa) aligns the sequences because their lengths differ and MAFFT is not installed.
2. Distances between sequences were calculated with the JC69 model, which corrects for multiple changes at the same site and is simple, with pairwise.deletion = TRUE to ignore gaps.
3. k-means on the first 10 PCoA axes found the groups, and the mean silhouette width was used to choose k (k = 5 gave the highest value, 0.81).
4. The tree was built with neighbour-joining from protein distances (R package ape) and rooted with E. coli RpoB, because it is fast and simple for one protein.
5. The representative of each group is the sequence with the lowest mean distance to the others in its group.
6. Proteins were found by translating all six reading frames with genetic code table 11 (bacterial) and taking the longest stop-free stretch that contains at least one methionine (M).



## AI use



The AI use declaration and the summary of prompts are in AI_USE.md.

