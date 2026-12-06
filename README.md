\# Bacteria in meat outbreak: sequence analysis pipeline

* Aligned all 100 sequences with ClustalOmega (R package msa) because sequence lengths differ and MAFFT is not installed.
* &#x20;Distances: JC69 with pairwise.deletion = TRUE.
* k = 5 chosen because it has the highest mean silhouette width (0.81).
* Representative per group: the sequence with the lowest mean distance to the others in its group.
* Manual steps: renamed the zip file with mv and unzipped it with unzip.
* Step 1 (code/01\_prepare\_data.sh): copied all 100 FASTA files into data/working\_sequences/ and added the outlet name to each header with sed (e.g. >outlet\_01|seq013), so the outlet is kept after pooling the sequences.
* Step 2 (code/02\_identify\_groups.R, R 4.6.1): k-means (nstart = 25, set.seed(1)) on the first 10 PCoA axes, testing k from 2 to 10 and choosing k by mean silhouette width.
* Step 4 (code/03\_find\_orfs.py, Python 3.13.17, Biopython 1.88): translated all six reading frames (both strands) with genetic code table 11 (bacterial). Chose the longest stop-free stretch. All five representatives gave strand + and frame 0, with protein lengths 1162-1204 aa. Output: results/representative\_proteins.fasta



\## Overview

This project analyses 100 bacterial DNA sequences collected from food outlets.

The pipeline groups the sequences, identifies each group with BLASTP,and builds a phylogenetic tree.



\## Requirements

* R 4.6.1 with the packages msa, Biostrings, ape, cluster and ggplot2

Python 3.13.17 with Biopython 1.88



\## Data

The raw course data is not uploaded. To run the code, put the outlet folders in data/sequences\_by\_outlet/.



\## How to run

Run everything from the project folder, in this order (steps 01 to 07).

Step 01: bash code/01\_prepare\_data.sh (copies the FASTA files and adds the outlet name to each header)

Step 02: Rscript code/02\_identify\_groups.R (aligns the sequences, makes the two PCoA plots and finds the 5 groups)

Step 03: python code/03\_find\_orfs.py (finds the protein in each group's representative sequence)

Step 04: python code/04\_fetch\_references.py results/references\_seq033.fasta WP\_012751038.1 WP\_345360685.1 WP\_278856784.1 WP\_481737786.1 (downloads the reference proteins from NCBI; repeat for each of the 5 groups with its own accessions from results/reference\_notes.txt)

Step 05: python code/05\_rename.py (renames the sequences using results/names.txt)

Step 06: Rscript code/06\_align\_tree.R (aligns the 26 proteins)

Step 07: Rscript code/07\_tree.R (builds the rooted tree and saves results/tree.png)



\## Manual steps

Some steps were done by hand and are not in the scripts.

1. Renamed the course zip file with mv and unzipped it with unzip, then moved the outlet folders to data/sequences\_by\_outlet/.
2. Ran BLASTP on the NCBI website for the representative protein of each group, and saved the best matches in results/reference\_notes.txt
3. Chose four reference proteins for each group from the BLASTP results (the best hit plus three other genera found with an exclusion search), and E. coli RpoB (NP\_418414.1) as the outgroup.
4. Joined the representative proteins, the reference proteins and the outgroup into results/all\_proteins.fasta, and wrote results/names.txt (old name, new name) with echo.



\## Why these tools

1. Clustal Omega (R package msa) aligns the sequences because their lengths differ and MAFFT is not installed.
2. Distances between sequences were calculated with the JC69 model, which corrects for multiple changes at the same site and is simple, with pairwise.deletion = TRUE to ignore gaps.
3. k-means on the first 10 PCoA axes found the groups, and the mean silhouette width was used to choose k (k = 5 gave the highest value, 0.81).
4. The tree was built with neighbour-joining from protein distances (R package ape) and rooted with E. coli RpoB, because it is fast and simple for one protein.

