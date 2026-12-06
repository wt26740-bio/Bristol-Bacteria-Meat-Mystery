\# Draft notes

* Aligned all 100 sequences with ClustalOmega (R package msa) because sequence lengths differ and MAFFT is not installed.
* &#x20;Distances: JC69 with pairwise.deletion = TRUE.
* k = 5 chosen because it has the highest mean silhouette width (0.81).
* Representative per group: the sequence with the lowest mean distance to the others in its group.
* Manual steps: renamed the zip file with mv and unzipped it with unzip.
* Step 1 (code/01\_prepare\_data.sh): copied all 100 FASTA files into data/working\_sequences/ and added the outlet name to each header with sed (e.g. >outlet\_01|seq013), so the outlet is kept after pooling the sequences.
* Step 2 (code/02\_identify\_groups.R, R 4.6.1): k-means (nstart = 25, set.seed(1)) on the first 10 PCoA axes, testing k from 2 to 10 and choosing k by mean silhouette width.
* Step 4 (code/03\_find\_orfs.py, Python 3.13.17, Biopython 1.88): translated all six reading frames (both strands) with genetic code table 11 (bacterial). Chose the longest stop-free stretch. All five representatives gave strand + and frame 0, with protein lengths 1162-1204 aa. Output: results/representative\_proteins.fasta

