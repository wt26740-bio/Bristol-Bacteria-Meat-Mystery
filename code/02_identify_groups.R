library(ape)
library(Biostrings)
library(msa)
files <- list.files("data/working_sequences", full.names = TRUE)
dna <- do.call(c, lapply(files, readDNAStringSet))
aln <- msa(dna, method = "ClustalOmega")
aln_ape <- msaConvert(aln, type = "ape::DNAbin")
write.dna(aln_ape, "results/aligned_all.fasta", format = "fasta")
jc_dist <- dist.dna(aln_ape, model = "JC69", pairwise.deletion = TRUE)
summary(as.vector(jc_dist))
pcoa <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_df <- as.data.frame(pcoa$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
pcoa_df$outlet <- sub("\\|.*", "", rownames(pcoa_df))
library(ggplot2)
variance <- 100 * pcoa$eig / sum(pcoa$eig[pcoa$eig > 0])
p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of JC69 distances, coloured by food outlet"
  ) +
  theme_classic()
ggsave("results/pcoa_by_outlet.png", p1, width = 7, height = 5, dpi = 300)
library(cluster)
set.seed(1)
pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
pcoa_dist <- dist(pcoa_coords)
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))
for (i in seq_along(k_values)) {
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}
print(data.frame(k = k_values, mean_silhouette = mean_silhouette))
png("results/silhouette_by_k.png", width = 1400, height = 1000, res = 200)
plot(k_values, mean_silhouette, type = "b", pch = 19,
     xlab = "Number of clusters (k)", ylab = "Mean silhouette width",
     main = "Choosing the number of clusters")
dev.off()
best_k <- k_values[which.max(mean_silhouette)]
km <- kmeans(pcoa_coords, centers = best_k, nstart = 25)
pcoa_df$group <- factor(km$cluster)
table(pcoa_df$group, pcoa_df$outlet)
p2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = group)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA of JC69 distances, coloured by k-means group"
  ) +
  theme_classic()
ggsave("results/pcoa_by_group.png", p2, width = 7, height = 5, dpi = 300)
group_outlet <- table(pcoa_df$group, pcoa_df$outlet)
write.csv(as.data.frame.matrix(group_outlet), "results/group_by_outlet.csv")
dist_mat <- as.matrix(jc_dist)
reps <- sapply(levels(pcoa_df$group), function(g) {
  members <- rownames(pcoa_df)[pcoa_df$group == g]
  names(which.min(rowMeans(dist_mat[members, members])))
})
print(reps)
writeXStringSet(dna[names(dna) %in% reps], "results/representative_sequences.fasta")
write.csv(data.frame(group = names(reps), representative = reps), "results/representatives.csv", row.names = FALSE)
