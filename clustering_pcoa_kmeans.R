list.files()
library(ape)
library(ggplot2)
library(cluster)

seqs <- read.dna("all_sequences.fasta", format = "fasta")
aligned <- read.dna("aligned_sequences.fasta", format = "fasta")
aligned

jc_dist <- ape::dist.dna(aligned, model = "JC69")
pcoa_result <- cmdscale(jc_dist, k = 10, eig = TRUE)
pcoa_result$eig[1:4]

pcoa_df <- as.data.frame(pcoa_result$points)
colnames(pcoa_df) <- paste0("PCoA", seq_len(ncol(pcoa_df)))
eig <- pcoa_result$eig
variance <- 100 * eig / sum(eig[eig > 0])
pcoa_df$outlet <- sub("_seq.*", "", rownames(pcoa_df))

table(pcoa_df$outlet)

p1 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = outlet)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA coloured by outlet",
    colour = "Outlet"
  ) +
  theme_classic(
  )
p1

pcoa_coords <- pcoa_df[, paste0("PCoA", 1:10)]
pcoa_dist <- dist(pcoa_coords)

set.seed(123)
k_values <- 2:10
mean_silhouette <- numeric(length(k_values))
for (i in seq_along(k_values)) {
  km_test <- kmeans(pcoa_coords, centers = k_values[i], nstart = 25)
  sil <- silhouette(km_test$cluster, pcoa_dist)
  mean_silhouette[i] <- mean(sil[, "sil_width"])
}

optimal_k <- k_values[which.max(mean_silhouette)]

mean_silhouette
optimal_k

set.seed(123)
km_optimal <- kmeans(pcoa_coords, centers = optimal_k, nstart = 25)
pcoa_df$Clusters <- factor(km_optimal$cluster)

table(pcoa_df$Clusters)

p2 <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, colour = Clusters)) +
  geom_point(size = 3, alpha = 0.9) +
  labs(
    x = paste0("PCoA1 (", round(variance[1], 1), "%)"),
    y = paste0("PCoA2 (", round(variance[2], 1), "%)"),
    title = "PCoA coloured by k-means cluster",
    colour = "Cluster"
  ) +
  theme_classic()
p2

table(pcoa_df$Clusters, pcoa_df$outlet)

jc_mat <- as.matrix(jc_dist)
members <- rownames(pcoa_df)[pcoa_df$Clusters == 1]
avg_dist <- rowMeans(jc_mat[members, members])
sort(avg_dist)[1:3]

members <- rownames(pcoa_df)[pcoa_df$Clusters == 2]
avg_dist <- rowMeans(jc_mat[members, members])
sort(avg_dist)[1:3]

members <- rownames(pcoa_df)[pcoa_df$Clusters == 3]
avg_dist <- rowMeans(jc_mat[members, members])
sort(avg_dist)[1:3]

members <- rownames(pcoa_df)[pcoa_df$Clusters == 4]
avg_dist <- rowMeans(jc_mat[members, members])
sort(avg_dist)[1:3]

members <- rownames(pcoa_df)[pcoa_df$Clusters == 5]
avg_dist <- rowMeans(jc_mat[members, members])
sort(avg_dist)[1:3]

reps <- c("outlet_05_seq033", "outlet_08_seq092", "outlet_05_seq074", "outlet_02_seq053", "outlet_02_seq077")
write.dna(seqs[reps], file = "representatives.fasta", format = "fasta", nbcol = -1, colsep = "")

length(read.dna("representatives.fasta", format = "fasta"))
