
prefix <- "Lentil_238.merged.raw"
d <- rbind(
  transform(read.table(paste0(prefix, ".SNPs.SUBSET.round1.annotations.tsv"), header = TRUE, sep = "\t"), set = "SNP"),
  transform(read.table(paste0(prefix, ".INDELs.SUBSET.round1.annotations.tsv"), header = TRUE, sep = "\t"), set = "INDEL")
)
d$CHROM <- sub("Lcu.2RBY.", "", d$CHROM)

p <- ggplot(d, aes(POS / 1e6, fill = set)) +
  geom_histogram(binwidth = 5, position = "identity", alpha = 0.6) +
  facet_wrap(~CHROM, scales = "free_x") +
  scale_fill_manual(values = c(SNP = "#6F89AD", INDEL = "#B14554")) +
  labs(x = "Position (Mb)", y = "Sampled variants per 5 Mb", fill = NULL) +
  theme_bw()

p
ggsave("subset_distribution.png", p, width = 10, height = 6, dpi = 300)
