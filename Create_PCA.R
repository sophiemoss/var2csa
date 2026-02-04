# PCA / MDS from PLINK .dist with metadata overlay
# Fixes:
# - remove bad samples from distance matrix
# - ensure metadata matches the kept samples (including SRR IDs)
# - robust ID normalization (trim whitespace) before joins

library(showtext)
library(dplyr)
library(ggplot2)
library(ape)
library(viridis)
library(scales)
library(tibble)

showtext_auto()

workdir  <- "/mnt/storage11/sophie/var2csa"
prefix   <- "Pf_var2csa"            # Prefix for plink files
metadata <- "var2csa_metadata.csv"  # Metadata CSV path (relative or absolute)

calc_variance_explained <- function(pc_points) {
  vars <- round(pc_points$eig / sum(pc_points$eig) * 100, 1)
  names(vars) <- paste0("PC", seq_len(length(vars)))
  vars
}

# ---- METADATA ----
met <- read.csv(metadata, stringsAsFactors = FALSE) %>%
  mutate(
    wgs_id = trimws(wgs_id)     # normalize key
  )

# ---- DISTANCE INPUTS ----
dist <- read.table(file.path(workdir, paste0(prefix, ".dist")), header = FALSE)
id   <- read.table(file.path(workdir, paste0(prefix, ".dist.id")), header = FALSE) %>%
  mutate(
    V1 = trimws(V1),
    V2 = trimws(V2)
  )

# Join id list to metadata (for naming rows/cols) using normalized IDs
# NOTE: this is just to label the distance matrix; later we rebuild metadata after filtering.
desc <- id %>%
  left_join(met, by = c("V1" = "wgs_id"))

# Convert dist to matrix and label with IDs (must match nrow(id))
dist_m <- as.matrix(dist)
stopifnot(nrow(dist_m) == nrow(desc), ncol(dist_m) == nrow(desc))

colnames(dist_m) <- desc$V1
rownames(dist_m) <- desc$V1

# ---- REMOVE BAD SAMPLES ----
bad <- is.na(dist_m) | is.nan(dist_m)

# drop totally broken samples (only themselves non-NA)
broken <- rownames(dist_m)[rowSums(bad) == (ncol(dist_m) - 1)]
dist1 <- dist_m[!(rownames(dist_m) %in% broken),
                !(colnames(dist_m) %in% broken)]

# drop any remaining partially missing samples
keep <- rowSums(is.na(dist1) | is.nan(dist1)) == 0
dist_final <- dist1[keep, keep]

cat("Samples after filtering:", nrow(dist_final), "\n")

# There are now 13379 samples after filtering

# ---- PCA / MDS ----
cmd  <- cmdscale(dist_final, k = 10, eig = TRUE, x.ret = TRUE)
vars <- calc_variance_explained(cmd)

# ---- BUILD METADATA THAT MATCHES KEPT SAMPLES ----
keep_ids <- rownames(dist_final)

# Build a robust join key (trim whitespace)
met2 <- met %>%
  mutate(id_key = trimws(wgs_id))

id2 <- id %>%
  transmute(
    sample_id = V1,
    iid       = V2,
    id_key    = trimws(V1)
  )

# Join id list to metadata via id_key, then subset & order to match keep_ids
desc_keep <- id2 %>%
  left_join(met2, by = "id_key") %>%
  filter(sample_id %in% keep_ids) %>%
  slice(match(keep_ids, sample_id))

# ---- PCA COORDINATES + METADATA OVERLAY ----
df <- as.data.frame(cmd$points, stringsAsFactors = FALSE)
df$sample_id <- rownames(df)
colnames(df) <- sub("^V", "PC", colnames(df))  # V1 -> PC1 etc.

df <- df %>%
  left_join(
    desc_keep %>%
      transmute(
        sample_id,
        country = gsub("_", " ", Country),
        region  = gsub("_", " ", Region)
      ),
    by = "sample_id"
  )

# ---- SANITY CHECKS ----
stopifnot(nrow(df) == length(keep_ids))
stopifnot(all(df$sample_id == keep_ids))

missing_n <- sum(is.na(df$country))
cat("Missing country metadata for", missing_n, "samples\n")
if (missing_n > 0) {
  print(head(df$sample_id[is.na(df$country)]))
}

# Choose how you want to handle missing metadata in plots:
# Option 1: label missing as "Unknown"
df <- df %>%
  mutate(
    country = ifelse(is.na(country), "Unknown", country),
    region  = ifelse(is.na(region),  "Unknown", region)
  )

# ---- PLOTTING SETTINGS ----

color_by <- "region"  # or "country"

p <- ggplot(df %>% filter(country != "Unknown"),
            aes(PC1, PC2, color = .data[[color_by]])) +
  geom_point(size = 0.3, alpha=0.6) +
  scale_color_viridis_d() +
  labs(
    x = paste0("PC1 (", vars["PC1"], "%)"),
    y = paste0("PC2 (", vars["PC2"], "%)"),
    title = "VAR2CSA",
    color = color_by
  ) +
  theme_classic(base_size = 22)

png("var2csa_by_region.png", width=2000, height=2000, res = 600)  # defaults to 480x480 px unless you set width/height
print(p)                                 # IMPORTANT for png() device
dev.off()                                # IMPORTANT to write/close the file
