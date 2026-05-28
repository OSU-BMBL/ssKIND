#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggforce)
})

GWAS_DIR <- "<BASE_DIR>/GWAS"
FIG_DIR  <- file.path(GWAS_DIR, "figures")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

DISEASES <- c("AD", "ALS", "PD", "HD")
DISEASE_COLORS <- c(ALS="#9A0F03", AD="#AACCAA", PD="#F8766D", HD="#055864")

EXCLUDE_REGIONS <- c("Mixed", "Frontal Lobe")
REGION_SHORT <- c(
  "Prefrontal Cortex"="PFC", "Motor Cortex"="MCX", "Occipital Lobe"="OL",
  "Temporal Lobe"="TL", "Entorhinal Cortex"="EC", "Hippocampus"="HPC",
  "Cingulate Cortex"="CC", "Superior Parietal Gyrus"="SPG",
  "Temporal Gyrus"="TG", "Substantia Nigra"="SN",
  "Frontal Lobe"="FL", "Caudate Nucleus"="CN", "Putamen"="PUT",
  "Nucleus Accumbens"="NAcc", "Midbrain"="MID", "Insular Cortex"="IC",
  "Somatosensory Cortex"="SSC", "Visual Cortex"="VC",
  "Occipitaltemporal Cortex"="OTC", "Temporal Gyrus"="TG",
  "Calcarine Cortex"="CalC", "Gray Matter"="GM", "White Matter"="WM",
  "Cerebral Cortex"="CCtx", "Parietal Lobe"="PL", "Pons"="Pons",
  "Cerebellum"="CBL", "Thalamus"="THL"
)
GAP       <- 0.5
MIN_CELLS <- 50

CT_GROUP <- c(
  "Upper-layer intratelencephalic"    = "Excitatory Neurons",
  "Deep-layer intratelencephalic"     = "Excitatory Neurons",
  "Thalamic excitatory"               = "Excitatory Neurons",
  "Amygdala excitatory"               = "Excitatory Neurons",
  "Deep-layer corticothalamic and 6b" = "Excitatory Neurons",
  "Deep-layer near-projecting"        = "Excitatory Neurons",
  "Hippocampal CA4"                   = "Excitatory Neurons",
  "Hippocampal CA1-3"                 = "Excitatory Neurons",
  "Hippocampal dentate gyrus"         = "Excitatory Neurons",
  "Midbrain-derived inhibitory"       = "Inhibitory Neurons",
  "Cerebellar inhibitory"             = "Inhibitory Neurons",
  "LAMP5-LHX6 and Chandelier"         = "Inhibitory Neurons",
  "CGE interneuron"                   = "Inhibitory Neurons",
  "MGE interneuron"                   = "Inhibitory Neurons",
  "Medium spiny neuron"               = "Inhibitory Neurons",
  "Eccentric medium spiny neuron"     = "Inhibitory Neurons",
  "Astrocyte"                         = "Glia",
  "Bergmann glia"                     = "Glia",
  "Oligodendrocyte"                   = "Glia",
  "Oligodendrocyte precursor"         = "Glia",
  "Committed oligodendrocyte precursor" = "Glia",
  "Microglia"                         = "Glia",
  "Vascular"                          = "Barrier & Support",
  "Fibroblast"                        = "Barrier & Support",
  "Choroid plexus"                    = "Barrier & Support",
  "Ependymal"                         = "Barrier & Support"
)
GROUP_ORDER  <- c("Excitatory Neurons", "Inhibitory Neurons", "Glia", "Barrier & Support")
GROUP_COLORS <- c(
  "Excitatory Neurons" = "#E8A87C",
  "Inhibitory Neurons" = "#85C1E9",
  "Glia"               = "#82E0AA",
  "Barrier & Support"  = "#C39BD3"
)

# ---- Load data (disease-specific cells) ------------------------------------
all_data <- list()
for (d in DISEASES) {
  path <- file.path(GWAS_DIR, "intermediate", d, paste0(d, "_combined.csv"))
  df <- read.csv(path, row.names = 1, stringsAsFactors = FALSE)
  df <- df[!is.na(df$Disease_consistent) & df$Disease_consistent == d, ]
  df <- df[!is.na(df$brain_region_level3) & !df$brain_region_level3 %in% EXCLUDE_REGIONS, ]
  df$zscore <- (df$norm_score - mean(df$norm_score)) / sd(df$norm_score)
  grp <- df %>%
    group_by(cell_type, brain_region_level3) %>%
    summarise(median_z = median(zscore), n = n(), .groups = "drop") %>%
    filter(n >= MIN_CELLS) %>%
    mutate(disease = d, region = brain_region_level3)
  all_data[[d]] <- grp
}
df_all <- bind_rows(all_data)

# ---- Cell type order (no Others) -------------------------------------------
ct_keep <- df_all %>%
  group_by(cell_type) %>%
  summarise(nd = n_distinct(disease), .groups = "drop") %>%
  filter(nd >= 2) %>% pull(cell_type)

ct_meta <- df_all %>%
  filter(cell_type %in% ct_keep) %>%
  group_by(cell_type) %>%
  summarise(mean_z = mean(median_z), .groups = "drop") %>%
  mutate(
    group = ifelse(cell_type %in% names(CT_GROUP), CT_GROUP[cell_type], "Others"),
    group = factor(group, levels = c(GROUP_ORDER, "Others"))
  ) %>%
  filter(group != "Others") %>%
  arrange(group, desc(mean_z))

ct_order <- ct_meta$cell_type
n_rows   <- length(ct_order)

# ---- X positions: each disease block, only present regions, with gaps ------
pos_df <- do.call(rbind, lapply(seq_along(DISEASES), function(i) {
  d <- DISEASES[i]
  # get regions sorted by cell count descending
  region_counts <- all_data[[d]] %>%
    group_by(region) %>% summarise(n=sum(n), .groups="drop") %>%
    arrange(desc(n))
  present <- region_counts$region
  # use short names if available, else use full name
  present_labels <- ifelse(present %in% unname(REGION_SHORT),
                           present,
                           ifelse(names(REGION_SHORT)[match(present, unname(REGION_SHORT))] %in% names(REGION_SHORT),
                                  present, present))
  if (length(present) == 0) return(NULL)
  x_start <- Reduce("+", c(1, lapply(seq_len(i-1), function(j) {
    pj <- unique(all_data[[DISEASES[j]]]$region)
    length(pj) + GAP
  })))
  data.frame(disease=d, region=present,
             x_pos=x_start + seq(0, length(present)-1),
             stringsAsFactors=FALSE)
}))

disease_bounds <- do.call(rbind, lapply(DISEASES, function(d) {
  xs <- pos_df$x_pos[pos_df$disease == d]
  if (length(xs) == 0) return(NULL)
  data.frame(disease=d, xmin=min(xs)-0.5, xmax=max(xs)+0.5, xcenter=mean(xs))
}))

# ---- Plot data -------------------------------------------------------------
plot_df <- df_all %>%
  inner_join(pos_df, by = c("disease","region")) %>%
  filter(cell_type %in% ct_order) %>%
  mutate(y_pos = match(cell_type, rev(ct_order)))

rects <- plot_df %>%
  mutate(xmin=x_pos-0.44, xmax=x_pos+0.44,
         ymin=y_pos-0.44, ymax=y_pos+0.44,
         grp=paste(cell_type,disease,region,sep="|")) %>%
  rowwise() %>%
  do(data.frame(x=c(.$xmin,.$xmax,.$xmax,.$xmin),
                y=c(.$ymin,.$ymin,.$ymax,.$ymax),
                grp=.$grp, Score=.$median_z)) %>%
  ungroup()

bar_ymin <- n_rows + 0.65
bar_ymax <- n_rows + 1.15
x_bar_min <- min(pos_df$x_pos) - 1.5
x_bar_max <- min(pos_df$x_pos) - 1.0

grp_bounds <- ct_meta %>%
  mutate(y_pos = match(cell_type, rev(ct_order))) %>%
  group_by(group) %>%
  summarise(ymin=min(y_pos)-0.45, ymax=max(y_pos)+0.45, .groups="drop")

# ---- Plot ------------------------------------------------------------------
p <- ggplot(rects, aes(x=x, y=y, group=grp, fill=Score)) +
  geom_shape(radius=unit(0.12,"cm"), color=NA) +
  scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0,
                       name="Median\nscDRS z-score") +
  annotate("rect",
           xmin=disease_bounds$xmin, xmax=disease_bounds$xmax,
           ymin=bar_ymin, ymax=bar_ymax,
           fill=DISEASE_COLORS[disease_bounds$disease], color=NA) +
  annotate("text",
           x=disease_bounds$xcenter, y=(bar_ymin+bar_ymax)/2,
           label=disease_bounds$disease,
           size=3.5, fontface="bold", color="white") +
  annotate("rect",
           xmin=x_bar_min, xmax=x_bar_max,
           ymin=grp_bounds$ymin, ymax=grp_bounds$ymax,
           fill=GROUP_COLORS[as.character(grp_bounds$group)], color=NA) +
  scale_x_continuous(breaks=pos_df$x_pos, labels=pos_df$region, expand=c(0.01,0.01)) +
  scale_y_continuous(breaks=seq_len(n_rows), labels=rev(ct_order), expand=c(0.01,0.01)) +
  coord_fixed(clip="off") +
  theme_minimal(base_size=10, base_family="sans") +
  theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5,size=8),
        axis.text.y=element_text(size=9),
        axis.title=element_blank(),
        panel.grid=element_blank(),
        legend.position="right",
        plot.margin=margin(35,10,10,20))

w <- (max(pos_df$x_pos)+0.5)*0.32 + 3
h <- n_rows*0.38 + 2
ggsave(file.path(FIG_DIR,"fig4_summary_heatmap.pdf"), p, width=w, height=h)
ggsave(file.path(FIG_DIR,"fig4_summary_heatmap.png"), p, width=w, height=h, dpi=150)
ggsave(file.path(FIG_DIR,"fig4_summary_heatmap.svg"), p, width=w, height=h)
cat("Saved fig4_summary_heatmap.{pdf,png,svg}\n")
