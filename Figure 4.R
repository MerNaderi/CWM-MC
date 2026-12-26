library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

data <- read_tsv("clinical_data.tsv")

dat <- data %>%
  dplyr::select(
    "Diagnosis Age", "Aneuploidy Score",
    "Buffa Hypoxia Score", "Fraction Genome Altered",
    "MSI MANTIS Score", "MSIsensor Score",
    "Mutation Count", "Tumor Break Load",
    "TMB (nonsynonymous)", "Winter Hypoxia Score"
  )

names(dat) <- c("x1","x2","x3","x4","x5","x6","x7","x8","x9","x10")

n <- nrow(dat)
G <- 3
p <- 10

# -------------------------------------------------------
# Shared colour palette — consistent across all plots
# -------------------------------------------------------
grp_colors <- c(
  "Tumor Free"  = "#1B7837",
  "With Tumor"  = "#762A83",
  "Unknown"     = "#E08214"
)

# -------------------------------------------------------
# Build analysis data frame — fix G assignment
# -------------------------------------------------------
var_order <- c("x1","x2","x3","x4","x5","x6","x7","x8","x9","x10")

X_df <- dat %>%
  dplyr::select(all_of(var_order)) %>%
  mutate(across(everything(), as.numeric)) %>%
  as.data.frame()

X_df$ID <- 1:n

# Fix: extract G as a vector, not a data frame
X_df$G <- factor(
  case_when(
    data$`Person Neoplasm Cancer Status` == "Tumor Free"  ~ "Tumor Free",
    data$`Person Neoplasm Cancer Status` == "With Tumor"  ~ "With Tumor",
    TRUE                                                   ~ "Unknown"
  ),
  levels = c("Tumor Free", "With Tumor", "Unknown")
)

# -------------------------------------------------------
# Sort individuals by missing pattern for heatmap
# -------------------------------------------------------
miss_pattern <- X_df %>%
  dplyr::select(starts_with("x")) %>%
  mutate(across(everything(), ~ ifelse(is.na(.), 1, 0))) %>%
  mutate(ID = 1:n)

X_long <- X_df %>%
  pivot_longer(
    cols      = starts_with("x"),
    names_to  = "Variable",
    values_to = "Value"
  ) %>%
  mutate(
    Missing  = ifelse(is.na(Value), "Missing", "Observed"),
    ID       = factor(ID, levels = miss_pattern$ID),
    Variable = factor(Variable, levels = var_order)
  )

# -------------------------------------------------------
# Panel 1: Heatmap of missing pattern
# -------------------------------------------------------
p1 <- ggplot(X_long, aes(x = Variable, y = ID, fill = Missing)) +
  geom_tile(color = NA) +
  scale_fill_manual(values = c("Observed" = "#2166AC",
                               "Missing"  = "#D73027")) +
  labs(
    title = "Missing data pattern",
    x     = "Covariate",
    y     = "Individual",
    fill  = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "top",
    plot.title      = element_text(face = "bold", hjust = 0.5),
    panel.border    = element_rect(color = "grey50", fill = NA, linewidth = 0.5)
  )

# -------------------------------------------------------
# Panel 2: Stacked bar by number of missing variables
# -------------------------------------------------------
X_df_group <- X_df %>%
  mutate(
    n_miss = rowSums(is.na(across(starts_with("x")))),
    Group  = factor(
      case_when(
        n_miss == 0 ~ "0 Missing",
        n_miss == 1 ~ "1 Missing",
        n_miss == 2 ~ "2 Missing",
        n_miss == 3 ~ "3 Missing",
        n_miss == 4 ~ "4 Missing",
        n_miss == 5 ~ "5 Missing",
        TRUE        ~ "6 Missing"
      ),
      levels = paste0(0:6, " Missing")
    )
  )

miss_count_comp <- X_df_group %>%
  group_by(Group, G) %>%
  summarise(Count = n(), .groups = "drop")

p2_totals <- miss_count_comp %>%
  group_by(Group) %>%
  summarise(
    Total = sum(Count),
    Pct   = sprintf("%.1f%%", Total / n_total * 100),
    .groups = "drop"
  )

p2 <- ggplot(miss_count_comp,
             aes(x = Group, y = Count, fill = G)) +
  geom_bar(stat = "identity", width = 0.6, color = "white") +
  
  # Count labels inside bars
  geom_text(
    aes(label = Count),
    position  = position_stack(vjust = 0.5),
    size      = 3.5,
    color     = "white",
    fontface  = "bold"
  ) +
  
  # Percentage labels above bars
  geom_text(
    data        = p2_totals,
    aes(x = Group, y = Total, label = Pct),
    inherit.aes = FALSE,
    vjust       = -0.3,
    size        = 3,
    fontface    = "bold",
    colour      = "grey20"
  ) +
  
  scale_fill_manual(
    values = grp_colors,
    name   = "Cancer status"
  ) +
  labs(
    title = "Missing counts per individual",
    x     = NULL,
    y     = "# Individuals"
  ) +
  ylim(0, max(p2_totals$Total) * 1.12) +   # headroom for percentage labels
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    legend.position = "top",
    legend.title    = element_blank()
  )


# -------------------------------------------------------
# Panel 3: Stacked bar by covariate
# -------------------------------------------------------
miss_by_comp <- X_df %>%
  pivot_longer(
    cols      = starts_with("x"),
    names_to  = "Variable",
    values_to = "Value"
  ) %>%
  filter(is.na(Value)) %>%
  group_by(Variable, G) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Variable = factor(Variable, levels = var_order))

n_total <- n

miss_totals <- X_df %>%
  pivot_longer(
    cols      = starts_with("x"),
    names_to  = "Variable",
    values_to = "Value"
  ) %>%
  group_by(Variable) %>%
  summarise(
    Total = sum(is.na(Value)),
    Pct   = sprintf("%.1f%%", Total / n_total * 100),
    .groups = "drop"
  ) %>%
  mutate(Variable = factor(Variable, levels = var_order))

p3 <- ggplot(miss_by_comp,
             aes(x = Variable, y = Count, fill = G)) +
  geom_bar(stat = "identity", width = 0.6, color = "white") +
  geom_text(
    aes(label = Count),
    position = position_stack(vjust = 0.5),
    size = 3.5, color = "white", fontface = "bold"
  ) +
  geom_text(
    data        = miss_totals,
    aes(x = Variable, y = Total, label = Pct),
    inherit.aes = FALSE,
    vjust = -0.3, size = 3, fontface = "bold", colour = "grey20"
  ) +
  scale_fill_manual(
    values = grp_colors,             # consistent colours
    name   = "Cancer status"
  ) +
  ylim(0, 300) +
  labs(x = "Covariate", y = "# Missing") +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none"
  )

# -------------------------------------------------------
# Combine
# -------------------------------------------------------
combined_plot <- p1 + (p2 / p3) +
  plot_layout(widths = c(1.5, 2)) +
  plot_annotation(
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 15)
    )
  )

print(combined_plot)

ggsave("missing_pattern_real.eps", combined_plot,
       width = 12, height = 8, dpi = 300)