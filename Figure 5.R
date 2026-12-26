
library(survival)
library(survminer)
library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(ggbeeswarm)   # for beeswarm/quasirandom jitter

data = read_tsv("clinical_data.tsv")

# -------------------------------------------------------
# Prepare survival data
# -------------------------------------------------------
Y <- data %>%
  dplyr::select(time = `Overall Survival (Months)`) %>%
  mutate(
    delta = case_when(
      data$`Overall Survival Status` == "0:LIVING" ~ 0,
      TRUE ~ 1
    ),
    G = case_when(
      data$`Person Neoplasm Cancer Status` == "Tumor Free"  ~ "Tumor Free",
      data$`Person Neoplasm Cancer Status` == "With Tumor"  ~ "With Tumor",
      TRUE                                                   ~ "Unknown"
    ),
    G = factor(G, levels = c("Tumor Free", "With Tumor", "Unknown"))
  )

# -------------------------------------------------------
# Fit Kaplan-Meier
# -------------------------------------------------------
fit <- survfit(Surv(time, delta) ~ G, data = Y)

# -------------------------------------------------------
# Plot
# -------------------------------------------------------
km_plot <- ggsurvplot(
  fit,
  data             = Y,
  
  # Confidence intervals
  conf.int         = TRUE,
  conf.int.alpha   = 0.15,
  
  # Log-rank p-value
  pval             = F,
  pval.method      = F,          # prints "Log-rank" label
  pval.coord       = c(5, 0.05),    # adjust position if needed
  
  # Risk table
  risk.table       = TRUE,
  risk.table.col   = "strata",
  risk.table.y.text = FALSE,        # coloured bars instead of text
  tables.height    = 0.25,
  # Show absolute numbers AND percentages
  risk.table.type     = "abs_pct",
  xlim                = c(0, 180),
  break.time.by       = 20,
  
  # Aesthetics
  palette          = c("#1B7837", "#762A83", "#E08214"),
  linetype         = c("solid",    "dashed",   "dotdash"), # distinguish if printed B&W
  size             = 0.8,
  
  # Labels
  legend.title     = "Cancer status",
  legend.labs      = c("Tumor Free", "With Tumor", "Unknown"),
  xlab             = "Time (months)",
  ylab             = "Survival probability",
  title            = "KM survival curves by cancer status",
  
  # Censoring marks
  censor           = TRUE,
  censor.shape     = 19,
  censor.size      = 2,
  
  # Theme
  ggtheme          = theme_classic(base_size = 13) +
    theme(
      plot.title       = element_text(face = "bold", hjust = 0.5),
      legend.position.inside = c(0.85, 0.85),
      #legend.background = element_rect(fill = "white", colour = "grey80")
    )
)

# -------------------------------------------------------
# Extract ggplot object from km_plot
# -------------------------------------------------------
km_gg <- km_plot$plot +
  theme(
    legend.position  = "top",
    legend.key.size  = unit(1, "cm"),
    legend.text      = element_text(size = 8)
  )

km_table <- km_plot$table +
  theme(
    legend.position  = "none",
    plot.title     = element_text(size = 9, face = "bold"),
    #axis.text.y    = element_blank(),
    axis.ticks.y   = element_blank()
  )

# -------------------------------------------------------
# Prepare data
# -------------------------------------------------------
Y_plot <- Y %>%
  mutate(
    G_label = G,     # G is already "Tumor Free"/"With Tumor"/"Unknown"
    Status  = factor(
      ifelse(delta == 0, "Censored", "Event (death)"),
      levels = c("Event (death)", "Censored")
    )
  )

# Dot plot
p1 <- ggplot(Y_plot,
             aes(y = time, x = G_label, colour = Status, shape = Status)) +
  geom_quasirandom(
    orientation = "x",
    size        = 1.8,
    alpha       = 0.65,
    bandwidth   = 0.8
  ) +
  scale_y_discrete(
    limits = c("Tumor Free", "With Tumor", "Unknown")
  ) +
  scale_colour_manual(
    values = c("Event (death)" = "#D73027",
               "Censored"      = "#4393C3"),
    name   = NULL
  ) +
  scale_shape_manual(
    values = c("Event (death)" = 19,
               "Censored"      = 19),
    name   = NULL
  ) +
  scale_y_continuous(breaks = seq(0, 200, 20)) +
  labs(
    title = "Survival time distribution",
    y     = "Survival time (months)",
    x     = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    legend.position = "top",
    axis.text.x     = element_text(face   = "bold",
                                   colour = c("#1B7837","#762A83","#E08214"),
                                   size   = 11)
  )

# -------------------------------------------------------
# Faceted version — one panel per group
# -------------------------------------------------------
Y_plot2 <- data %>%
  transmute(
    time = as.numeric(`Overall Survival (Months)`),
    
    Status = factor(
      case_when(
        `Overall Survival Status` == "0:LIVING" ~ "Censored",
        TRUE                                    ~ "Death"
      ),
      levels = c("Death", "Censored")
    ),
    
    G_label = factor(
      case_when(
        `Person Neoplasm Cancer Status` == "Tumor Free"  ~ "Tumor Free",
        `Person Neoplasm Cancer Status` == "With Tumor"  ~ "With Tumor",
        TRUE                                             ~ "Unknown"
      ),
      levels = c("Tumor Free", "With Tumor", "Unknown")
    )
  ) %>%
  filter(!is.na(time))

p_violin_facet <- ggplot(Y_plot2,
                         aes(x = Status, y = sqrt(time), fill = Status)) +
  
  geom_violin(
    alpha     = 0.35,
    linewidth = 0.5,
    trim      = FALSE,
    scale     = "width"
  ) +
  
  geom_boxplot(
    width         = 0.15,
    linewidth     = 0.5,
    outlier.shape = NA,
    fill          = "white",
    alpha         = 0.8
  ) +
  
  geom_jitter(
    aes(colour = Status),
    width = 0.12,
    size  = 1.2,
    alpha = 0.5
  ) +
  
  stat_summary(
    fun      = median,
    geom     = "crossbar",
    width    = 0.15,
    linewidth = 0.6,
    colour   = "grey20"
  ) +
  
  facet_wrap(~ G_label, ncol = 3) +
  
  scale_fill_manual(
    values = c("Death" = "#D73027",
               "Censored"      = "#4393C3"),
    guide  = "none"
  ) +
  scale_colour_manual(
    values = c("Death" = "#D73027",
               "Censored"      = "#4393C3"),
    guide  = "none"
  )  +
  labs(
    title   = "By cancer vs censoring statuses",
    x       = NULL,
    y       = "Square-root survival time"
  ) +
  theme_classic(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5),
    strip.text      = element_text(face = "bold", size = 11),
    plot.caption    = element_text(hjust = 0, size = 10,
                                   colour = "grey40", face = "italic"),
    axis.text.x     = element_text(face = "bold", size = 11)
  )

# -------------------------------------------------------
# Print & save
# -------------------------------------------------------
print(km_plot)
print(p1) 
print(p_violin_facet)

left_col  <- km_gg / km_table +
  plot_layout(heights = c(3, 0.8))       # KM curve 3x taller than risk table

right_col <- p1 / p_violin_facet +
  plot_layout(heights = c(1, 1))       # equal heights

combined <- left_col | right_col +
  plot_layout(widths = c(1, 2)) +      # equal column widths
  plot_annotation(
    title = "Survival analysis by cancer status",
    theme = theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 15)
    )
  )

print(combined)

ggsave("combined_survival.pdf", combined,
       width = 12, height = 9, dpi = 300)


library(MASS)

index = which(Y_plot2$G_label == "Tumor Free" | Y_plot2$G_label == "With Tumor")

y = sqrt(Y_plot2$time[index])
hist(y, freq = T)
shapiro.test(log(Y_plot2$time[index]))
ks.test(log(Y_plot2$time[index]), "pnorm")


