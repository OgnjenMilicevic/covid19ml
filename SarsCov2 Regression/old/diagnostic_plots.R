################################################################################
#  Publication-quality diagnostic plots for the initial OLS regression
#  Replaces Figures 1 & 2 in the paper
#
#  Uses the SAIC formula (7 predictors) on all 118 countries.
#  Labels determined purely by thresholds:
#    - |standardised residual| > 2
#    - Cook's D > 0.5
#
#  Requirements: ggplot2, ggrepel
################################################################################

library(ggplot2)
library(ggrepel)

# ── Colours ──────────────────────────────────────────────────────────────────
COL_POINT  <- "#3B6E8F"
COL_SMOOTH <- "#C0392B"
COL_FILL   <- "#C0392B"
COL_COOK   <- "#8B8682"
COL_POS    <- "#B22222"
COL_NEG    <- "#1A5276"

# ── Theme ────────────────────────────────────────────────────────────────────
theme_diag <- function(base_size = 13) {
  theme_bw(base_size = base_size) %+replace%
    theme(
      panel.grid.minor   = element_blank(),
      panel.grid.major   = element_line(colour = "grey92", linewidth = 0.3),
      panel.border       = element_blank(),
      axis.line          = element_line(colour = "grey60", linewidth = 0.5),
      axis.title         = element_text(size = base_size),
      axis.text          = element_text(size = base_size - 1, colour = "grey35"),
      plot.title         = element_text(size = base_size + 2, face = "bold",
                                        hjust = 0.5, margin = margin(b = 10)),
      plot.margin        = margin(12, 16, 12, 12)
    )
}

# ══════════════════════════════════════════════════════════════════════════════
#  1.  Data & model
# ══════════════════════════════════════════════════════════════════════════════

df <- read.csv("final_df.csv", row.names = 1)
df[["dPol2017"]] <- df[["pollution.2.5..2017."]] - df[["pollution.2.5.2013.2017.avg"]]
df <- df[, which(!colnames(df) %in% c("pollution.2.5.2013.2017.avg",
                                        "pollution.2.5..2017.",
                                        "Share.of.adults.who.are.obese......OWID."))]
cs <- colSums(is.na(df))
df <- df[, cs < 100]
df_model <- df[, 6:ncol(df)]
for (col in colnames(df_model)) {
  mdn <- median(df_model[[col]], na.rm = TRUE)
  df_model[is.na(df_model[[col]]), col] <- mdn
}

lmodel <- lm(R0 ~ so2 + Weight + NMVOC_pc + o3 + PPP.per.capita +
               fast_glucF + obesity_prev, data = df_model)

cat("R² =", round(summary(lmodel)$r.squared, 3), "\n")

# ══════════════════════════════════════════════════════════════════════════════
#  2.  Diagnostics
# ══════════════════════════════════════════════════════════════════════════════

diag_df <- data.frame(
  country   = rownames(df_model),
  fitted    = fitted(lmodel),
  residuals = residuals(lmodel),
  std_resid = rstandard(lmodel),
  leverage  = hatvalues(lmodel),
  cooks_d   = cooks.distance(lmodel),
  stringsAsFactors = FALSE
)

# ── Threshold-based labels ───────────────────────────────────────────────────
RESID_THRESH <- 2
COOK_THRESH  <- 0.5

diag_df$resid_sign <- ifelse(diag_df$std_resid >= 0, "pos", "neg")

diag_df$label <- ifelse(
  abs(diag_df$std_resid) > RESID_THRESH | diag_df$cooks_d > COOK_THRESH,
  diag_df$country, NA_character_
)

cat("\nLabeled countries (|std_resid| >", RESID_THRESH, "or Cook's D >", COOK_THRESH, "):\n")
labeled <- diag_df[!is.na(diag_df$label), c("country","std_resid","leverage","cooks_d")]
print(labeled[order(-abs(labeled$std_resid)), ], row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
#  3.  FIGURE 1: Residuals vs Fitted
# ══════════════════════════════════════════════════════════════════════════════

fig1 <- ggplot(diag_df, aes(x = fitted, y = residuals)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.6) +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE, span = 0.85,
              colour = COL_SMOOTH, fill = COL_FILL, linewidth = 1.2, alpha = 0.12) +
  geom_point(colour = COL_POINT, size = 2.2, alpha = 0.55, shape = 16) +
  geom_label_repel(
    aes(label = label, colour = resid_sign),
    size = 3.8, fontface = "bold", fill = "white",
    label.padding = unit(0.25, "lines"), label.size = 0.4,
    box.padding = unit(0.7, "lines"), point.padding = unit(0.4, "lines"),
    segment.colour = "grey55", segment.size = 0.4,
    min.segment.length = 0, max.overlaps = 20, na.rm = TRUE,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = c("pos" = COL_POS, "neg" = COL_NEG)) +
  labs(title = "Residuals vs Fitted Values",
       x = expression(paste("Fitted  ", R[0])),
       y = "Residuals") +
  theme_diag()

# ══════════════════════════════════════════════════════════════════════════════
#  4.  FIGURE 2: Standardised Residuals vs Leverage
# ══════════════════════════════════════════════════════════════════════════════

p_coef  <- length(coef(lmodel))
ylim_max <- max(abs(diag_df$std_resid)) * 1.2

lev_seq <- seq(0.001, max(diag_df$leverage) * 1.35, length.out = 300)
cook_contours <- do.call(rbind, lapply(c(0.5, 1.0), function(D) {
  sr <- sqrt(D * p_coef * (1 - lev_seq)^2 / lev_seq)
  data.frame(leverage = rep(lev_seq, 2),
             std_resid = c(sr, -sr),
             D_label = paste0("Cook's D = ", D),
             stringsAsFactors = FALSE)
}))
cook_contours <- cook_contours[abs(cook_contours$std_resid) < ylim_max * 1.3, ]

fig2 <- ggplot(diag_df, aes(x = leverage, y = std_resid)) +
  geom_line(data = cook_contours,
            aes(x = leverage, y = std_resid,
                group = interaction(D_label, std_resid > 0)),
            colour = COL_COOK, linetype = "dashed", linewidth = 0.55, alpha = 0.55) +
  geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_point(aes(size = cooks_d), colour = COL_POINT, alpha = 0.55, shape = 16) +
  scale_size_continuous(range = c(1.5, 6), guide = "none") +
  geom_label_repel(
    aes(label = label, colour = resid_sign),
    size = 3.8, fontface = "bold", fill = "white",
    label.padding = unit(0.25, "lines"), label.size = 0.4,
    box.padding = unit(0.7, "lines"), point.padding = unit(0.4, "lines"),
    segment.colour = "grey55", segment.size = 0.4,
    min.segment.length = 0, max.overlaps = 20, na.rm = TRUE,
    show.legend = FALSE
  ) +
  scale_colour_manual(values = c("pos" = COL_POS, "neg" = COL_NEG)) +
  annotate("text",
           x = max(diag_df$leverage) * 0.78,
           y = sqrt(0.5 * p_coef * (1 - max(diag_df$leverage) * 0.78)^2 /
                      (max(diag_df$leverage) * 0.78)) + 0.12,
           label = "Cook's D = 0.5", colour = COL_COOK,
           size = 3, fontface = "italic") +
  annotate("text",
           x = max(diag_df$leverage) * 0.78,
           y = sqrt(1.0 * p_coef * (1 - max(diag_df$leverage) * 0.78)^2 /
                      (max(diag_df$leverage) * 0.78)) - 0.12,
           label = "Cook's D = 1.0", colour = COL_COOK,
           size = 3, fontface = "italic") +
  labs(title = "Residuals vs Leverage",
       x = "Leverage",
       y = "Standardised Residuals") +
  coord_cartesian(xlim = c(-0.01, max(diag_df$leverage) * 1.15),
                  ylim = c(-ylim_max, ylim_max)) +
  theme_diag()

# ══════════════════════════════════════════════════════════════════════════════
#  5.  Save
# ══════════════════════════════════════════════════════════════════════════════

ggsave("Figure1_Residuals_vs_Fitted.pdf", fig1,
       width = 7.5, height = 5.5, device = cairo_pdf)
ggsave("Figure1_Residuals_vs_Fitted.png", fig1,
       width = 7.5, height = 5.5, dpi = 300)

ggsave("Figure2_Residuals_vs_Leverage.pdf", fig2,
       width = 7.5, height = 5.5, device = cairo_pdf)
ggsave("Figure2_Residuals_vs_Leverage.png", fig2,
       width = 7.5, height = 5.5, dpi = 300)

cat("All figures saved.\n")
