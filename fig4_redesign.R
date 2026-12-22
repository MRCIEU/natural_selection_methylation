library(readxl)
library(dplyr)
library(ggplot2)
library(patchwork)

# ---- settings you can change ------------------------------------------
infile    <- "../results/TableS2.xlsx"

infile    <- "TableS2.xlsx"
infile2    <- "TableS3.xlsx"
highlight <- c("BLOOD")   # tissues shown as point estimates
#cols      <- c(BLOOD = "#d55e00", BRAIN = "#0072b2", LIVER = "#009e73", ESC = "#cc79a7")
cols      <- c(BLOOD = "#d55e00", BRAIN = "#0072b2", LIVER = "#009e73", ESC = "#cc79a7")
qcut      <- 0.05
# -----------------------------------------------------------------------

d<-read_excel(infile)
which(is.na(d$seg_explanation))
#0
which(d$seg_explanation%in%c("NA"))
#[1] 2994
d[2994,]
d <- read_excel(infile) |>
  filter(!is.na(seg_explanation), seg_explanation != "NA")   # drops one degenerate row

#OR = 0 is not the same as "no association". No association is OR = 1. An OR of 0 is the extreme depletion end: the observed overlap is zero.
#It is only informative if you would have expected some overlap. With a query set of 213 CpGs, a state that covers about 1% of the universe gives an expected overlap of about 2 CpGs. In that case, observing 0 is weak evidence of depletion, and the pValueLog or qValue shows whether it is more than chance. For ZNF/Rpts, 121 of the 127 epigenomes have a = 0. That state covers very little of the genome, so a zero is largely a power problem.
#It can't be plotted on a log scale. log(0) is −∞. This is why those points disappeared from your original figure, and why I applied a +0.5 correction in the redesign.
#The opposite case is OR = Inf, which happens when b = 0 or c = 0, so the denominator is 0. That would need every query CpG to overlap the region set (c = 0) or a region set with no CpGs outside the query set (b = 0), which is unlikely in your data.

# Haldane-Anscombe correction so OR = 0 (no overlap) can be shown on a log axis
#d <- d |>
#  mutate(or_c = ((support + .5) * (d + .5)) / ((b + .5) * (c + .5)))

# order states by median OR across all epigenomes
#ord <- d |>
#  group_by(seg_explanation) |>
#  summarise(med = median(oddsRatio), .groups = "drop") |>
#  arrange(desc(med)) |>
#  pull(seg_explanation)
#d$state <- factor(d$seg_explanation, levels = ord)


hl <- d |>
  filter(tissue %in% highlight) |>
  group_by(seg_explanation, tissue) |>
  summarise(med = median(oddsRatio), lo = min(oddsRatio), hi = max(oddsRatio), .groups = "drop") |>
  mutate(tissue = factor(tissue, levels = highlight))

dodge <- position_dodge(width = .6)
 m<-max(d$oddsRatio)+1
p_main <- ggplot(d, aes(seg_explanation, oddsRatio)) +
labs(title="Positive Highly Heritable", tag="A") +
  geom_violin(fill = "grey80", colour = NA, scale = "width", width = .8) +
  geom_boxplot(width = .15, outlier.shape = NA, colour = "grey30", fill = NA) +
  geom_hline(yintercept = 1, linetype = "dotted") +
  geom_linerange(data = hl, aes(y = med, ymin = lo, ymax = hi, colour = tissue),
                 position = dodge, alpha = .6, linewidth = .4) +
  geom_point(data = hl, aes(y = med, colour = tissue),
             position = dodge, size = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  #scale_y_log10(breaks = c(.2, .3, .4, .5, 2, 3, 4, 5, 10)) +
  scale_y_continuous(trans = 'log10',breaks=c(.1,.2,.3,.4,.5,1,2,3,4,5,10,20),limits=c(0.1,round(m))) +  
  #labs(x = "Chromatin state (ordered by median OR)",
       labs(x = "Chromatin state",y = "Odds ratio (log scale)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5),
        legend.position = "bottom")


####
d2<-read_excel(infile2)
which(is.na(d2$seg_explanation))
#0
which(d2$seg_explanation%in%c("NA"))
#[1] 3168
d2[3168,]
d2 <- read_excel(infile) |>
  filter(!is.na(seg_explanation), seg_explanation != "NA")   # drops one degenerate row

hl2 <- d2 |>
  filter(tissue %in% highlight) |>
  group_by(seg_explanation, tissue) |>
  summarise(med = median(oddsRatio), lo = min(oddsRatio), hi = max(oddsRatio), .groups = "drop") |>
  mutate(tissue = factor(tissue, levels = highlight))

dodge <- position_dodge(width = .6)
 m<-max(d2$oddsRatio)+1
p_main2 <- ggplot(d2, aes(seg_explanation, oddsRatio)) +
labs(title="Negative Highly Heritable",tag ="B") +
  geom_violin(fill = "grey80", colour = NA, scale = "width", width = .8) +
  geom_boxplot(width = .15, outlier.shape = NA, colour = "grey30", fill = NA) +
  geom_hline(yintercept = 1, linetype = "dotted") +
  geom_linerange(data = hl, aes(y = med, ymin = lo, ymax = hi, colour = tissue),
                 position = dodge, alpha = .6, linewidth = .4) +
  geom_point(data = hl, aes(y = med, colour = tissue),
             position = dodge, size = 2) +
  scale_colour_manual(values = cols, name = NULL) +
  #scale_y_log10(breaks = c(.2, .3, .4, .5, 2, 3, 4, 5, 10)) +
  scale_y_continuous(trans = 'log10',breaks=c(.1,.2,.3,.4,.5,1,2,3,4,5,10,20),limits=c(0.1,round(m))) +  
  #labs(x = "Chromatin state (ordered by median OR)",
       labs(x = "Chromatin state",y = "Odds ratio (log scale)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5),
        legend.position = "bottom")

fig <- p_main / p_main2 + plot_layout(heights = c(8, 8))


#fig <- p_top / p_main + plot_layout(heights = c(1, 4.5))

ggsave("fig4_redesign.png", fig, width = 11, height = 8, dpi = 300)
