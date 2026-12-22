library(readxl)
library(ggplot2)
library(patchwork)

r<-read_excel("../data/Sestimates.xlsx")
nrow(r)
#[1] 2765

length(unique(r$`DNAm site`))
#2558

cpgs<-unique(r$`DNAm site`)

incl<-read.table("~/scratch/Charlie/retain_from_zhou.txt")

length(incl$V1)
#[1] 435391

length(which(cpgs%in%incl$V1))
#[1] 2256

w<-which(cpgs%in%incl$V1==F)
excl<-cpgs[w]

m<-match(r$`DNAm site`,incl$V1)

df<-data.frame(r,incl=incl$V1[m])

table(df$Group,is.na(df$incl))
       
#        FALSE TRUE
#  ESS     731  156
#  h2     1646  158
#  pheno    71    3

#van Dongen:
#Several probe-level QC steps were performed to filter out probes with low performance. For all samples, ambiguously mapped probes were excluded, based on the definition of an #overlap of at least 47 bases per probe from Chen et al.63, and all probes containing a SNP, identified in the Dutch population58, within the CpG site (at the C or G position) #were excluded, irrespective of minor allele frequency.

#Van Baak:
#As did Grundberg et al., we discarded low-quality probes potentially affected by single nucleotide polymorphisms (SNPs) and, of the remaining 344,303 probes, focused our #analysis on the 10% (34,405) with the highest interindividual variance (hereafter referred to as the top 10%).

#S / SD(S)

df$Zscore<-df$S/df$SD


# ------------------------------------------------------------------
# 1. Data: REPLACE this block with your real data
#    Needs a data frame `df` with columns:
#      S   = numeric value per DNAm site
#      set = "Highly heritable", "ESS", or "PhenoAge"
# ------------------------------------------------------------------

df$Group <- factor(df$Group, levels = c("h2", "ESS", "pheno"))

# ------------------------------------------------------------------
# Averages: standard and inverse-variance weighted (w = 1/SD^2)
# ------------------------------------------------------------------
avg_lines <- function(d, var) {
  d <- d[!is.na(d[[var]]) & !is.na(d$SD) & d$SD > 0, ]
  w <- 1 / d$SD^2
  data.frame(
    type = factor(c("Mean", "Inverse-variance weighted mean"),
                  levels = c("Mean", "Inverse-variance weighted mean")),
    x    = c(mean(d[[var]]), sum(w * d[[var]]) / sum(w))
  )
}

# ------------------------------------------------------------------
# Styling
# ------------------------------------------------------------------
cols_single <- c("h2" = "#8A9FA7", "ESS" = "#A32621", "pheno" = "#EBD2BE")
cols_stack  <- c("h2" = "#8A9FA7", "ESS" = "#C93312", "pheno" = "#FFF1CC")
binw <- 0.20

base_theme <- theme_classic(base_size = 22) +
  theme(
    plot.title       = element_text(hjust = 0.5, size = 30),
    axis.title       = element_text(size = 24),
    axis.text        = element_text(size = 22, colour = "grey10"),
    axis.line        = element_line(linewidth = 0.9),
    axis.ticks       = element_line(linewidth = 0.9),
    plot.tag         = element_text(face = "bold", size = 32),
    legend.title     = element_blank(),
    legend.text      = element_text(size = 22),
    legend.key.width = unit(2.5, "cm")
  )

avg_scales <- list(
  scale_colour_manual(values = c("Mean" = "black",
                                 "Inverse-variance weighted mean" = "#1F5FBF")),
  scale_linetype_manual(values = c("Mean" = "dashed",
                                   "Inverse-variance weighted mean" = "solid"))
)

add_avgs <- function(d, var) {
  geom_vline(data = avg_lines(d, var),
             aes(xintercept = x, colour = type, linetype = type),
             linewidth = 1.2)
}

# ------------------------------------------------------------------
# Figure builder: var = "S" or "Zscore"
# ------------------------------------------------------------------
make_fig <- function(var, xlim, xbreaks, xlab) {

  single_hist <- function(set_name, title) {
    d <- subset(df, Group == set_name)
    ggplot(d, aes(.data[[var]])) +
      geom_histogram(binwidth = binw, boundary = 0, fill = cols_single[[set_name]]) +
      add_avgs(d, var) +
      avg_scales +
      scale_x_continuous(breaks = xbreaks) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
      coord_cartesian(xlim = xlim) +
      labs(title = title, x = xlab, y = "Density") +
      base_theme
  }

  pA <- single_hist("h2",    "Highly heritable DNAm sites")
  pB <- single_hist("ESS",   "ESS DNAm sites")
  pC <- single_hist("pheno", "PhenoAge DNAm sites")

  pD <- ggplot(df, aes(.data[[var]])) +
    geom_histogram(aes(fill = Group), binwidth = binw, boundary = 0,
                   position = "stack") +
    scale_fill_manual(values = cols_stack, guide = "none") +
    add_avgs(df, var) +                      # pooled across all groups
    avg_scales +
    scale_x_continuous(breaks = xbreaks) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    coord_cartesian(xlim = xlim) +
    labs(title = "All DNAm sets", x = xlab, y = "Density") +
    base_theme

  (pA | pB) / (pC | pD) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom")
}

# ------------------------------------------------------------------
# Build and save both figures
# ------------------------------------------------------------------
figS <- make_fig("S",      xlim = c(-2, 2), xbreaks = -2:2, xlab = "S")
figZ <- make_fig("Zscore", xlim = c(-6, 2), xbreaks = -6:2, xlab = "Zscore")

ggsave("Fig1_S.png", figS, width = 17, height = 9.5, dpi = 300, bg = "white")
ggsave("Fig1_Zscore.png", figZ, width = 17, height = 9.5, dpi = 300, bg = "white")

# Numbers for the text/caption
lapply(split(df, df$Group), avg_lines, var = "S")
avg_lines(df, "S")
