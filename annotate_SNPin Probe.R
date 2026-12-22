#!/usr/bin/env Rscript
# Usage:
#   Rscript annotate_cis_mqtl.R mqtl.tsv.gz manifest.csv ref_prefix out_prefix
#
# mqtl     : cpg, snp (chr:pos:SNP|INDEL), allele1, allele2, beta_a1, freq_a1
# manifest : cpg, chr, pos, design (I|II), strand (+|-)
#            pos    = 1-based forward-strand position of the CpG cytosine
#            strand = genomic strand of the interrogated C (NOT the probe's
#                     mapping strand); only used for type I probes
# ref      : PLINK bed/bim/fam, same genome build as manifest (GoDMC is hg19),
#            A2 = reference allele
# Requires plink (1.9) on the PATH.


mqtl="16_clumped.rdata"
ref="LCT_HLA"
pop= "HM450.pop.tsv.gz"
frq="LCT_HLA.afreq.gz"
mean_sd="methylation_summary.RData"

suppressPackageStartupMessages(library(data.table))
library(readxl)
library(minfi)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
library(dplyr)
library(ggplot2)
library(broom)

ann <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
ilm <- data.table::data.table(probeID = rownames(ann),
                              design  = as.character(ann$Type),
                              strand  = as.character(ann$strand),
                              posilm  = as.numeric(ann$pos),
                              cpg_rs  = as.character(ann$CpG_rs),
                              sbe_rs  = as.character(ann$SBE_rs)
                              )
table(ilm$design, ilm$strand, useNA = "ifany")
#          +      -
#  I   67420  68056
#  II 176489 173547

head(ilm)
#      probeID design strand
#       <char> <char> <char>
#1: cg00050873      I      -
#2: cg00212031      I      -
#3: cg00213748      I      -
#4: cg00214611      I      -
#5: cg00455876      I      -
#6: cg01707559      I      +

args <- c(mqtl,    # mQTL file
          ilm,   # probe manifest
          ref,           # PLINK prefix, without .bed/.bim/.fam
          "results")

args <- c(mqtl,pop,ref, "results")
stopifnot(length(args) == 4)
ref <- args[3]; out <- args[4]
R2_MIN <- 0.8
CIS_BP <- 1e6

clean_chr <- function(x) sub("^chr", "", as.character(x))

akey <- function(chr, pos, a, b) {
  a <- toupper(a); b <- toupper(b)
  paste(chr, pos, pmin(a, b), pmax(a, b), sep = ":")
}

## 1. Load mQTLs and define cis pairs
load(mqtl)
clumped<-as.data.frame(clumped)
clumped<-clumped[clumped$cis==TRUE,]
clumped<-clumped[clumped$pval<1e-8,]
#[1] 248607     28

m<-setDT(clumped)
m[, `:=`(chr = clean_chr(snpchr), pos = as.integer(snppos))]
pop= "HM450.pop.tsv.gz"
pop <- fread(pop)
idx<-match(pop$probeID, ilm$probeID)
pop<-data.frame(pop,ilm[idx,])
#pop<-setDT(pop)
#pop[, `:=`(chr = clean_chr(snpchr), pos = as.integer(snppos))]

m <- merge(pop, m, by.x = "probeID",by.y="cpg",all=T)
length(m$probeID)
#[1] 551296
length(unique(m$probeID))
#[1] 485577

m<-setDT(m)
#m[, `:=`(snpchr = sub("^chr", "", snpchr), cpgchr = sub("^chr", "", cpgchr),
#         snppos = as.integer(snppos), cpgpos = as.integer(cpgpos))]
#m <- m[snpchr == cpgchr & abs(snppos - cpgpos) <= CIS_BP]
m[, key := akey(chr, pos, Allele1, Allele2)]

## 2. Reference variants with unique IDs
bim <- fread(paste0(ref, ".bim"), header = FALSE, colClasses = list(character = c(1, 5, 6)),
             col.names = c("chr", "id", "cm", "bp", "a1", "a2"))
bim$rs<-bim$id
frq<-fread(frq)
min(frq$ALT_FREQS) #[1] 0.00990099
max(frq$ALT_FREQS) #[1] 0.5
bim<-data.frame(bim,frq=frq$ALT_FREQS)
bim<-setDT(bim)
bim[, chr := clean_chr(chr)]
bim[, id := akey(chr, bp, a1, a2)]

bim[duplicated(id), id := paste0(id, ":dup", .I)]
grep(":dup",bim$id)
newbim <- paste0(out, ".bim")
fwrite(bim, newbim, sep = "\t", col.names = FALSE)

## 3. Intervals of reference bases that each variant changes
v <- bim[, .(id, chr, bp, ref = a2, alt = a1,rs,frq=frq)]
v[, `:=`(start = bp, end = bp)]
# deletions remove the bases after the anchor base
v[nchar(ref) > nchar(alt), `:=`(start = bp + nchar(alt), end = bp + nchar(ref) - 1L)]
# insertions: zero-width, between bp and bp + 1
v[nchar(alt) > nchar(ref), `:=`(start = bp, end = bp, ins = TRUE)]
v[is.na(ins), ins := FALSE]

## 4. Target sites per probe: CpG dinucleotide and single-base extension (SBE)
s <- unique(m[, .(probeID, chr = CpG_chrm, CpG_beg, design, strand)])
s[, `:=`(chr = clean_chr(chr), pos = as.integer(CpG_beg) + 1L)]
cg  <- s[, .(probeID, chr, site = "CpG", start = pos, end = pos + 1L)]
sbe <- s[design == "I"]
sbe[, p := fifelse(strand == "+", pos - 1L, pos + 2L)]
sites <- rbind(cg, sbe[, .(probeID, chr, site = "SBE", start = p, end = p)])
setkey(sites, chr, start, end)


#s[, `:=`(chr = clean_chr(chr), CpG_beg = as.integer(CpG_beg))]
#cg <- s[, .(probeID, chr, site = "CpG", start = CpG_beg, end = CpG_beg + 1L)]
# type II extends at the C itself, so it is already covered by the CpG interval.
# type I extends at the base 5' of the C on the interrogated strand.
#sbe <- s[design == "I"]
#sbe[, p := fifelse(strand == "+", CpG_beg - 1L, CpG_beg + 2L)]
#sites <- rbind(cg, sbe[, .(probeID, chr, site = "SBE", start = p, end = p)])
#setkey(sites, chr, start, end)

hits <- foverlaps(v, sites, by.x = c("chr", "start", "end"), nomatch = NULL)
# an insertion only disrupts a site if it falls inside it (between C and G)
hits <- hits[ins == FALSE | (site == "CpG" & i.start == start)]
hits <- unique(hits[, .(probeID, dis_id = id, site,rs,frq)])
hits$id<-paste0(hits$probeID,"_",hits$rs)
hits[hits$probeID%in%c("cg13923329"),]
ann[ann$Name%in%c("cg13923329"),]
hits[hits$probeID%in%c("cg18477943"),]

ann2<-data.frame(cpg=ann$Name, chr=ann$chr,pos=ann$pos,CpG_rs="")
ann2$CpG_rs<-ann$CpG_rs
ann2<-ann2[which(!is.na(ann2$CpG_rs)),]
ann2b<-data.frame(cpg=ann$Name, chr=ann$chr,pos=ann$pos,CpG_rs="")
ann2b$CpG_rs<-ann$SBE_rs
ann2b<-ann2b[which(!is.na(ann2b$CpG_rs)),]
ann2<-rbind(ann2,ann2b)
ann2$id<-paste0(ann2$cpg,"_",ann2$CpG_rs)
ann2[which(ann2$cpg%in%c("cg19726599")),]

idx<-match(hits$id,ann2$id)

test<-data.frame(probeID=hits$probeID,hits=hits$id,illm.match=ann2[idx,"id"])
pr<-test[which(is.na(test$illm.match)),]
head(pr)
#
ann3<-ann[which(ann$Name%in%pr$probeID),c("CpG_rs","SBE_rs")]
ann3[which(!is.na(ann3[,1])),]
ann3[which(!is.na(ann3[,2])),]

idx<-match(hits$probeID,ann2$cpg)
test2<-data.frame(probeID=hits$probeID,hits=hits$id,illm.match=ann2[idx,"id"])
pr<-test2[which(is.na(test2$illm.match)),]
head(pr)
ann3<-ann[which(ann$Name%in%pr$probeID),c("CpG_rs","SBE_rs")]
ann3[which(!is.na(ann3[,1])),]
ann3[which(!is.na(ann3[,2])),]

t1<-read_excel("../data/Sestimates.xlsx")
t1$Group<-gsub("pheno","phenoage",t1$Group)
cpgs<-t1$`DNAm site`

setDT(hits)

hits[, site := factor(site, levels = c("CpG", "SBE"))]
setorder(hits, probeID, site, -frq)

hits_u <- hits[, .(n_hits    = .N,
                   n_cpg     = sum(site == "CpG"),
                   n_sbe     = sum(site == "SBE"),
                   site      = site[1],
                   dis_id    = dis_id[1],
                   rs       = paste(rs, collapse = ";"),
                   frq    = paste(frq, collapse = ";")),
                  by = probeID]


m<-match(cpgs,hits_u$probeID)

t1b<-data.frame(t1,hits_u[m,])

t1b %>%
  group_by(Group, n_hits) %>%
  summarise(
    n = sum(!is.na(S)),
    mean_S = mean(S, na.rm = TRUE),
    .groups = "drop"
  )
# A tibble: 8 x 4
#  Group n_hits     n  mean_S
#  <chr>  <int> <int>   <dbl>
#1 ESS        1    53 -0.200 
#2 ESS        2     6 -0.208 
#3 ESS       NA   828 -0.140 
#4 h2         1    34 -0.189 
#5 h2         2     5  0.0266
#6 h2         3     1 -0.477 
#7 h2        NA  1764 -0.151 
#8 pheno     NA    74  0.0395

w1<-which(is.na(t1b$n_hits))
w2<-which(!is.na(t1b$n_hits))
t1b$snpinprobe<-0
t1b$snpinprobe[w2]<-1
table(t1b$Group,t1b$snpinprobe)

                                                                              
#           0    1
#  ESS    828   59
#  h2    1764   40
#  pheno   74    0

t1b %>%
  group_by(Group, snpinprobe) %>%
  summarise(
    n = sum(!is.na(S)),
    mean_S = mean(S, na.rm = TRUE),
    .groups = "drop"
  )

# Group snpinprobe     n  mean_S
#  <chr>      <dbl> <int>   <dbl>
#1 ESS            0   828 -0.140 
#2 ESS            1    59 -0.201 
#3 h2             0  1764 -0.151 
#4 h2             1    40 -0.169 
#5 pheno          0    74  0.0395

load(mean_sd)

m<-match(t1b$DNAm.site, meth_summary$cpg)
t1b<-data.frame(t1b,meth_summary[m,])

d <- t1b %>%
  filter(!is.na(S)) %>%
  mutate(probe_snp = case_when(
           is.na(site) ~ "No SNP in probe",
           n_hits > 0   ~ "SNP at CpG"),
         probe_snp = factor(probe_snp,
           levels = c("No SNP in probe", "SNP at CpG")))
d <- d %>%
  mutate(Group = factor(Group, levels = c("h2", "ESS", "phenoage")))

## 1. Is the signal driven by variants at the CpG / probe?
ns <- d %>% count(Group, probe_snp)

p<-ggplot(d, aes(probe_snp, S, fill = probe_snp)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(data = ns, aes(y = Inf, label = paste0("n = ", n)),
            vjust = 1.5, size = 3, inherit.aes = FALSE,
            x = ns$probe_snp) +
  facet_wrap(~ Group) +
  scale_fill_manual(values = c("grey80", "orange", "firebrick"), guide = "none") +
  labs(x = NULL, y = "Estimate of S") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave("SNPinProbe.pdf",plot=p, width = 6, height = 4,dpi=300)

res <- d %>%
  mutate(snp = ifelse(is.na(site), "none", "snp")) %>%
  group_by(Group) %>%
  filter(n_distinct(snp) == 2) %>%          # skips groups with no SNP sites (pheno)
  summarise(n_none = sum(snp == "none"), n_snp = sum(snp == "snp"),
            mean_none = mean(S[snp == "none"]), mean_snp = mean(S[snp == "snp"]),
            p = wilcox.test(S ~ snp)$p.value, .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))
res

#res
# A tibble: 2 x 7
#  Group n_none n_snp mean_none mean_snp     p p_adj
#  <fct>  <int> <int>     <dbl>    <dbl> <dbl> <dbl>
#1 h2      1764    40    -0.151   -0.169 0.747 0.747
#2 ESS      828    59    -0.140   -0.201 0.720 0.747

d %>% group_by(Group) %>%
  filter(n_distinct(probe_snp) > 1) %>%
  group_modify(~ tidy(lm(S ~ probe_snp + splines::ns(mean, 3) + sd, data = .x))) %>%
  filter(grepl("probe_snp", term))

#Group term                estimate std.error statistic p.value
#  <fct> <chr>                  <dbl>     <dbl>     <dbl>   <dbl>
#1 h2    probe_snpSNP at CpG  -0.0118    0.0751    -0.157   0.875
#2 ESS   probe_snpSNP at CpG  -0.0653    0.0691    -0.946   0.345

## 2. Does methylation level explain S?
d <- d %>%
  mutate(Group = factor(Group, levels = c("h2", "ESS", "phenoage")),
         meth_bin = cut(mean, breaks = c(0, 0.25, 0.75, 1),
                        labels = c("Low (0-0.25)", "Intermediate (0.25-0.75)",
                                   "High (0.75-1)"),
                        include.lowest = TRUE))

ns <- d %>% count(Group, meth_bin)

p <- ggplot(d, aes(meth_bin, S, fill = meth_bin)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.7) +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_text(data = ns, aes(x = meth_bin, y = Inf, label = paste0("n = ", n)),
            vjust = 1.5, size = 3, inherit.aes = FALSE) +
  facet_wrap(~ Group, nrow = 1) +
  scale_fill_manual(values = c("grey80", "orange", "firebrick"), guide = "none") +
  labs(x = "Mean methylation (beta)", y = "Estimate of S") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave("methlevelvsS_violin.pdf", plot = p, width = 9, height = 4)


d %>% group_by(Group) %>%
  summarise(n = n(),
            r2_bins = summary(lm(S ~ meth_bin))$adj.r.squared,
            p = anova(lm(S ~ meth_bin))$`Pr(>F)`[1])

d %>% group_by(Group) %>%
  summarise(n = n(),
            r2_linear = summary(lm(S ~ mean))$adj.r.squared,
            r2_quad   = summary(lm(S ~ poly(mean, 2)))$adj.r.squared,
            r2_bins   = summary(lm(S ~ meth_bin))$adj.r.squared,
            p_quad    = anova(lm(S ~ 1), lm(S ~ poly(mean, 2)))$`Pr(>F)`[2])
