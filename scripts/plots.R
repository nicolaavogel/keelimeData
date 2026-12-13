# kee.R (keelime/data/kee.R) redone for the vgan v4 rerun: same plots, same colours and sizes, but reading
# rerun_vgan4/tables/*.tsv (keelimeResults.xlsx with the keelime rows replaced) and the trees in rerun_vgan4/trees
# and keelime_dir/tree_dir. Tip names come from the sequence headers instead of an NCBI (rentrez) lookup.
# Dwarf birch (chloroplast) rows and trees come from run_other_tools.sh (extra/), if present in the run directory.
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(stringr); library(ape); library(ggtree); library(writexl)})
# Usage: Rscript plots.R RUN_DIR TREE_DIR   (TREE_DIR = db/trees, the family trees of the databases)
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: Rscript plots.R RUN_DIR TREE_DIR")
R <- normalizePath(a[1]); TREES <- normalizePath(a[2])
dir.create(file.path(R, "plots"), showWarnings = FALSE); setwd(file.path(R, "plots"))
rd <- function(n) {   # MissingSeq has unnamed extra columns in the data rows: read without header, pad the names
  d <- read.delim(file.path(R, "tables", paste0(n, ".tsv")), header = FALSE, check.names = FALSE, stringsAsFactors = FALSE,
                  fill = TRUE, col.names = paste0("V", 1:max(count.fields(file.path(R, "tables", paste0(n, ".tsv")), sep = "\t"))))
  h <- unlist(d[1, ]); h[is.na(h) | h == ""] <- paste0("extra", which(is.na(h) | h == ""))
  d <- d[-1, , drop = FALSE]; names(d) <- h; rownames(d) <- NULL; d
}
num <- function(x) suppressWarnings(as.numeric(x))
tool_colors <- c("keelime_reckless" = "#1b9e77", "keelime_normal" = "#33a02c", "keelime_strict" = "#00441b",
                 "endoCaller" = "#e41a1c", "SPAdes" = "#377eb8")

# new workbook, same sheets as keelimeResults.xlsx
sheets <- c("edDEndoLow", "MissingSeq", "edDNovoLow", "time_kee")
write_xlsx(setNames(lapply(sheets, rd), sheets), file.path(R, "keelimeResults_vgan4.xlsx"))

### Plot 1: divergence (edDEndoLow)
data <- rd("edDEndoLow"); names(data) <- trimws(names(data))
data <- data %>% mutate(Simulated.Age = trimws(Simulated.Age), Simulated.Substitutions = num(Simulated.Substitutions),
                        No.Correct.Bases = num(No.Correct.Bases),
                        Simulated_Label = paste(Simulated.Age, "(", Simulated.Substitutions, ")", sep = "")) %>%
  arrange(Simulated.Substitutions)
data$`Number of reads` <- factor(data$`Number of reads`, levels = c("500", "5000", "25000"))
data$Simulated_Label <- factor(data$Simulated_Label, levels = unique(data$Simulated_Label))
custom_labeller <- as_labeller(c("500" = "~1.3X coverage (500 simulated reads)",
                                 "5000" = "~13.2X coverage (5000 simulated reads)",
                                 "25000" = "~66,2X coverage (25000 simulated reads)"))
plot1 <- ggplot(data, aes(x = Simulated_Label, y = No.Correct.Bases, color = Comparison.Sequence.Tool)) +
  geom_point(size = 3) + geom_line(aes(group = Comparison.Sequence.Tool), linewidth = 1) +
  labs(x = "Simulated Age (Simulated Substitutions)", y = "Number of correct bases ", color = "Tool") +
  theme_bw(base_size = 15) + facet_wrap(~ `Number of reads`, labeller = custom_labeller) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_color_manual(values = tool_colors)
ggsave("diver.png", plot1, dpi = 600, width = 14, height = 6)

### Plot 2: downsampling (edDNovoLow)
data2 <- rd("edDNovoLow"); names(data2) <- trimws(names(data2))
data2$Simulated.Coverage <- str_replace_all(data2$Simulated.Coverage, ",", ".")
data2 <- data2 %>% mutate(Simulated.Number.of.reads = num(Simulated.Number.of.reads), No.Correct.Bases = num(No.Correct.Bases)) %>%
  arrange(desc(Simulated.Number.of.reads)) %>% mutate(Simulated.Coverage = factor(Simulated.Coverage, levels = unique(Simulated.Coverage)))
data2$Simulated.ancient.damage <- factor(trimws(data2$Simulated.ancient.damage), levels = c("No Damage", "High Damage"))
plot2 <- ggplot(data2, aes(x = Simulated.Coverage, y = No.Correct.Bases, color = Comparison.Sequence.Tool)) +
  geom_point(size = 3) + geom_line(aes(group = Comparison.Sequence.Tool), linewidth = 1) +
  labs(x = "Simulated Coverage", y = "Number of Correct Bases", color = "Tool") +
  facet_wrap(~ Simulated.ancient.damage) + theme_bw(base_size = 15) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_color_manual(values = tool_colors)
ggsave("downsample_kee.png", plot2, dpi = 600, width = 12, height = 6)

### Plot 3: runtime / memory (time_kee)
data3 <- rd("time_kee") %>% mutate(across(everything(), num))
data_long <- data3 %>% pivot_longer(cols = c("User time (min)", "Memory (GB)"), names_to = "Metric", values_to = "Value")
data_long$`No of reads` <- factor(data_long$`No of reads`, levels = rev(unique(data_long$`No of reads`)))
plot3 <- ggplot(data_long, aes(x = `No of reads`, y = Value, color = Metric)) +
  geom_point(size = 3) + geom_line(aes(group = Metric), linewidth = 1) +
  labs(title = "No of Reads vs User Time and Memory Usage", x = "Number of Reads", y = "Value", color = "Metric") +
  facet_wrap(~ Metric, scales = "free_y") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + scale_x_discrete(limits = rev(levels(data_long$`No of reads`)))
ggsave("time_kee.png", plot3, dpi = 600, width = 10, height = 5)

### Plot 4: missing sequence (MissingSeq)
data4 <- rd("MissingSeq")[, 1:6] %>% mutate(NoFrag = num(NoFrag), Correct.Bases = num(Correct.Bases)) %>%
  mutate(Coverage = factor(Coverage, levels = unique(Coverage[order(NoFrag)])),
         Organelle = factor(Organelle, levels = c("Mitochondrion", "Chloroplast")))
plot4 <- ggplot(data4, aes(x = Coverage, y = Correct.Bases, color = Tool)) +
  geom_point(size = 3) + geom_line(aes(group = Tool), linewidth = 1) +
  labs(x = "Simulated Coverage", y = "Number of Correct Bases", color = "Tool") +
  facet_wrap(~Organelle + Miss, scales = "free_y", nrow = 2, ncol = 2) + theme_bw(base_size = 14) +
  theme(strip.text = element_text(size = 13, color = "black"), strip.background = element_rect(fill = "lightgrey"),
        panel.spacing = unit(1, "lines")) + scale_color_manual(values = tool_colors)
ggsave("Missing_seq.all.png", plot4, width = 15, height = 10, dpi = 600)

### Empirical trees (2026 panel + new keelime consensus)
sci_name <- function(l) {   # "NC_003427.1_Ursus_arctos_mitochondrion,_complete_genome" -> "Ursus arctos"
  if (grepl("^Consensus$|^Kap", l)) return(l)
  if (l == "NC_050831.1") return("Morella (outgroup)")
  t <- strsplit(sub("^[A-Z]+_?[0-9]+\\.[0-9]+_", "", l), "_")[[1]]
  keep <- t[seq_len(min(length(t), 4))]
  stop <- which(grepl("^(mitochondri|isolate|voucher|complete|partial|strain|haplotype|clone|specimen|culture|bio-material|DNA)", keep))
  if (length(stop)) keep <- keep[seq_len(stop[1] - 1)]
  paste(keep, collapse = " ")
}
midpoint.root <- function(tree) { d <- cophenetic(tree); tips <- which(d == max(d), arr.ind = TRUE)[1, ]; root(tree, node = getMRCA(tree, tips)) }
emp_tree <- function(x, title, out, w, h, mid) {
  f <- file.path(R, "trees", paste0("RAxML_bestTree.", x)); if (!file.exists(f)) { message("missing ", f); return() }
  t <- read.tree(f); if (mid) t <- midpoint.root(t)
  t$tip.label <- unname(sapply(t$tip.label, sci_name))
  p <- ggtree(t) + geom_tiplab(aes(label = label, color = grepl("^Consensus$|^Kap_", label)), size = 4, hjust = 0.0005) +
    geom_tippoint() + geom_nodelab(geom = "label", size = 3) + geom_treescale(x = 0, y = -1, width = 0.03) +
    theme_tree2(base_size = 16) + scale_color_manual(values = c("FALSE" = "black", "TRUE" = "red")) + ggtitle(title) +
    theme(plot.margin = margin(0.1, 8, 0.1, 0.1, "cm"), legend.position = "none") + coord_cartesian(clip = "off")
  ggsave(out, p, width = w, height = h, dpi = 600)
}
for (m in list(c("strict", "s"), c("norm", "n"), c("reck", "r"))) {
  ttl <- paste0("Consensus call with ", c(strict = "strict", norm = "normal", reck = "reckless")[m[1]], " mode in keelime")
  emp_tree(paste0("empB", m[1]), ttl, paste0("empB", m[2], ".png"), 13, 8, FALSE)
  emp_tree(paste0("empA", m[1]), ttl, paste0("empA", m[2], ".png"), 15, 12, TRUE)
}

# Dwarf birch (chloroplast): Betulaceae panel + Morella outgroup (tree rooted on it by RAxML -o) + Kap Koebenhavn B1-B3
for (m in list(c("strict", "s"), c("normal", "n"), c("reckless", "r")))
  emp_tree(paste0("empK", m[1]), paste0("Consensus call with ", m[1], " mode in keelime"), paste0("empK", m[2], ".png"), 14, 16, FALSE)
emp_tree("empKendo", "Consensus call with endoCaller", "empKendo.png", 14, 16, FALSE)

### Supplementary family trees: full DB tree, species removed for the missing-sequence experiment in red
acc <- function(l) sub("([A-Z]{1,2}_?[0-9]+\\.[0-9]+).*", "\\1", l)
supp <- function(full, without, bold, out, mid) {
  fd <- file.path(TREES, paste0(full, ".new.dnd")); wd <- file.path(TREES, paste0(without, ".new.dnd"))
  if (!file.exists(fd) || !file.exists(wd)) { message("missing ", fd, " or ", wd); return() }
  Et <- read.tree(fd); Ewt <- read.tree(wd); if (mid) Et <- midpoint.root(Et)
  miss <- Et$tip.label[acc(Et$tip.label) %in% setdiff(acc(Et$tip.label), acc(Ewt$tip.label))]
  nm <- setNames(unname(sapply(Et$tip.label, sci_name)), Et$tip.label); Et$tip.label <- nm[Et$tip.label]
  p <- ggtree(Et) + geom_tiplab(aes(color = label %in% nm[miss], fontface = ifelse(label %in% bold, "bold", "plain")), size = 5, hjust = 0) +
    scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black")) + geom_treescale(x = 0, y = -1, width = 0.03) +
    theme_tree2(base_size = 16) + theme(legend.position = "none", plot.margin = margin(0.5, 7, 0.5, 0.5, "cm")) + coord_cartesian(clip = "off")
  ggsave(out, p, height = 8, width = 9, dpi = 600)
}
supp("Elephantidae_without", "ProboscideaWOmasto", c("Mammut americanum", "Elephas maximus"), "supp_tree_Elephantidae.png", FALSE)
supp("Ursidae", "Ursidae_without", c("Ursus arctos", "Ursus spelaeus"), "supp_tree_Ursidae.png", TRUE)
supp("Sciuridae", "Sciuridae_without", c("Marmota himalayana", "Marmota baibacina"), "supp_tree_Sciuridae.png", TRUE)
message("plots written to ", getwd())
