# Which management practices go with the intercrops in the LER data? Maps, for each paper and
# LER value, the intercrop design (simultaneous / relay / sequential / tree-based) and the
# practices applied to the intercrop arm (fertiliser, tillage, variety, weeding, water, soil
# cover, agroforestry), and finds papers that report LER under more than one practice level.
# Counts are of unique papers.
#
# Input (read only): outputs/LER_all.csv; outputs/evidence_sufficiency/data/LER_evidence_structure.csv
#   (system groups; run evidence_sufficiency.R first); ERA master codes (practice lookup); ERA raw
#   extraction (Int.Out, intercrop design).
# Output: outputs/practices/{data,tables,figures}
# Run from the project root (era_ler/).
#
# Practice codes are ERA's T1-T13 codes for the intercrop (treatment) arm. Rows taken from the raw
# extraction (LER.Source == "reported_raw") carry the codes of a compiled row of the same paper and
# site, so for them the codes describe the paper/site, not the individual treatment; they are used
# at paper level only and left out of the within-paper contrasts.

suppressMessages({ library(data.table); library(ggplot2); library(jsonlite) })

pr_dir <- file.path("outputs", "practices")
for (d in c("data", "tables", "figures")) dir.create(file.path(pr_dir, d), recursive = TRUE, showWarnings = FALSE)
tab <- function(x, name) fwrite(x, file.path(pr_dir, "tables", paste0(name, ".csv")))
fig <- function(p, name, w, h) {
  ggsave(file.path(pr_dir, "figures", paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(pr_dir, "figures", paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
}
theme_es <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), legend.position = "bottom")

# ---- 0. Data -----------------------------------------------------------------------------
L <- fread(file.path("outputs", "LER_all.csv"), colClasses = list(character = c("M.Year", "Site.ID", "T.Descrip")))
L[, obs_id := .I]
es <- fread(file.path("outputs", "evidence_sufficiency", "data", "LER_evidence_structure.csv"),
            select = c("obs_id", "paper", "system_group"))
stopifnot(nrow(es) == nrow(L))
L <- merge(L, es, by = "obs_id", sort = TRUE)

bundle <- file.path("downloaded_data", "era_agronomy_bundle_2025-05-12")
prac_lu <- as.data.table(fromJSON(list.files(bundle, "^era_master_codes.*json$", full.names = TRUE))$prac)
if (!exists("agronomic_metadata")) agronomic_metadata <- fromJSON(list.files(bundle, "^agronomic_.*json$", full.names = TRUE))

# ---- 1. Practice lookup: ERA code -> practice and practice domain ---------------------------
# weeding codes share the ERA practice "Agronomy;Agroforestry", so their subpractice is used instead
prac_lu[, practice := fifelse(Practice == "Agronomy;Agroforestry", Subpractice, Practice)]
domain_lu <- data.table(
  practice = c("Inorganic Fertilizer", "Organic Fertilizer", "Fertilizer",
               "Conventional Tillage", "Reduced Tillage",
               "Improved Varieties", "Unimproved Variety",
               "Hand Weeding", "Chemical Weeding (Herbicides)", "Mechanical Weeding",
               "Supplemental Irrigation", "Deficit Irrigation", "Irrigation", "Water Harvesting",
               "Mulch", "Crop Residue", "Crop Residue Incorporation", "Green Manure",
               "Alleycropping", "Other Agroforestry", "Multistrata Agroforestry", "Agroforestry Pruning", "Parklands",
               "Crop Rotation", "Double Cropping", "pH Control", "Planting"),
  domain = c(rep("Fertiliser", 3), rep("Tillage", 2), rep("Variety", 2), rep("Weeding", 3),
             rep("Water", 4), rep("Soil cover / residues", 4), rep("Agroforestry", 5),
             rep("Rotation", 2), "Other", "Other"))
# "Fertilizer" in ERA is the no-fertiliser control code
domain_lu[practice == "Fertilizer", practice := "No fertiliser"]
prac_lu[practice == "Fertilizer", practice := "No fertiliser"]
# h55.1 (livestock "Unimproved Breed") is used on one maize intercrop (NN0250): read as an unimproved variety
prac_lu[Code == "h55.1", practice := "Unimproved Variety"]
# h2 ("Monoculture") on an intercrop row (HK0041) describes the system, not a management practice: dropped
drop_codes <- "h2"

# ---- 2. Practices on each LER row (intercropping codes themselves excluded) -----------------
tcols <- paste0("T", 1:13)
codes_long <- melt(L[, c("obs_id", "paper", "LER.Source", tcols), with = FALSE],
                   id.vars = c("obs_id", "paper", "LER.Source"), value.name = "code", na.rm = TRUE)[code != ""]
codes_long[, variable := NULL]
codes_long <- merge(codes_long, prac_lu[, .(code = Code, Practice, practice)], by = "code", all.x = TRUE)
unknown_codes <- codes_long[is.na(practice), unique(code)]
if (length(unknown_codes)) stop("practice codes missing from the ERA lookup: ", paste(unknown_codes, collapse = ", "))
codes_long <- codes_long[!Practice %in% c("Intercropping", "Intercropping or Rotation") & !code %in% drop_codes]
codes_long <- merge(codes_long, domain_lu, by = "practice", all.x = TRUE)
unknown_prac <- codes_long[is.na(domain), unique(practice)]
if (length(unknown_prac)) stop("practices without a domain in domain_lu: ", paste(unknown_prac, collapse = ", "))

# irrigated vs rainfed, from ERA's irrigation flag on the intercrop arm
L[, water_regime := fcase(Irrigation.T %in% c(TRUE, "TRUE"), "Irrigated", Irrigation.T %in% c(FALSE, "FALSE"), "Rainfed",
                          default = "Not recorded")]

# ---- 3. Intercrop design, from the raw extraction's intercrop table (paper level) -----------
int_out <- as.data.table(agronomic_metadata$Int.Out)[B.Code %in% L$paper]
int_out[, design := fcase(grepl("Relay", I.Practice), "Relay intercrop",
                          grepl("Sequential", I.Practice), "Sequential intercrop",
                          grepl("Alley|Agroforestry", I.Practice), "Tree-based (alley / agroforestry)",
                          grepl("Double Cropping", I.Practice), "Double cropping",
                          grepl("Intercrop", I.Practice), "Simultaneous intercrop",
                          default = "Other")]
design_paper <- int_out[, .(design = paste(sort(unique(design)), collapse = " + ")), by = .(paper = B.Code)]
L <- merge(L, design_paper, by = "paper", all.x = TRUE, sort = FALSE)
L[is.na(design), design := "Not recorded"]
setorder(L, obs_id)
design_tab <- unique(L[, .(paper, design, system_group)])[, .(papers = .N), by = design][order(-papers)]
tab(design_tab, "06_intercrop_design")

# ---- 4. Paper-level practice map ------------------------------------------------------------
n_papers <- uniqueN(L$paper)
paper_prac <- unique(codes_long[, .(paper, domain, practice)])
prac_tab <- paper_prac[, .(papers = uniqueN(paper)), by = .(domain, practice)][, pct := round(100 * papers / n_papers)]
dom_tab <- paper_prac[, .(papers = uniqueN(paper)), by = domain][, pct := round(100 * papers / n_papers)][order(-papers)]
setorder(prac_tab, domain, -papers)
tab(prac_tab, "06_papers_by_practice"); tab(dom_tab, "06_papers_by_domain")

water_tab <- unique(L[, .(paper, water_regime)])[, .(regimes = paste(sort(unique(water_regime)), collapse = " + ")), by = paper][
  , .(papers = .N), by = regimes][order(-papers)]
tab(water_tab, "06_water_regime")

# one row per paper: system group, design, water regime, and the practices in each domain
paper_map <- L[, .(Author = Author[1], Country = paste(sort(unique(na.omit(Country))), collapse = "; "),
                   system_groups = paste(sort(unique(as.character(system_group))), collapse = "; "),
                   design = design[1], water_regime = paste(sort(unique(water_regime)), collapse = " + ")), by = paper]
dom_wide <- dcast(paper_prac[, .(practices = paste(sort(unique(practice)), collapse = "; ")), by = .(paper, domain)],
                  paper ~ domain, value.var = "practices", fill = "")
paper_map <- merge(paper_map, dom_wide, by = "paper", all.x = TRUE)
fwrite(paper_map, file.path(pr_dir, "data", "practices_by_paper.csv"))

# practice x system group (papers)
sg_prac <- merge(paper_prac, unique(L[, .(paper, system_group)]), by = "paper", allow.cartesian = TRUE)[
  , .(papers = uniqueN(paper)), by = .(system_group, domain, practice)]
tab(sg_prac, "06_practice_by_system_group")

# ---- 5. Within-paper practice contrasts ------------------------------------------------------
# a paper reports LER under more than one practice level when its LER rows (from compiled or
# calculated data, where codes are row-specific) carry different practice sets; the practices that
# differ between those sets are the contrast (e.g. fertilised vs unfertilised intercrop)
row_sets <- codes_long[LER.Source != "reported_raw", .(set = paste(sort(unique(code)), collapse = "|")), by = .(paper, obs_id)]
row_sets <- merge(L[LER.Source != "reported_raw", .(paper, obs_id)], row_sets, by = c("paper", "obs_id"), all.x = TRUE)
row_sets[is.na(set), set := ""]
contrast_codes <- row_sets[, {
  sets <- unique(set)
  if (length(sets) < 2) NULL else {
    s <- strsplit(sets, "|", fixed = TRUE)
    .(code = setdiff(Reduce(union, s), Reduce(intersect, s)))
  }
}, by = paper]
contrast_codes <- merge(contrast_codes, prac_lu[, .(code = Code, practice)], by = "code")
contrast_codes <- merge(contrast_codes, domain_lu, by = "practice")
contrast_tab <- contrast_codes[, .(papers = uniqueN(paper)), by = domain][order(-papers)]
contrast_papers <- contrast_codes[, .(contrasted = paste(sort(unique(domain)), collapse = "; ")), by = paper]
n_contrast <- uniqueN(contrast_codes$paper)
tab(contrast_tab, "06_within_paper_contrasts")
fwrite(contrast_papers, file.path(pr_dir, "data", "within_paper_contrasts.csv"))

# ---- 6. Figures ------------------------------------------------------------------------------
dom_levels <- dom_tab$domain
dom_cols <- setNames(c("#2a6f97", "#61a5c2", "#a9d6e5", "#e07a5f", "#f2cc8f", "#81b29a", "#3d405b", "#9c6644", "#b5838d")[
  seq_along(dom_levels)], dom_levels)

pd <- copy(prac_tab)[, domain := factor(domain, levels = dom_levels)]
setorder(pd, domain, papers)
pd[, practice := factor(practice, levels = unique(practice))]
p_prac <- ggplot(pd, aes(papers, practice, fill = domain)) + geom_col(width = 0.7) +
  geom_text(aes(label = papers), hjust = -0.3, size = 3.2) +
  scale_fill_manual(values = dom_cols, name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  facet_grid(domain ~ ., scales = "free_y", space = "free_y") +
  labs(x = "Papers", y = NULL, title = "Practices applied with the intercrop",
       subtitle = paste0("Papers (of ", n_papers, ") where ERA codes the practice on the intercrop arm")) +
  theme_es + theme(legend.position = "none", strip.text.y = element_text(angle = 0, hjust = 0))
fig(p_prac, "06a_papers_by_practice", 9, 9)

sg_dom <- merge(paper_prac, unique(L[, .(paper, system_group)]), by = "paper", allow.cartesian = TRUE)[
  , .(papers = uniqueN(paper)), by = .(system_group, domain)]
grp_order <- unique(fread(file.path("outputs", "evidence_sufficiency", "tables", "02_system_groups.csv"))$system_group)
p_heat <- ggplot(sg_dom, aes(factor(domain, levels = dom_levels), factor(system_group, levels = rev(grp_order)), fill = papers)) +
  geom_tile(color = "white") +
  geom_text(aes(label = papers, color = papers > 0.6 * max(papers)), size = 3, show.legend = FALSE) +
  scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_fill_viridis_c(option = "mako", direction = -1, begin = 0.1, end = 0.85, name = "Papers") +
  labs(x = NULL, y = NULL, title = "System group x practice: papers") + theme_es +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank())
fig(p_heat, "06b_system_practice_papers", 9, 6)

# ---- 7. Derived dataset ----------------------------------------------------------------------
row_prac <- codes_long[, .(practices = paste(sort(unique(practice)), collapse = "; ")), by = obs_id]
derived_pr <- merge(L[, .(obs_id, paper, system_group, design, water_regime, LER.Source, T.Descrip, LER = MeanT)],
                    row_prac, by = "obs_id", all.x = TRUE)
derived_pr[, practice_codes_level := fifelse(LER.Source == "reported_raw", "paper/site", "LER row")]
fwrite(derived_pr, file.path(pr_dir, "data", "LER_practices.csv"))
stopifnot(nrow(derived_pr) == nrow(L))
