#MR Analysis (Aafke Boomsma University of South Australia, 1 April 2024)
library(TwoSampleMR)
library(useful)
library("writexl")
library("readxl")
library(ggplotify)
library(patchwork)

# Clear workspace
rm(list = ls())

###############################################################################################
###--1. Read Exposure Data--###
###############################################################################################

##-Female-##
#Oestradiol
#F_Oest_Data <- read.table("Exp_F_Oest.txt",sep="\t", header = TRUE)
#F_OestExpData <- format_data(F_Oest_Data, type="exposure")
#F_OestExpData <- clump_data(F_OestExpData)

#Bioavailable Testosterone
F_BTExpData <- read_xlsx("F_BTExpData.xlsx")

#Total Testosterone
F_TTExpData <- read_xlsx("F_TTExpData.xlsx")

#SHBG
F_SHBGExpData <- read_xlsx("F_SHBGExpData.xlsx")

FExpData <- rbind(F_BTExpData, F_TTExpData, F_SHBGExpData)
table(FExpData$exposure)


##—Male-##
#Oestradiol
M_OestExpData <- read_xlsx("M_OestExpData.xlsx")

#Bioavailable Testosterone
M_BTExpData <- read_xlsx("M_BTExpData.xlsx")

#Total Testosterone
M_TTExpData <- read_xlsx("M_TTExpData.xlsx")

#SHBG
M_SHBGExpData <- read_xlsx("M_SHBGExpData.xlsx")

MExpData <- rbind(M_OestExpData, M_BTExpData, M_TTExpData, M_SHBGExpData)
table(MExpData$exposure)


##—Combined-##
#Oestradiol
#C_Oest_Data <- read.table("EXP_C_Oest_All.txt",sep="\t", header = TRUE)
#C_OestExpData <- format_data(C_Oest_Data, type="exposure")
#C_OestExpData <- clump_data(C_OestExpData)

#Bioavailable Testosterone
C_BTExpData <- read_xlsx("C_BTExpData.xlsx")

#Total Testosterone
C_TTExpData <- read_xlsx("C_TTExpData.xlsx")

#SHBG
C_SHBGExpData <- read_xlsx("C_SHBGExpData.xlsx")

CExpData <- read_xlsx("C_ExpData.xlsx")

CExpData <- rbind(C_BTExpData, C_TTExpData, C_SHBGExpData)
table(CExpData$exposure)


###############################################################################################
##—2. Read Outcome Data--##
#################################################################################################

#Female
f_outcome_data <- read_outcome_data(
  snps = FExpData$SNP,
  filename = "OUTC_female_ALS_sumstats_Byrne_2022_SAIGE_LOCO.gz",
  sep = " ",
  snp_col = "rsid",
  beta_col = "Effect",
  se_col = "StdErr",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "Freq1",
  pval_col = "P-value",
  units_col = "units",
  gene_col = "gene",
  samplesize_col = "Neff"
)
write_xlsx(f_outcome_data, "f_outcome_data")

#Male
m_outcome_data <- read_outcome_data(
  snps = MExpData$SNP,
  filename = "OUTC_male_ALS_sumstats_Byrne_2022_SAIGE_LOCO.gz",
  sep = " ",
  snp_col = "rsid",
  beta_col = "Effect",
  se_col = "StdErr",
  effect_allele_col = "A1",
  other_allele_col = "A2",
  eaf_col = "Freq1",
  pval_col = "P-value",
  units_col = "units",
  gene_col = "gene",
  samplesize_col = "Neff"
)

#Combined, copy from the previous, wrong column headers
c_outcome_data <- data.table::fread("GCST90027164_buildGRCh37.tsv.gz", header=TRUE, sep="\t")
c_outcome_data <- format_data(
  as.data.frame(c_outcome_data),
  type="outcome",
  snps=CExpData$SNP,
  snp_col="rsid",
  beta_col="beta",
  se_col="standard_error",
  eaf_col="effect_allele_frequency",
  effect_allele_col="effect_allele",
  other_allele_col="other_allele",
  pval_col="p_value",
  samplesize_col="N-effective",
  chr_col="chromosome",
  pos_col="base_pair_location"
)


###############################################################################################
##—3. Harmonise Data--##
#################################################################################################

#Harmonise Female Data
#Biovailable Testosterone
f_dat_bt <- harmonise_data(
  exposure_dat = F_BTExpData, 
  outcome_dat = f_outcome_data
)
plot(f_dat_bt$eaf.exposure, f_dat_bt$eaf.outcome,
     main="Females",
     xlab="Bioavailable Testosterone", 
     ylab="Outcome - ALS")
#Total Testosterone
f_dat_tt <- harmonise_data(
  exposure_dat = F_TTExpData,
  outcome_dat = f_outcome_data
)
plot(f_dat_tt$eaf.exposure, f_dat_tt$eaf.outcome,
     main="Females",
     xlab="Total Testosterone", 
     ylab="Outcome - ALS")
#SHBG
f_dat_shbg <- harmonise_data(
  exposure_dat = F_SHBGExpData, 
  outcome_dat = f_outcome_data
)
plot(f_dat_shbg$eaf.exposure, f_dat_shbg$eaf.outcome,
     main="Females",
     xlab="SHBG", 
     ylab="Outcome - ALS")
#All
f_dat <- harmonise_data(
  exposure_dat = FExpData, 
  outcome_dat = f_outcome_data
)
plot(f_dat$eaf.exposure, f_dat$eaf.outcome,
     main="Females",
     xlab="Exposures", 
     ylab="Outcome - ALS")

#Harmonise Male Data
#Oestradiol
m_dat_oest <- harmonise_data(
  exposure_dat = M_OestExpData, 
  outcome_dat = m_outcome_data
)
plot(m_dat_oest$eaf.exposure, m_dat_oest$eaf.outcome,
     main="Males",
     xlab="Oestradiol", 
     ylab="Outcome - ALS")
#Biovailable Testosterone
m_dat_bt <- harmonise_data(
  exposure_dat = M_BTExpData, 
  outcome_dat = m_outcome_data
)
plot(m_dat_bt$eaf.exposure, m_dat_bt$eaf.outcome,
     main="Males",
     xlab="Bioavailable Testosterone", 
     ylab="Outcome - ALS")
#Total Testosterone
m_dat_tt <- harmonise_data(
  exposure_dat = M_TTExpData,
  outcome_dat = m_outcome_data
)
plot(m_dat_tt$eaf.exposure, m_dat_tt$eaf.outcome,
     main="Males",
     xlab="Total Testosterone", 
     ylab="Outcome - ALS")
#SHBG
m_dat_shbg <- harmonise_data(
  exposure_dat = M_SHBGExpData, 
  outcome_dat = m_outcome_data
)
plot(m_dat_shbg$eaf.exposure, m_dat_shbg$eaf.outcome,
     main="Males",
     xlab="SHBG", 
     ylab="Outcome - ALS")
#All
m_dat <- harmonise_data(
  exposure_dat = MExpData, 
  outcome_dat = m_outcome_data
)
plot(m_dat$eaf.exposure, m_dat$eaf.outcome,
     main="Males",
     xlab="Exposures", 
     ylab="Outcome - ALS")

#Harmonise Combined Data
#Biovailable Testosterone
c_dat_bt <- harmonise_data(
  exposure_dat = C_BTExpData, 
  outcome_dat = c_outcome_data
)
plot(c_dat_bt$eaf.exposure, c_dat_bt$eaf.outcome,
     main="Combined",
     xlab="Bioavailable Testosterone", 
     ylab="Outcome - ALS")
#Total Testosterone
c_dat_tt <- harmonise_data(
  exposure_dat = C_TTExpData,
  outcome_dat = c_outcome_data
)
plot(c_dat_tt$eaf.exposure, c_dat_tt$eaf.outcome,
     main="Combined",
     xlab="Total Testosterone", 
     ylab="Outcome - ALS")
#SHBG
c_dat_shbg <- harmonise_data(
  exposure_dat = C_SHBGExpData, 
  outcome_dat = c_outcome_data
)
plot(c_dat_shbg$eaf.exposure, c_dat_shbg$eaf.outcome,
     main="Combined",
     xlab="SHBG", 
     ylab="Outcome - ALS")
#All
c_dat <- harmonise_data(
  exposure_dat = CExpData, 
  outcome_dat = c_outcome_data
)
plot(c_dat$eaf.exposure, c_dat$eaf.outcome,
     main="Combined",
     xlab="Exposures", 
     ylab="Outcome - ALS")


###############################################################################################
##—4. Perform MR--##
#################################################################################################

#Female
f_res_bt <- mr(f_dat_bt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
f_res_bt
f_res_tt <- mr(f_dat_tt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
f_res_tt
f_res_shbg <- mr(f_dat_shbg, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
f_res_shbg
f_res <- mr(f_dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
f_res
#f_res3 <- mr_singlesnp(
#  f_dat,
#  parameters = default_parameters(),
#  single_method = "mr_wald_ratio",
#  all_method = c("mr_ivw", "mr_egger_regression")
#)
#f_res2

#Male
m_res_oest <- mr(m_dat_oest, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
m_res_oest
write_xlsx(m_res_oest,"m_res_oest.xlsx")
m_res_bt <- mr(m_dat_bt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
m_res_bt
write_xlsx(m_res_bt,"m_res_bt.xlsx")
m_res_tt <- mr(m_dat_tt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
m_res_tt
write_xlsx(m_res_tt,"m_res_tt.xlsx")
m_res_shbg <- mr(m_dat_shbg, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
m_res_shbg
write_xlsx(m_res_shbg,"m_res_shbg.xlsx")
m_res <- mr(m_dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
m_res
write_xlsx(m_res,"m_res.xlsx")
#m_res3 <- mr_singlesnp(
#  m_dat,
#  parameters = default_parameters(),
#  single_method = "mr_wald_ratio",
#  all_method = c("mr_ivw", "mr_egger_regression")
#)
#m_res2

#Combined
c_res_bt <- mr(c_dat_bt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
c_res_bt
c_res_tt <- mr(c_dat_tt, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
c_res_tt
c_res_shbg <- mr(c_dat_shbg, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
c_res_shbg
c_res <- mr(c_dat, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
c_res
#m_res3 <- mr_singlesnp(
#  m_dat,
#  parameters = default_parameters(),
#  single_method = "mr_wald_ratio",
#  all_method = c("mr_ivw", "mr_egger_regression")
#)
#m_res2


###############################################################################################
##—5. Sort Results--##
#################################################################################################

#Sort results Female
f_res$exposure <- factor(f_res$exposure, levels = c("Oestradiol", "Bioavailable testosterone", "Total testosterone", "SHBG"))
f_res$method <- factor(f_res$method, levels = c("Inverse variance weighted", "MR Egger", "Weighted median"))

f_res_sorted <- f_res[order(f_res$exposure, f_res$method), ]
f_res_sorted

#Sort results Male
m_res$exposure <- factor(m_res$exposure, levels = c("Oestradiol", "Bioavailable testosterone", "Total testosterone", "SHBG"))
m_res$method <- factor(m_res$method, levels = c("Inverse variance weighted", "MR Egger", "Weighted median"))

m_res_sorted <- m_res[order(m_res$exposure, m_res$method), ]
m_res_sorted

#Sort results Combined
c_res$exposure <- factor(c_res$exposure, levels = c("Oestradiol", "Bioavailable testosterone", "Total testosterone", "SHBG"))
c_res$method <- factor(c_res$method, levels = c("Inverse variance weighted", "MR Egger", "Weighted median"))

c_res_sorted <- c_res[order(c_res$exposure, c_res$method), ]
c_res_sorted


###############################################################################################
##—6. Sensitivity analyses--##
#################################################################################################

#Heterogeneity statistics
f_ha <- mr_heterogeneity(f_dat)
f_ha
m_ha <- mr_heterogeneity(m_dat)
m_ha
c_ha <- mr_heterogeneity(c_dat)
c_ha

#Horizontal pleiotropy
f_hp <- mr_pleiotropy_test(f_dat)
f_hp
m_hp <- mr_pleiotropy_test(m_dat)
m_hp
c_hp <- mr_pleiotropy_test(c_dat)
c_hp

#Single SNP analysis
f_res_single <- mr_singlesnp(f_dat)
f_res_single
m_res_single <- mr_singlesnp(m_dat)
m_res_single
c_res_single <- mr_singlesnp(c_dat)
c_res_single

#Leave-on-out analysis
f_res_loo <- mr_leaveoneout(f_dat)
f_res_loo
m_res_loo <- mr_leaveoneout(m_dat)
m_res_loo
c_res_loo <- mr_leaveoneout(c_dat)
c_res_loo


###############################################################################################
##—7. Plots--##
#################################################################################################

#a.Scatter plots
cols <- c("Inverse variance weighted" = "orange", "MR Egger" = "purple", "Weighted median" = "darkgreen")

#Females bioavailable testosterone
p1fbt <- mr_scatter_plot(f_res_bt, f_dat_bt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Females") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1fbt)

#Females total testosterone
p1ftt <- mr_scatter_plot(f_res_tt, f_dat_tt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Females") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1ftt)

#Females sex hormone binding globulin
p1fshbg <- mr_scatter_plot(f_res_shbg, f_dat_shbg)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Females") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1fshbg)

#Males oestradiol
p1moest <- mr_scatter_plot(m_res_oest, m_dat_oest)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Males") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1moest)

#Males bioavailable testosterone
p1mbt <- mr_scatter_plot(m_res_bt, m_dat_bt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Males") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1mbt)

#Males total testosterone
p1mtt <- mr_scatter_plot(m_res_tt, m_dat_tt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Males") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1mtt)

#Males sex hormone binding globulin
p1mshbg <- mr_scatter_plot(m_res_shbg, m_dat_shbg)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Males") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1mshbg)

#Combined bioavailable testosterone
p1cbt <- mr_scatter_plot(c_res_bt, c_dat_bt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Combined") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1cbt)

#Combined total testosterone
p1ctt <- mr_scatter_plot(c_res_tt, c_dat_tt)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Combined") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1ctt)

#Combined sex hormone binding globulin
p1cshbg <- mr_scatter_plot(c_res_shbg, c_dat_shbg)[[1]] +
  scale_colour_manual(values = cols) +
  theme_linedraw() +
  ggtitle("Combined") +
  theme(
    plot.title = element_text(hjust = 0.01, vjust = -7)
  ) +
  labs(y = "SNP effect on Amyotrophic Lateral Sclerosis") +
  theme(
    axis.text = element_text(size=10)
  ) +
  theme(
    legend.text = element_text(size = 10),
    legend.position = c(.9995,.995), 
    legend.justification = c("right", "top"), 
    legend.box.just = "right", 
    legend.margin = margin(2, 2, 2, 2),
    legend.title = element_blank(),
    legend.box.background = element_rect(colour = "black", fill = "transparent"),
    legend.background = element_rect(fill = "transparent")
  ) +
  guides(color = guide_legend(ncol = 1, byrow = TRUE)
  )
print(p1cshbg)


#b.Forest plot
#Females
f_res_single_bt <- mr_singlesnp(f_dat_bt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2fbt <- mr_forest_plot(f_res_single_bt)
p2fbt[[1]]
f_res_single_tt <- mr_singlesnp(f_dat_tt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2ftt <- mr_forest_plot(f_res_single_tt)
p2ftt[[1]]
f_res_single_shbg <- mr_singlesnp(f_dat_shbg, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2fshbg <- mr_forest_plot(f_res_single_shbg)
p2fshbg[[1]]
f_res_single <- mr_singlesnp(f_dat, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2f <- mr_forest_plot(f_res_single)
p2f[[1]]
#Males
m_res_single_oest <- mr_singlesnp(m_dat_oest, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2moest <- mr_forest_plot(m_res_single_oest)
p2moest[[1]]
m_res_single_bt <- mr_singlesnp(m_dat_bt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2mbt <- mr_forest_plot(m_res_single_bt)
p2mbt[[1]]
m_res_single_tt <- mr_singlesnp(m_dat_tt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2mtt <- mr_forest_plot(m_res_single_tt)
p2mtt[[1]]
m_res_single_shbg <- mr_singlesnp(m_dat_shbg, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2mshbg <- mr_forest_plot(m_res_single_shbg)
p2mshbg[[1]]
m_res_single <- mr_singlesnp(m_dat, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2m <- mr_forest_plot(m_res_single)
p2m[[1]]
#Combined
c_res_single_bt <- mr_singlesnp(c_dat_bt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2cbt <- mr_forest_plot(c_res_single_bt)
p2cbt[[1]]
c_res_single_tt <- mr_singlesnp(c_dat_tt, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2ctt <- mr_forest_plot(c_res_single_tt)
p2ctt[[1]]
c_res_single_shbg <- mr_singlesnp(c_dat_shbg, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2cshbg <- mr_forest_plot(c_res_single_shbg)
p2cshbg[[1]]
c_res_single <- mr_singlesnp(c_dat, all_method = c("mr_ivw", "mr_egger_regression", "mr_weighted_median"))
p2c <- mr_forest_plot(c_res_single)
p2c[[1]]

#c.Leave-one-out plot
#Females
f_res_loo_bt <- mr_leaveoneout(f_dat_bt)
p3fbt <- mr_leaveoneout_plot(f_res_loo_bt)
p3fbt[[1]]
f_res_loo_tt <- mr_leaveoneout(f_dat_tt)
p3ftt <- mr_leaveoneout_plot(f_res_loo_tt)
p3ftt[[1]]
f_res_loo_shbg <- mr_leaveoneout(f_dat_shbg)
p3fshbg <- mr_leaveoneout_plot(f_res_loo_shbg)
p3fshbg[[1]]
f_res_loo <- mr_leaveoneout(f_dat)
p3f <- mr_leaveoneout_plot(f_res_loo)
p3f[[1]]
#Males
m_res_loo_oest <- mr_leaveoneout(m_dat_oest)
p3moest <- mr_leaveoneout_plot(m_res_loo_oest)
p3moest[[1]]
m_res_loo_bt <- mr_leaveoneout(m_dat_bt)
p3mbt <- mr_leaveoneout_plot(m_res_loo_bt)
p3mbt[[1]]
m_res_loo_tt <- mr_leaveoneout(m_dat_tt)
p3mtt <- mr_leaveoneout_plot(m_res_loo_tt)
p3mtt[[1]]
m_res_loo_shbg <- mr_leaveoneout(m_dat_shbg)
p3mshbg <- mr_leaveoneout_plot(m_res_loo_shbg)
p3mshbg[[1]]
m_res_loo <- mr_leaveoneout(m_dat)
p3m <- mr_leaveoneout_plot(m_res_loo)
p3m[[1]]
#Combined
c_res_loo_bt <- mr_leaveoneout(c_dat_bt)
p3cbt <- mr_leaveoneout_plot(c_res_loo_bt)
p3cbt[[1]]
c_res_loo_tt <- mr_leaveoneout(c_dat_tt)
p3ctt <- mr_leaveoneout_plot(c_res_loo_tt)
p3ctt[[1]]
c_res_loo_shbg <- mr_leaveoneout(c_dat_shbg)
p3cshbg <- mr_leaveoneout_plot(c_res_loo_shbg)
p3cshbg[[1]]
c_res_loo <- mr_leaveoneout(c_dat)
p3c <- mr_leaveoneout_plot(c_res_loo)
p3c[[1]]

#d.Funnel plot
#Females
f_res_single_bt <- mr_singlesnp(f_dat_bt)
p4fbt <- mr_funnel_plot(f_res_single_bt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4fbt)
f_res_single_tt <- mr_singlesnp(f_dat_tt)
p4ftt <- mr_funnel_plot(f_res_single_tt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4ftt)
f_res_single_shbg <- mr_singlesnp(f_dat_shbg)
p4fshbg <- mr_funnel_plot(f_res_single_shbg)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4fshbg)
f_res_single <- mr_singlesnp(f_dat)
p4f <- mr_funnel_plot(f_res_single)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4f)
#Males
m_res_single_oest <- mr_singlesnp(m_dat_oest)
p4moest <- mr_funnel_plot(m_res_single_oest)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4moest)
m_res_single_bt <- mr_singlesnp(m_dat_bt)
p4mbt <- mr_funnel_plot(m_res_single_bt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4mbt)
m_res_single_tt <- mr_singlesnp(m_dat_tt)
p4mtt <- mr_funnel_plot(m_res_single_tt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4mtt)
m_res_single_shbg <- mr_singlesnp(m_dat_shbg)
p4mshbg <- mr_funnel_plot(m_res_single_shbg)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4mshbg)
m_res_single <- mr_singlesnp(m_dat)
p4m <- mr_funnel_plot(m_res_single)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4m)
#Combined
c_res_single_bt <- mr_singlesnp(c_dat_bt)
p4cbt <- mr_funnel_plot(c_res_single_bt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4cbt)
c_res_single_tt <- mr_singlesnp(c_dat_tt)
p4ctt <- mr_funnel_plot(c_res_single_tt)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4ctt)
c_res_single_shbg <- mr_singlesnp(c_dat_shbg)
p4cshbg <- mr_funnel_plot(c_res_single_shbg)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4cshbg)
c_res_single <- mr_singlesnp(c_dat)
p4c <- mr_funnel_plot(c_res_single)[[1]] + scale_colour_manual(values = cols) + theme_linedraw()
print(p4c)


###############################################################################################
##—8. Reports and ratio's--##
#################################################################################################

#Reports
f_mr_report(f_dat)
m_mr_report(m_dat)
c_mr_report(c_dat)

#Generate odds ratios with 95% confidence intervals
f_odds_ratio <- generate_odds_ratios(f_res_sorted)
f_odds_ratio
m_odds_ratio <- generate_odds_ratios(m_res_sorted)
m_odds_ratio
c_odds_ratio <- generate_odds_ratios(c_res_sorted)
c_odds_ratio

#Subset on method
f_subset_on_method <- subset_on_method(f_res)
f_subset_on_method
m_subset_on_method <- subset_on_method(m_res)
m_subset_on_method
c_subset_on_method <- subset_on_method(c_res)
c_subset_on_method


#################################################################################################
##—9. Make 1-to-many forest plot--##
#################################################################################################

# 4 Exposures; Oestradiol, Bioavailable Testosterone, Total Testosterone, SHBG
# 2 Outcomes; ALS in Females and ALS in Males

#Females
forest_plot_1_to_many(
  f_res_sorted,
  b = "b",
  se = "se",
  exponentiate = TRUE,
  trans = "identity",
  ao_slc = FALSE,
  lo = 0.7,
  up = 1.7,
  col1_width = 2,
  by = "exposure",
  TraitM = "method",
  xlab = "OR for Females per sex hormone (95% Confidence Interval)",
  subheading_size = 16,
  col_text_size = 4
)

#Males
#One forest plot with all sex hormones
forest_plot_1_to_many(
  m_res_sorted,
  b = "b",
  se = "se",
  exponentiate = TRUE,
  trans = "identity",
  ao_slc = FALSE,
  lo = 0, # 0,
  up = 2.1, # 11,
  col1_width = 2,
  by = "exposure",
  TraitM = "method",
  xlab = "OR for Males per sex hormone (95% Confidence Interval)",
  subheading_size = 14,
  col_text_size = 4
) +
  scale_x_continuous("1", sec.axis = sec_axis(~ . * 5.5))

#Present Oestradiol seperately to use a different scale
m_res_no_oest <- m_res_sorted[-c(1:3),] #First remove Oestradiol from sorted results
fp1 <- forest_plot_1_to_many( #
  m_res_oest,
  b = "b",
  se = "se",
  exponentiate = TRUE,
  trans = "identity",
  ao_slc = FALSE,
  lo = 0,
  up = 11,
  col1_width = 2,
  by = "exposure",
  TraitM = "method",
  xlab = "",
  subheading_size = 14,
  col_text_size = 4
) +
  scale_x_continuous("1", sec.axis = sec_axis(~ . * 5.5))
fp1
fp2 <- forest_plot_1_to_many(
  m_res_no_oest,
  b = "b",
  se = "se",
  exponentiate = TRUE,
  trans = "identity",
  ao_slc = FALSE,
  lo = 0,
  up = 2.1,
  col1_width = 2,
  by = "exposure",
  TraitM = "method",
  xlab = "OR for Males per sex hormone (95% Confidence Interval)",
  subheading_size = 14,
  col_text_size = 4
) +
  scale_x_continuous("1", sec.axis = sec_axis(~ . * 5.5))
fp2
#Combine both forst plots into 1 (different height of bars, not used for paper)
fp_both <- wrap_elements(fp1) / wrap_elements(fp2)
fp_both

#Combined
forest_plot_1_to_many(
  c_res_sorted,
  b = "b",
  se = "se",
  exponentiate = TRUE,
  trans = "identity",
  ao_slc = FALSE,
  lo = 0.6,
  up = 1.8,
  col1_width = 2,
  by = "exposure",
  TraitM = "method",
  xlab = "OR per sex hormone (95% Confidence Interval)",
  subheading_size = 14,
  col_text_size = 4
)


#Check the OR
f_odds_ratio <- generate_odds_ratios(f_res_sorted)
f_odds_ratio
m_odds_ratio <- generate_odds_ratios(m_res_sorted)
m_odds_ratio
c_odds_ratio <- generate_odds_ratios(c_res_sorted)
c_odds_ratio

compare.list(f_odds_ratio$b, f_res_sorted$b)
compare.list(m_odds_ratio$b, m_res_sorted$b)
compare.list(c_odds_ratio$b, c_res_sorted$b)