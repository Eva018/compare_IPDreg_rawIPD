#########Error in !agd_regression_qmc_known : invalid argument type#############################
###################################analysis 1###################################################
#########full regression: intercept + treatment effects + modification + prognostic factors#####
ag_dat <- readRDS("ag_dat.rds")

agd_part <- set_agd_arm(
  ag_dat,
  study = studyc,
  trt = trtc,
  r = multi(r0 = analysis_size - rowSums(cbind(ACR20,ACR50,ACR70),na.rm = TRUE),
            ACR20,ACR50,ACR70,inclusive = FALSE,type = "ordered"),
  trt_class = trtclass,
  trt_ref = "PBO + MTX")



reg_ipd1 <- tibble(
  trial_id    = "IPD-1",
  term = c(NA,"(intercept)","TOFA 5 mg + MTX","TOFA 5 mg + MTX:RFposi","RFposi"),
  arm_lvl      = c("PBO + MTX", NA,    "TOFA 5 mg + MTX", "TOFA 5 mg + MTX",NA),
  trt_class = c("PBO", NA, "JAK",  "JAK",NA),
  estimate  = c(NA,0.85, 0.68,  -1.33,0.23),
  std.error = c( NA,0.07, 0.06, 0.15,0.11),
  RFposi      = c(FALSE,   NA,    NA, TRUE,TRUE)
)
a<-readRDS("cov1.rds")
vcov_mat1 <- a
rownames(vcov_mat1) <- c("(intercept)","TOFA 5 mg + MTX","TOFA 5 mg + MTX:RFposi","RFposi")
colnames(vcov_mat1) <- rownames(vcov_mat1)

reg_ipd2 <- tibble(
  trial_id    = "IPD-2",
  term = c(NA,"(intercept)","ADA 40 mg + MTX","ADA 40 mg + MTX:RFposi","RFposi"),
  arm_lvl      = c("PBO + MTX", NA,    "ADA 40 mg + MTX", "ADA 40 mg + MTX",NA),
  trt_class = c("PBO", NA, "TNFa",  "TNFa",NA),
  estimate  = c(NA,1.34, 0.60,  -1.20,0.95),
  std.error = c( NA,.1, 0.05, 0.18,0.17),
  RFposi      = c(FALSE,   NA,    NA, TRUE,TRUE)
)

a<-readRDS("cov2.rds")
vcov_mat2 <-a
rownames(vcov_mat2) <- c("(intercept)","ADA 40 mg + MTX","ADA 40 mg + MTX:RFposi","RFposi")
colnames(vcov_mat2) <- rownames(vcov_mat2)

cov <- list(vcov_mat1,vcov_mat2)
names(cov) <- c("IPD-1","IPD-2")
data <- rbind(reg_ipd1,reg_ipd2)

regpart <- set_agd_regression(
  data = data,
  study     = trial_id,
  trt       = arm_lvl,
  trt_ref   = "PBO + MTX",
  trt_class = trt_class,
  estimate  = estimate,
  cov       = cov,
  regression = ~RFposi*.trt
)

chsn_net <- combine_network(agd_part,regpart,trt_ref = "PBO + MTX")
mycor <- matrix(rep(0, 1), nrow = 1)
diag(mycor) <- 1

chsn_integrate <- add_integration(chsn_net,
                                  RFposi = distr(qlogitnorm, mean = 0.797551, sd = 0.09868997),
                                  n_int = 64
)

RA_mlnma_reg <- nma(chsn_integrate,
                    trt_effects = "fixed",
                    link = "probit",
                    likelihood = "ordered",
                    regression = ~ (RFposi)*.trt,
                    class_interactions = "common",
                    prior_intercept = normal(scale = 10),
                    prior_trt     = normal(scale = 10),
                    prior_reg     = normal(scale = 10),
                    prior_het     = half_normal(scale = 5),
                    prior_aux = flat(),
                    chains = 4, cores = 4,
                    control = list(max_treedepth = 15))

###################################analysis 2###################################################
#########only one covariate: RFposi as modification or prognostic factor#####
reg_ipd1 <- tibble(
  trial_id    = "STUDY1",
  term = c(NA,"RFposi"),
  arm_lvl      = c("PBO",   NA),
  trt_class = c("PBO/csDMARD", NA),
  estimate  = c(NA,      1.66),
  std.error = c(NA,      0.5561224),
  RFposi      = c(FALSE,   TRUE))

vcov_mat1 <- as.matrix(reg_ipd1$std.error[-1]^2)
rownames(vcov_mat1) <- c("RFposi")
colnames(vcov_mat1) <- rownames(vcov_mat1)

reg_ipd11 <- tibble(
  trial_id    = "STUDY11",
  term = c(NA,"RFposi"),
  arm_lvl      = c("PBO",   NA),
  trt_class = c("PBO/csDMARD", NA),
  estimate  = c(NA,      1.53 ),
  std.error = c(NA,      0.4489796),
  RFposi      = c(FALSE,   TRUE))

vcov_mat11 <- as.matrix(reg_ipd11$std.error[-1]^2)
rownames(vcov_mat11) <- c("RFposi")
colnames(vcov_mat11) <- rownames(vcov_mat11)

# reg_ipd2 <- tibble(
#   trial_id    = "STUDY2",
#   term = c(NA,"RFposi"),
#   arm_lvl      = c("ADA40 mg",   "ABA125 mg"),
#   trt_class = c("TNFi", "IL6i"),
#   estimate  = c(NA,      2.64),
#   std.error = c(NA,      3.05102),
#   RFposi      = c(FALSE,   TRUE))

reg_ipd2 <- tibble(
  trial_id    = "STUDY2",
  term = c(NA,"RFposi:ABA125 mg"),
  arm_lvl      = c("PBO",  "ABA125 mg"),
  trt_class = c("PBO/csDMARD", "CTLA4i"),
  estimate  = c(NA,      2.64 ),
  std.error = c(NA,     3.05102),
  RFposi      = c(FALSE,     TRUE))

vcov_mat2 <- as.matrix(reg_ipd2$std.error[-1]^2)
rownames(vcov_mat2) <- c("RFposi:ABA125 mg")
colnames(vcov_mat2) <- rownames(vcov_mat2)

reg_ipd3 <- tibble(
  trial_id    = "STUDY3",
  term = c(NA,"RFposi:RTX1000 mg"),
  arm_lvl      = c("PBO",  "RTX1000 mg"),
  trt_class = c("PBO/csDMARD", "CD20i"),
  estimate  = c(NA,      4.36 ),
  std.error = c(NA,     4.056122),
  RFposi      = c(FALSE,      TRUE))

vcov_mat3 <- as.matrix(reg_ipd3$std.error[-1]^2)
rownames(vcov_mat3) <- c("RFposi:RTX1000 mg")
colnames(vcov_mat3) <- rownames(vcov_mat3)

reg_ipd4 <- tibble(
  trial_id    = "STUDY4",
  term = c(NA,"RFposi:TCZ8 mg"),
  arm_lvl      = c("PBO",  "TCZ8 mg"),
  trt_class = c("PBO/csDMARD", "IL6i"),
  estimate  = c(NA,      2.5 ),
  std.error = c(NA,     1.377551),
  RFposi      = c(FALSE,    TRUE))

vcov_mat4 <- as.matrix(reg_ipd4$std.error[-1]^2)
rownames(vcov_mat4) <- c("RFposi:TCZ8 mg")
colnames(vcov_mat4) <- rownames(vcov_mat4)

reg_ipd5 <- tibble(
  trial_id    = "STUDY5",
  term = c(NA,"RFposi:TCZ8 mg"),
  arm_lvl      = c("PBO", "TCZ8 mg"),
  trt_class = c("PBO/csDMARD", "IL6i"),
  estimate  = c(NA,    3.83 ),
  std.error = c(NA,    4.811224),
  RFposi      = c(FALSE,   TRUE))

vcov_mat5 <- as.matrix(reg_ipd5$std.error[-1]^2)
rownames(vcov_mat5) <- c("RFposi:TCZ8 mg")
colnames(vcov_mat5) <- rownames(vcov_mat5)


vcov_list <- list(vcov_mat1,vcov_mat11,vcov_mat2,vcov_mat3,vcov_mat4,vcov_mat5)
names(vcov_list) <- c("STUDY1","STUDY11","STUDY2","STUDY3","STUDY4","STUDY5")

chsn_reg <- rbind(reg_ipd1,reg_ipd11,
                  reg_ipd2,reg_ipd3,reg_ipd4,reg_ipd5) %>%
  select(trial_id,term,estimate,std.error,arm_lvl,trt_class,RFposi)

regpart <- set_agd_regression(
  chsn_reg,
  study     = trial_id,
  trt       = arm_lvl,
  trt_ref   = "PBO",
  trt_class = trt_class,
  estimate  = estimate,
  cov       = vcov_list,
  regression = ~ (RFposi)*.trt
)

chsn_agg <- read_excel("agd_with_baseline.xlsx")
armpart <- set_agd_arm(
  chsn_agg,
  study = trial_id,
  trt = "arm_id2",
  r = multi(`ACR<20`, ACR20, ACR50, ACR70, inclusive = FALSE, type = "ordered"),
  trt_class = Drug_class
)

chsn_net <- combine_network(
  regpart,
  armpart,
  trt_ref = "PBO")

mycor <- matrix(rep(0, 1), nrow = 1)
diag(mycor) <- 1
chsn_net <- add_integration(
  chsn_net,
  RFposi = distr(qlogitnorm, mean = 0.797551, sd = 0.09868997),
  n_int   = 1L,
  cor     = mycor
)

mlnmr_fit <- nma(
  chsn_net,
  trt_effects   = "random",
  likelihood   = "ordered",
  link = "probit",
  regression= ~ (RFposi)*.trt ,
  class_interactions = "common",
  prior_aux = flat() ,
  prior_intercept = normal(scale = 100),
  prior_trt     = normal(scale = 100),
  prior_reg     = normal(scale = 10),
  prior_het     = half_normal(scale = 5),
  chains = 4, cores = 4,
  control = list(max_treedepth = 15)
)

summary(mlnmr_fit)
