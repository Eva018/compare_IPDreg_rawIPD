library(multinma)
library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
run_with_IPD <- function(ipd_dat) {

  ipd_net_IPD <- combine_network (
    agd_part ,

    set_ipd(ipd_dat,
            study = study,
            trt = trtc,
            r = multi(r0,ACR20, ACR50, ACR70,type = "ordered", inclusive = FALSE),
            trt_class = trtclass,
            trt_ref = "PBO + MTX")
  )

  ipd_net_IPD <- add_integration(ipd_net_IPD,
                                 RFposi = distr(qlogitnorm, mean = 0.797551, sd = 0.09868997),
                                 n_int = 64
  )

  RA_mlnma_FE <- nma(ipd_net_IPD,
                     trt_effects = "fixed",
                     link = "probit",
                     likelihood = "ordered",
                     regression = ~ RFposi *.trt,
                     class_interactions = "common",
                     prior_intercept = normal(scale = 10),
                     prior_trt = normal(scale = 10),
                     prior_reg = normal(scale = 10),
                     prior_aux = flat(),
                     init_r = 0.1,
                     QR = TRUE,
                     save_warmup = FALSE)
  return(RA_mlnma_FE)
}
ag_dat <- readRDS("ag_dat.rds")
ipd_data <- readRDS("dummy_ipd.rds")

#####################raw IPD availavle###############################################
agd_part <- set_agd_arm(
  ag_dat,
  study = studyc,
  trt = trtc,
  r = multi(r0 = analysis_size - rowSums(cbind(ACR20,ACR50,ACR70),na.rm = TRUE),
            ACR20,ACR50,ACR70,inclusive = FALSE,type = "ordered"),
  trt_class = trtclass,
  trt_ref = "PBO + MTX")

ipd_dat1 <- ipd_data %>% filter(study == "IPD-1") %>% filter(trtc %in% c("TOFA 5 mg + MTX","PBO + MTX"))
RA_mlnma_FE1 <- run_with_IPD(ipd_dat1)

ipd_dat2 <- ipd_data %>% filter(study == "IPD-2") %>% filter(trtc %in% c("ADA 40 mg + MTX","PBO + MTX"))
RA_mlnma_FE2 <- run_with_IPD(ipd_dat2)

###########################with  regression#######################################################
print(RA_mlnma_FE1,pars = c("mu[IPD-1]")) # intercept 0.84 sd(0.07)
print(RA_mlnma_FE1,pars = "d") # d[TOFA 5 mg + MTX]  0.69 sd(0.06)
print(RA_mlnma_FE1,pars = c("beta")) # beta[RFposi]  0.23 sd(0.11)
# beta[RFposi:.trtclassJAK]  -1.32 sd(0.15)

reg_ipd1 <- tibble(
  trial_id    = "IPD-1",
  term = c(NA,"(intercept)","TOFA 5 mg + MTX","TOFA 5 mg + MTX:RFposi","RFposi"),
  arm_lvl      = c("PBO + MTX", NA,    "TOFA 5 mg + MTX", "TOFA 5 mg + MTX",NA),
  trt_class = c("PBO", NA, "JAK",  "JAK",NA),
  estimate  = c(NA,0.84, 0.69,  -1.32,0.23),
  std.error = c( NA,0.07, 0.06, 0.15,0.11),
  RFposi      = c(FALSE,   NA,    NA, TRUE,TRUE)
)
vcov_mat1 <- diag(reg_ipd1$std.error[-1]^2)
rownames(vcov_mat1) <- c("(intercept)","TOFA 5 mg + MTX","TOFA 5 mg + MTX:RFposi","RFposi")
colnames(vcov_mat1) <- rownames(vcov_mat1)


print(RA_mlnma_FE2,pars = c("mu[IPD-2]")) # intercept 1.33 sd(.1)
print(RA_mlnma_FE2,pars = "d") # d[ADA 40 mg + MTX]  0.61 sd(0.05)
print(RA_mlnma_FE2,pars = c("beta")) # beta[RFposi]  0.95 sd(0.17)
# beta[RFposi:.trtclassTNFa]  -1.19 sd(0.18)

reg_ipd2 <- tibble(
  trial_id    = "IPD-2",
  term = c(NA,"(intercept)","ADA 40 mg + MTX","ADA 40 mg + MTX:RFposi","RFposi"),
  arm_lvl      = c("PBO + MTX", NA,    "ADA 40 mg + MTX", "ADA 40 mg + MTX",NA),
  trt_class = c("PBO", NA, "TNFa",  "TNFa",NA),
  estimate  = c(NA,1.33, 0.61,  -1.19,0.95),
  std.error = c( NA,.1, 0.05, 0.18,0.17),
  RFposi      = c(FALSE,   NA,    NA, TRUE,TRUE)
)
vcov_mat2 <- diag(reg_ipd1$std.error[-1]^2)
rownames(vcov_mat2) <- c("(intercept)","ADA 40 mg + MTX","ADA 40 mg + MTX:RFposi","RFposi")
colnames(vcov_mat2) <- rownames(vcov_mat2)

cov = list(vcov_mat1,vcov_mat2)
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

ipd_dat1and2 <- rbind(ipd_dat1,ipd_dat2)
compared_2_originalipd <- run_with_IPD(ipd_dat1and2)
