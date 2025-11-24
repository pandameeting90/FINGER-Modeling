
rm(list=ls())      # clear environment
cat("\014")        # clear console



# Load libraries
library(tidyverse)
library(heemod)
library(readxl)
library(ggplot2)
library(writexl)

# incidence table and mortality table----
inci_table <- read.csv("Data/Incidence table.csv")
mort_table <- read_excel("Data/mort_table.xlsx")  

# inci_table <- inci_table %>%
#   slice(c(1:46, rep(46, 5))) %>% mutate(age = 50:100)   # adjust incidence after 95 years old

## Markov model-----
# 1. Define state names------
statenames = c(
  "at_risk",
  "cvd",
  "stk",
  "dem",
  "cvd_stk",
  "dem_cvd",
  "dem_stk",
  "dem_cvd_stk",                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             
  "dth_cvd",
  'dth_oth')


# Generate Q matrices
gen_tp <- function(age, male = 1, rx = FALSE, age_init = 70) {
  
  # relative risk to target population  
  RR_pop_cvd = ifelse(male == 1, 1.155623989, 1.1880825474)
  RR_pop_stk = ifelse(male == 1, 1.155623989, 1.1880825474)
  RR_pop_dem = 4.2850719240
  
  # natural disease risk & mortality (based on incidence and mortality tables)
  a = (1 - exp(-exp( -7.5361819936 + 0.0648236499 * age - 0.3810368910 * (1 - male)) * RR_pop_cvd))           
  b = (1 - exp(-exp( -7.7637196088 + 0.0498610449 * age + 0.1740075104 * (1 - male)) * RR_pop_stk))     
  g = (1 - exp(-exp(-12.2128189055 + 0.1029366756 * age + 0.0329067611 * (1 - male)) * RR_pop_dem))     
  
  d_cvd = case_when(male == 1 ~ mort_table$m_CVD[age - 50 + 1] / 1000,
                    TRUE ~ mort_table$f_CVD[age - 50 + 1] / 1000)
  d_oth = case_when(male == 1 ~ mort_table$m_oth[age - 50 + 1] / 1000,
                    TRUE ~ mort_table$f_oth[age - 50 + 1] / 1000)
  
  # relative risk of disease histories
  # RR1: cvd to stroke; RR2: stroke to cvd; RR3: dementia to cvd; RR4: cvd to dememtia; RR5: dementia to stroke; RR6: stroke to dementia
  # RR7: cvd to m_cvd; RR8: stroke to m_cvd; RR9: dementia to m_cvd; RR10: cvd to oth_cvd; RR11: stroke to oth_cvd; RR12: dementia to oth_cvd
  RR1  = 2.0040193052
  RR2  = 1.3057524823
  RR3  = 1.2251445949
  RR4  = 0.8120415612
  RR5  = 1.7065659515
  RR6  = 0.7100421345 
  RR7  = 1.8126768551
  RR8  = 1.3617120737
  RR9  = 0.8756790347
  RR10 = 0.8628158655
  RR11 = 0.9280278763
  RR12 = 1.1971608850
  
  a1 = a*RR2
  a2 = a*RR4
  a3 = a*RR2*RR4
  
  b1 = b*RR1
  b2 = b*RR6
  b3 = b*RR1*RR6
  
  c1 = g*RR3
  c2 = g*RR5
  c3 = g*RR3*RR5
  
  # probability of cvd caused death by considering the relative risk of disease histories
  d1 = d_cvd
  d2 = d_cvd * RR7
  d3 = d_cvd * RR8
  d4 = d_cvd * RR9
  d5 = d_cvd * RR7 * RR8
  d6 = d_cvd * RR7 * RR9
  d7 = d_cvd * RR8 * RR9
  d8 = d_cvd * RR7 * RR8 * RR9
  
  # probability of other caused death by considering the relative risk of disease histories
  e1 = d_oth        
  e2 = d_oth * RR10
  e3 = d_oth * RR11
  e4 = d_oth * RR12
  e5 = d_oth * RR10 * RR11
  e6 = d_oth * RR10 * RR12
  e7 = d_oth * RR11 * RR12
  e8 = d_oth * RR10 * RR11 * RR12
  
  # intervention effects
  # wanning effect equal to 10% per year after year 2
  cycle = age - age_init + 1
  RR_dem = ifelse(rx == FALSE, 1, ifelse(cycle < 2, 0.9875949, 0.9875949 * (1 - 0.1 ^ (cycle - 1))))
  RR_cvd = ifelse(rx == FALSE, 1, ifelse(cycle < 2, 0.84, 0.84 * (1 - 0.1 ^ (cycle - 1))))
  RR_stk = ifelse(rx == FALSE, 1, ifelse(cycle < 2, 0.71, 0.71 * (1 - 0.1 ^ (cycle - 1))))
  # RR_cvd = ifelse(rx == FALSE, 1, 1)
  # RR_stk = ifelse(rx == FALSE, 1, 1)
  
  logit_matrix <- matrix(
    # at_risk  cvd       stk       dem     cvd_stk     dem_cvd    dem_stk  dem_cvd_stk  dth_cvd  dth_oth
    c(0,   a*RR_cvd, b*RR_stk,  g*RR_dem,     0,          0,         0,          0,        d1,    e1,    #at_risk
      0,       0,      0,          0,       b1*RR_stk,  c1*RR_dem,   0,          0,        d2,    e2,    #cvd
      0,       0,      0,          0,       a1*RR_cvd,    0,       c2*RR_dem,    0,        d3,    e3,    #stk
      0,       0,      0,          0,         0,        a2*RR_cvd, b2*RR_stk,    0,        d4,    e4,    #dem
      0,       0,      0,          0,         0,          0,         0,      c3*RR_dem,    d5,    e5,    #cvd_stk
      0,       0,      0,          0,         0,          0,         0,      b3*RR_stk,    d6,    e6,    #dem_cvd
      0,       0,      0,          0,         0,          0,         0,      a3*RR_cvd,    d7,    e7,    #dem_stk
      0,       0,      0,          0,         0,          0,         0,          0,        d8,    e8,    #dem_cvd_stk
      0,       0,      0,          0,         0,          0,         0,          0,         0,     0,    #dth_cvd
      0,       0,      0,          0,         0,          0,         0,          0,         0,     0     #dth_oth
    ), nrow = 10, byrow = TRUE
  )
  
  diag(logit_matrix) <- 0
  diag(logit_matrix) <- -rowSums(logit_matrix)
  tp <- expm::expm(logit_matrix)
  return(tp)
}

gen_tp_list <- function(age_init, male, rx, n_cycles = 31) {
  
  gen_tp_age <- function(age) {
    gen_tp(age = age, male = male, rx = rx, age_init = age_init)
  }
  cycles <- age_init:(age_init + n_cycles - 1)
  
  tp_list <- lapply(cycles, gen_tp_age)
  return(tp_list)
  
}

tp_1_list <- gen_tp_list(age_init = 70, male = 1, rx = FALSE, n_cycles = 31)    # standard care
tp_2_list <- gen_tp_list(age_init = 70, male = 1, rx = TRUE, n_cycles = 31)     # prevention

# --- Standard Care Vectors ---
tp1_vec  = sapply(tp_1_list, function(m) m[1,2]); tp2_vec  = sapply(tp_1_list, function(m) m[1,3])
tp3_vec  = sapply(tp_1_list, function(m) m[1,4]); tp4_vec  = sapply(tp_1_list, function(m) m[1,9])
tp5_vec  = sapply(tp_1_list, function(m) m[1,10]);
tp6_vec  = sapply(tp_1_list, function(m) m[2,5]); tp7_vec  = sapply(tp_1_list, function(m) m[2,6])
tp8_vec  = sapply(tp_1_list, function(m) m[2,9]); tp9_vec  = sapply(tp_1_list, function(m) m[2,10])
tp10_vec = sapply(tp_1_list, function(m) m[3,5]); tp11_vec = sapply(tp_1_list, function(m) m[3,7])
tp12_vec = sapply(tp_1_list, function(m) m[3,9]); tp13_vec = sapply(tp_1_list, function(m) m[3,10])
tp14_vec = sapply(tp_1_list, function(m) m[4,6]); tp15_vec = sapply(tp_1_list, function(m) m[4,7])
tp16_vec = sapply(tp_1_list, function(m) m[4,9]); tp17_vec = sapply(tp_1_list, function(m) m[4,10])
tp18_vec = sapply(tp_1_list, function(m) m[5,8]); tp19_vec = sapply(tp_1_list, function(m) m[5,9])
tp20_vec = sapply(tp_1_list, function(m) m[5,10])
tp21_vec = sapply(tp_1_list, function(m) m[6,8]); tp22_vec = sapply(tp_1_list, function(m) m[6,9])
tp23_vec = sapply(tp_1_list, function(m) m[6,10])
tp24_vec = sapply(tp_1_list, function(m) m[7,8]); tp25_vec = sapply(tp_1_list, function(m) m[7,9])
tp26_vec = sapply(tp_1_list, function(m) m[7,10])
tp27_vec = sapply(tp_1_list, function(m) m[8,9]); tp28_vec = sapply(tp_1_list, function(m) m[8,10])

# --- Prevention Vectors ---
tp51_vec = sapply(tp_2_list, function(m) m[1,2]); tp52_vec = sapply(tp_2_list, function(m) m[1,3])
tp53_vec = sapply(tp_2_list, function(m) m[1,4]); tp54_vec = sapply(tp_2_list, function(m) m[1,9])
tp55_vec = sapply(tp_2_list, function(m) m[1,10])
tp56_vec = sapply(tp_2_list, function(m) m[2,5]); tp57_vec = sapply(tp_2_list, function(m) m[2,6])
tp58_vec = sapply(tp_2_list, function(m) m[2,9]); tp59_vec = sapply(tp_2_list, function(m) m[2,10])
tp60_vec = sapply(tp_2_list, function(m) m[3,5]); tp61_vec = sapply(tp_2_list, function(m) m[3,7])
tp62_vec = sapply(tp_2_list, function(m) m[3,9]); tp63_vec = sapply(tp_2_list, function(m) m[3,10])
tp64_vec = sapply(tp_2_list, function(m) m[4,6]); tp65_vec = sapply(tp_2_list, function(m) m[4,7])
tp66_vec = sapply(tp_2_list, function(m) m[4,9]); tp67_vec = sapply(tp_2_list, function(m) m[4,10])
tp68_vec = sapply(tp_2_list, function(m) m[5,8]); tp69_vec = sapply(tp_2_list, function(m) m[5,9])
tp70_vec = sapply(tp_2_list, function(m) m[5,10])
tp71_vec = sapply(tp_2_list, function(m) m[6,8]); tp72_vec = sapply(tp_2_list, function(m) m[6,9])
tp73_vec = sapply(tp_2_list, function(m) m[6,10])
tp74_vec = sapply(tp_2_list, function(m) m[7,8]); tp75_vec = sapply(tp_2_list, function(m) m[7,9])
tp76_vec = sapply(tp_2_list, function(m) m[7,10])
tp77_vec = sapply(tp_2_list, function(m) m[8,9]); tp78_vec = sapply(tp_2_list, function(m) m[8,10])



# 2. Parameters-----------------  
param <- define_parameters(
  male = 1,                     # male=1 if the reference in this model
  age_init = 70,                # initial age from 70
  age = age_init + model_time - 1,
  age_20_29 = as.numeric(age >= 20 & age < 30), 
  age_30_39 = as.numeric(age >= 30 & age < 40),   
  age_40_49 = as.numeric(age >= 40 & age < 50), 
  age_50_59 = as.numeric(age >= 50 & age < 60),    
  age_60_69 = as.numeric(age >= 60 & age < 70), 
  age_70_79 = as.numeric(age >= 70 & age < 80),   
  
  # general population utility
  u_gen = 0.6490 - 0.0416*(1 - male) + 0.2849 * age_20_29 + 0.2624 * age_30_39 + 
    0.2325 * age_40_49 + 0.1865 * age_50_59 + 0.0188 * age_60_69  + 0.0194 * age_70_79,
  
  # utility ratio (disease history status vs. general population)
  u_dem = 0.6559713,                
  u_cvd = 0.9761571,                
  u_stk = 0.8735332, 
  
  # relative risk to target population  (not changed yet)
  RR_pop_cvd = ifelse(male == 1, 1.15562398984548, 1.18808254743951),
  RR_pop_stk = ifelse(male == 1, 1.15562398984548, 1.18808254743951),
  RR_pop_dem = 4.285071924055,
  
  # natural disease risk & mortality (based on incidence and mortality tables)
  a = (1 - exp(-exp( -7.5361819936 + 0.0648236499 * age - 0.3810368910 * (1 - male)) * RR_pop_cvd)),           
  b = (1 - exp(-exp( -7.7637196088 + 0.0498610449 * age + 0.1740075104 * (1 - male)) * RR_pop_stk)),     
  g = (1 - exp(-exp(-12.2128189055 + 0.1029366756 * age + 0.0329067611 * (1 - male)) * RR_pop_dem)),  
  
  d_cvd = case_when(male == 1 ~ mort_table$m_CVD[age - 50 + 1] / 1000,
                    TRUE ~ mort_table$f_CVD[age - 50 + 1] / 1000),
  d_oth = case_when(male == 1 ~ mort_table$m_oth[age - 50 + 1] / 1000,
                    TRUE ~ mort_table$f_oth[age - 50 + 1] / 1000),
  
  # relative risk of disease histories
  # RR1: cvd to stroke; RR2: stroke to cvd; RR3: dementia to cvd; RR4: cvd to dememtia; RR5: dementia to stroke; RR6: stroke to dementia
  # RR7: cvd to m_cvd; RR8: stroke to m_cvd; RR9: dementia to m_cvd; RR10: cvd to oth_cvd; RR11: stroke to oth_cvd; RR12: dementia to oth_cvd
  RR1  = 2.0040193052,
  RR2  = 1.3057524823,
  RR3  = 1.2251445949,
  RR4  = 0.8120415612,
  RR5  = 1.7065659515,
  RR6  = 0.7100421345,
  RR7  = 1.8126768551,
  RR8  = 1.3617120737,
  RR9  = 0.8756790347,
  RR10 = 0.8628158655,
  RR11 = 0.9280278763,
  RR12 = 1.1971608850,
  
  a1 = a*RR2,
  a2 = a*RR4,
  a3 = a*RR2*RR4,
  
  b1 = b*RR1,
  b2 = b*RR6,
  b3 = b*RR1*RR6,
  
  c1 = g*RR3,
  c2 = g*RR5,
  c3 = g*RR3*RR5,
  
  # probability of cvd caused death by considering the relative risk of disease histories
  d1 = d_cvd,
  d2 = d_cvd * RR7,
  d3 = d_cvd * RR8,
  d4 = d_cvd * RR9,
  d5 = d_cvd * RR7 * RR8,
  d6 = d_cvd * RR7 * RR9,
  d7 = d_cvd * RR8 * RR9,
  d8 = d_cvd * RR7 * RR8 * RR9,
  
  # probability of other caused death by considering the relative risk of disease histories
  e1 = d_oth,        
  e2 = d_oth * RR10,
  e3 = d_oth * RR11,
  e4 = d_oth * RR12,
  e5 = d_oth * RR10 * RR11,
  e6 = d_oth * RR10 * RR12,
  e7 = d_oth * RR11 * RR12,
  e8 = d_oth * RR10 * RR11 * RR12,
  
  
  # discount rate  
  r = 0.03,             
  disc = 1/(1 + r)^(model_time - 1), 
  
  # costs in each state and intervention cost
  cost_dem = 566839 * disc,
  cost_cvd = 253007 * disc,
  cost_stk = 412494 * disc,
  
  cost_dem_cvd = 677605 * disc,   # with dementia 
  cost_dem_stk = 725268 * disc,   # with dementia 
  cost_cvd_stk = 479516 * disc, 
  cost_dem_cvd_stk = 737160 * disc,  #  with dementia 
  
  cost_dem_inf = 0,
  cost_stk_inf = 0, 
  cost_cvd_inf = 0,
  
  cost_intervention = 6364,   
  
  # intervention effects
  # intervention effects   
  RR_dem = 0.9875949,
  RR_cvd = 0.84,
  RR_stk = 0.71,
  
  # rx intervention effects: wanning effect equal to 10%
  rx_dem = dispatch_strategy(
    standard = 1,
    prevention = ifelse(model_time > 2, RR_dem * 0.9^(model_time - 2), RR_dem)
  ),
  rx_cvd = dispatch_strategy(
  standard = 1,
  prevention = ifelse(model_time > 2, RR_cvd * 0.9^(model_time - 2), RR_cvd)
  ),
  rx_stk = dispatch_strategy(
  standard = 1,
  prevention = ifelse(model_time > 2, RR_stk * 0.9^(model_time - 2), RR_stk)
  ),
  
  cost_pre = dispatch_strategy(
  standard = 0,
  prevention = ifelse(model_time > 2, 0, cost_intervention/2)
  ),
  
  # --- Transition Probabilities (from vectors) ---
  tp1=tp1_vec[model_time], tp2=tp2_vec[model_time], tp3=tp3_vec[model_time],
  tp4=tp4_vec[model_time], tp5=tp5_vec[model_time], tp6=tp6_vec[model_time],
  tp7=tp7_vec[model_time], tp8=tp8_vec[model_time], tp9=tp9_vec[model_time],
  tp10=tp10_vec[model_time],tp11=tp11_vec[model_time],tp12=tp12_vec[model_time],
  tp13=tp13_vec[model_time],tp14=tp14_vec[model_time],tp15=tp15_vec[model_time],
  tp16=tp16_vec[model_time],tp17=tp17_vec[model_time],tp18=tp18_vec[model_time],
  tp19=tp19_vec[model_time],tp20=tp20_vec[model_time],tp21=tp21_vec[model_time],
  tp22=tp22_vec[model_time],tp23=tp23_vec[model_time],tp24=tp24_vec[model_time],
  tp25=tp25_vec[model_time],tp26=tp26_vec[model_time],tp27=tp27_vec[model_time],
  tp28=tp28_vec[model_time],
  
  tp51=tp51_vec[model_time],tp52=tp52_vec[model_time],tp53=tp53_vec[model_time],
  tp54=tp54_vec[model_time],tp55=tp55_vec[model_time],tp56=tp56_vec[model_time],
  tp57=tp57_vec[model_time],tp58=tp58_vec[model_time],tp59=tp59_vec[model_time],
  tp60=tp60_vec[model_time],tp61=tp61_vec[model_time],tp62=tp62_vec[model_time],
  tp63=tp63_vec[model_time],tp64=tp64_vec[model_time],tp65=tp65_vec[model_time],
  tp66=tp66_vec[model_time],tp67=tp67_vec[model_time],tp68=tp68_vec[model_time],
  tp69=tp69_vec[model_time],tp70=tp70_vec[model_time],tp71=tp71_vec[model_time],
  tp72=tp72_vec[model_time],tp73=tp73_vec[model_time],tp74=tp74_vec[model_time],
  tp75=tp75_vec[model_time],tp76=tp76_vec[model_time],tp77=tp77_vec[model_time],
  tp78=tp78_vec[model_time]
)


#at_risk      cvd     stk        dem           cvd_stk    dem_cvd         dem_stk    dem_cvd_stk   dth_cvd  dth_oth
transmat1 <- define_transition(
  state_names = statenames, 
  C,   tp1,  tp2,   tp3,    0,     0,   0,    0,   tp4,  tp5,     # at_risk
  0,    C,     0,     0,  tp6,   tp7,   0,    0,   tp8,  tp9,     # cvd
  0,    0,     C,     0,  tp10,    0, tp11,   0,  tp12, tp13,     # stk
  0,    0,     0,     C,    0,  tp14, tp15,   0,  tp16, tp17,     # dem
  0,    0,     0,     0,    C,     0,   0,  tp18, tp19, tp20,     # cvd_stk
  0,    0,     0,     0,    0,     C,   0,  tp21, tp22, tp23,     # dem_cvd
  0,    0,     0,     0,    0,     0,   C,  tp24, tp25, tp26,     # dem_stk
  0,    0,     0,     0,    0,     0,   0,    C,  tp27, tp28,     # dem_cvd_stk
  0,    0,     0,     0,    0,     0,   0,    0,    1,    0,      # dth_cvd
  0,    0,     0,     0,    0,     0,   0,    0,    0,    1       # dth_oth
)

transmat2 <- define_transition(
  state_names = statenames, 
  C,   tp51,  tp52,  tp53,  0,     0,   0,    0,  tp54, tp55,     # at_risk
  0,    C,     0,     0,  tp56,   tp57, 0,    0,  tp58, tp59,     # cvd
  0,    0,     C,     0,  tp60,    0, tp61,   0,  tp62, tp63,     # stk
  0,    0,     0,     C,    0,  tp64, tp65,   0,  tp66, tp67,     # dem
  0,    0,     0,     0,    C,     0,   0,  tp68, tp69, tp70,     # cvd_stk
  0,    0,     0,     0,    0,     C,   0,  tp71, tp72, tp73,     # dem_cvd
  0,    0,     0,     0,    0,     0,   C,  tp74, tp75, tp76,     # dem_stk
  0,    0,     0,     0,    0,     0,   0,    C,  tp77, tp78,     # dem_cvd_stk
  0,    0,     0,     0,    0,     0,   0,    0,    1,    0,      # dth_cvd
  0,    0,     0,     0,    0,     0,   0,    0,    0,    1       # dth_oth
)



# 4. Define states----
at_risk = define_state(
  utility = u_gen * disc,
  cost_soc = 0,
  cost_int = cost_pre,
  cost_inf = 0,
  cost = cost_soc + cost_int + cost_inf
)
dem = define_state(
  utility = u_dem * u_gen * disc,  
  cost_soc = cost_dem,
  cost_int = cost_pre,
  cost_inf = cost_dem_inf,
  cost = cost_soc + cost_int + cost_inf
)
cvd = define_state(
  utility =  (u_cvd * u_gen) * disc,
  cost_soc = cost_cvd,
  cost_int = cost_pre,
  cost_inf = cost_cvd_inf,
  cost = cost_soc + cost_int + cost_inf
)
stk = define_state(
  utility = (u_stk * u_gen) * disc,
  cost_soc = cost_stk,
  cost_int = cost_pre,
  cost_inf = cost_stk_inf,
  cost = cost_soc + cost_int + cost_inf
)

cvd_stk = define_state(
  utility = (u_cvd * u_stk * u_gen) * disc, 
  cost_soc = cost_cvd_stk,
  cost_int = cost_pre,
  cost_inf = cost_cvd_inf + cost_stk_inf,
  cost = cost_soc + cost_int + cost_inf
)
dem_cvd = define_state(
  utility = (u_dem * u_cvd * u_gen) * disc,
  cost_soc = cost_dem_cvd,
  cost_int = cost_pre,
  cost_inf = cost_dem_inf + cost_cvd_inf,
  cost = cost_soc + cost_int + cost_inf
)
dem_stk = define_state(
  utility = (u_dem * u_stk * u_gen) * disc, 
  cost_soc = cost_dem_stk,
  cost_int = cost_pre,
  cost_inf = cost_dem_inf + cost_stk_inf,
  cost = cost_soc + cost_int + cost_inf
)
dem_cvd_stk = define_state(
  utility = (u_dem * u_cvd * u_stk * u_gen) * disc, 
  cost_soc = cost_dem_cvd_stk,
  cost_int = cost_pre,
  cost_inf = cost_cvd_inf + cost_cvd_inf + cost_stk_inf,
  cost = cost_soc + cost_int + cost_inf
)

dth_cvd = define_state(                         
  utility =  0,
  cost_soc = 0,
  cost_int = 0,
  cost_inf = 0,
  cost = cost_soc + cost_int + cost_inf,
)
dth_oth = define_state(
  utility =  0,
  cost_soc = 0,
  cost_int = 0,
  cost_inf = 0,
  cost = cost_soc + cost_int + cost_inf,
)

# 5. Strategies----
## standard care
strat_soc <- define_strategy(
  transition = transmat1,
  at_risk = at_risk,
  cvd = cvd,
  stk = stk,
  dem = dem,
  cvd_stk = cvd_stk,
  dem_cvd = dem_cvd,
  dem_stk = dem_stk,
  dem_cvd_stk = dem_cvd_stk,
  dth_cvd = dth_cvd,
  dth_oth = dth_oth
)

## prevention## standard care
strat_pre <- define_strategy(
  transition = transmat2,
  at_risk = at_risk,
  cvd = cvd,
  stk = stk,
  dem = dem,
  cvd_stk = cvd_stk,
  dem_cvd = dem_cvd,
  dem_stk = dem_stk,
  dem_cvd_stk = dem_cvd_stk,
  dth_cvd = dth_cvd,
  dth_oth = dth_oth
) 

# 6. Run models----
#################### Run model ####################
res_mod <- run_model(
  standard = strat_soc,
  prevention = strat_pre,
  parameters = param,
  init = c(1, 0, 0, 0, 0, 0, 0, 0, 0, 0),  
  cycles = 31,
  cost = cost,
  effect = utility,
  method = 'beginning'
)

res_mod
sum <- summary(res_mod)
# View(sum)
plot(res_mod)


View(res_mod$eval_strategy_list$standard)
# View(res_mod$eval_strategy_list$standard$transition[[1]])
res_mod$eval_strategy_list$standard$transition
res_mod$eval_strategy_list$prevention$transition

# calculate cumulative incidence----
counts_sta <- res_mod$eval_strategy_list[["standard"]][["counts"]] %>% as.matrix()
counts_pre <- res_mod$eval_strategy_list[["prevention"]][["counts"]] %>% as.matrix()
tp_list_sta <- res_mod$eval_strategy_list[["standard"]][["transition"]]
tp_list_pre <- res_mod$eval_strategy_list[["prevention"]][["transition"]]


cumu_dem_sta <- numeric(31)
cumu_dem_pre <- numeric(31)
cumu_cvd_sta <- numeric(31)
cumu_cvd_pre <- numeric(31)
cumu_stk_sta <- numeric(31)
cumu_stk_pre <- numeric(31)

for (i in 1:31) {
  
  inci_case1 <- counts_sta[i,1] * tp_list_sta[[i]][1,4] + # from at-risk to dem
    counts_sta[i,2] * tp_list_sta[[i]][2,6] +             # from cvd to cvd_dem
    counts_sta[i,3] * tp_list_sta[[i]][3,7] +             # from stk to stk_dem
    counts_sta[i,5] * tp_list_sta[[i]][5,8]               # from cvd_stk to dem_cvd_stk
  
  cumu_dem_sta[[i]] <- inci_case1
  
  
  inci_case2 <- counts_pre[i,1] * tp_list_pre[[i]][1,4] + # from at-risk to dem
    counts_pre[i,2] * tp_list_pre[[i]][2,6] +             # from cvd to cvd_dem
    counts_pre[i,3] * tp_list_pre[[i]][3,7] +             # from stk to stk_dem
    counts_pre[i,5] * tp_list_pre[[i]][5,8]               # from cvd_stk to dem_cvd_stk
  
  cumu_dem_pre[[i]] <- inci_case2
  
  
  inci_case3 <- counts_sta[i,1] * tp_list_sta[[i]][1,2] + # from at-risk to cvd
    counts_sta[i,4] * tp_list_sta[[i]][4,6] +             # from dem to dem_cvd
    counts_sta[i,3] * tp_list_sta[[i]][3,5] +             # from stk to cvd_stk
    counts_sta[i,7] * tp_list_sta[[i]][7,8]               # from dem_stk to dem_cvd_stk
  
  cumu_cvd_sta[[i]] <- inci_case3
  
  
  inci_case4 <- counts_pre[i,1] * tp_list_pre[[i]][1,2] + # from at-risk to cvd
    counts_pre[i,4] * tp_list_pre[[i]][4,6] +             # from dem to dem_cvd
    counts_pre[i,3] * tp_list_pre[[i]][3,5] +             # from stk to cvd_stk
    counts_pre[i,7] * tp_list_pre[[i]][7,8]               # from dem_stk to dem_cvd_stk
  
  cumu_cvd_pre[[i]] <- inci_case4
  
  
  inci_case5 <- counts_sta[i,1] * tp_list_sta[[i]][1,3] +  # from at-risk to stk
    counts_sta[i,2] * tp_list_sta[[i]][2,5] +              # from cvd to cvd_stk
    counts_sta[i,4] * tp_list_sta[[i]][4,7] +              # from dem to dem_stk
    counts_sta[i,6] * tp_list_sta[[i]][6,8]                # from dem_cvd to dem_cvd_stk
  
  cumu_stk_sta[[i]] <- inci_case5
  
  
  inci_case6 <- counts_pre[i,1] * tp_list_pre[[i]][1,3] +  # from at-risk to stk
    counts_pre[i,2] * tp_list_pre[[i]][2,5] +              # from cvd to cvd_stk
    counts_pre[i,4] * tp_list_pre[[i]][4,7] +              # from dem to dem_stk
    counts_pre[i,6] * tp_list_pre[[i]][6,8]                # from dem_cvd to dem_cvd_stk
  
  cumu_stk_pre[[i]] <- inci_case6
  
}

res_cuminc <- data.frame(
  cumu_dem_sta = cumu_dem_sta %>% accumulate(`+`),
  cumu_dem_pre = cumu_dem_pre %>% accumulate(`+`),
  cumu_cvd_sta = cumu_cvd_sta %>% accumulate(`+`),
  cumu_cvd_pre = cumu_cvd_pre %>% accumulate(`+`),
  cumu_stk_sta = cumu_stk_sta %>% accumulate(`+`),
  cumu_stk_pre = cumu_stk_pre %>% accumulate(`+`)
)


res_cuminc
write_xlsx(res_cuminc, "cumulative incidence.xlsx")

## calculate person year--------------
res_count_sta <- res_mod$eval_strategy_list[["standard"]][["counts"]]
res_count_pre <- res_mod$eval_strategy_list[["prevention"]][["counts"]]


## calculate person year--------------
output_length <- 31
counts_sta <- res_mod$eval_strategy_list[["standard"]][["counts"]] %>% as.matrix()
counts_pre <- res_mod$eval_strategy_list[["prevention"]][["counts"]] %>% as.matrix()

los <- function() {
  
  # 1. define index of the sums
  dem_cols <- c(4, 6, 7, 8)
  nodem_cols <- c(1, 2, 3, 5)
  
  cvd_cols <- c(2, 5, 6, 8)
  nocvd_cols <- c(1, 3, 4, 7)
  
  stk_cols <- c(3, 5, 7, 8)
  nostk_cols <- c(1, 2, 4, 6)
  
  alive_cols <- c(1, 2, 3, 4, 5, 6, 7, 8)
  
  # 2. define the rows needs to be summed
  rows_to_sum <- (1:31) 
  
  # 3. rowSums 
  dem_sta <- accumulate(rowSums(counts_sta[rows_to_sum, dem_cols]), `+`)
  nodem_sta <- accumulate(rowSums(counts_sta[rows_to_sum, nodem_cols]), `+`)
  dem_pre <- accumulate(rowSums(counts_pre[rows_to_sum, dem_cols]), `+`)
  nodem_pre <- accumulate(rowSums(counts_pre[rows_to_sum, nodem_cols]), `+`)
  
  cvd_sta <- accumulate(rowSums(counts_sta[rows_to_sum, cvd_cols]), `+`)
  nocvd_sta <- accumulate(rowSums(counts_sta[rows_to_sum, nocvd_cols]), `+`)
  cvd_pre <- accumulate(rowSums(counts_pre[rows_to_sum, cvd_cols]), `+`)
  nocvd_pre <- accumulate(rowSums(counts_pre[rows_to_sum, nocvd_cols]), `+`)
  
  stk_sta <- accumulate(rowSums(counts_sta[rows_to_sum, stk_cols]), `+`)
  nostk_sta <- accumulate(rowSums(counts_sta[rows_to_sum, nostk_cols]), `+`)
  stk_pre <- accumulate(rowSums(counts_pre[rows_to_sum, stk_cols]), `+`)
  nostk_pre <- accumulate(rowSums(counts_pre[rows_to_sum, nostk_cols]), `+`)
  
  alive_sta <- accumulate(rowSums(counts_sta[rows_to_sum, alive_cols]), `+`)
  alive_pre <- accumulate(rowSums(counts_pre[rows_to_sum, alive_cols]), `+`)
  
  # 4. return to results
  results <- data.frame(
    dem_sta = dem_sta,
    dem_pre = dem_pre,
    cvd_sta = cvd_sta,
    cvd_pre = cvd_pre,
    stk_sta = stk_sta,
    stk_pre = stk_pre,
    
    nodem_sta = nodem_sta,
    nodem_pre = nodem_pre,
    nocvd_sta = nocvd_sta,
    nocvd_pre = nocvd_pre,
    nostk_sta = nostk_sta,
    nostk_pre = nostk_pre,
    
    alive_sta = alive_sta,
    alive_pre = alive_pre
  )
  
  return(results)
}

res_los <- los()

res_los
write_xlsx(res_los, "person year.xlsx")

# return(
#   list(
#     res_mod = res_mod,
#     #res_mod_sum = res_mod_sum,
#     res_count = res_count,
#     res_cuminc = res_cuminc,
#     res_los = res_los
#   )
# )


## proportion in each state by year
state_count <- function() {
  
  # 1. define index of the sums
  dem_cols <- c(4, 6, 7, 8)
  nodem_cols <- c(1, 2, 3, 5)
  
  cvd_cols <- c(2, 5, 6, 8)
  nocvd_cols <- c(1, 3, 4, 7)
  
  stk_cols <- c(3, 5, 7, 8)
  nostk_cols <- c(1, 2, 4, 6)
  
  death_cols <- c(9, 10)
  
  # 2. define the rows needs to be summed
  rows_to_sum <- (1:31) 
  
  # 3. rowSums 
  dem_sta <- rowSums(counts_sta[rows_to_sum, dem_cols])
  nodem_sta <- rowSums(counts_sta[rows_to_sum, nodem_cols])
  dem_pre <- rowSums(counts_pre[rows_to_sum, dem_cols])
  nodem_pre <- rowSums(counts_pre[rows_to_sum, nodem_cols])
  
  cvd_sta <- rowSums(counts_sta[rows_to_sum, cvd_cols])
  nocvd_sta <- rowSums(counts_sta[rows_to_sum, nocvd_cols])
  cvd_pre <- rowSums(counts_pre[rows_to_sum, cvd_cols])
  nocvd_pre <- rowSums(counts_pre[rows_to_sum, nocvd_cols])
  
  stk_sta <- rowSums(counts_sta[rows_to_sum, stk_cols])
  nostk_sta <- rowSums(counts_sta[rows_to_sum, nostk_cols])
  stk_pre <- rowSums(counts_pre[rows_to_sum, stk_cols])
  nostk_pre <- rowSums(counts_pre[rows_to_sum, nostk_cols])
  
  death_sta <- rowSums(counts_sta[rows_to_sum, death_cols])
  death_pre <- rowSums(counts_pre[rows_to_sum, death_cols])
  
  # 4. return to results
  results <- data.frame(
    dem_sta = dem_sta,
    dem_pre = dem_pre,
    cvd_sta = cvd_sta,
    cvd_pre = cvd_pre,
    stk_sta = stk_sta,
    stk_pre = stk_pre,
    
    nodem_sta = nodem_sta,
    nodem_pre = nodem_pre,
    nocvd_sta = nocvd_sta,
    nocvd_pre = nocvd_pre,
    nostk_sta = nostk_sta,
    nostk_pre = nostk_pre,
    
    death_sta = death_sta,
    death_pre = death_pre
  )
  
  return(results)
}


res_count <- state_count() %>% 
  mutate(year = 1:31) %>% 
  select(year, everything()) %>% 
  rename(dem_soc = dem_sta, cvd_soc = cvd_sta, stk_soc = stk_sta, death_soc = death_sta)

res_count

write_xlsx(res_count, "count.xlsx")

## plots for proportions among each state----
res_count_long <- res_count %>%
  pivot_longer(cols = c(dem_soc, dem_pre, cvd_soc, cvd_pre, stk_soc, stk_pre, death_soc, death_pre),
               names_to = "group",
               values_to = "value") %>% 
  mutate(
    group = factor(group, levels = c(
      "cvd_soc", "stk_soc", "dem_soc", "death_soc",
      "cvd_pre", "stk_pre", "dem_pre", "death_pre"
    ))
  )

ggplot(res_count_long, aes(x = year, y = value, group = group)) +
  geom_smooth(aes(color = group, linetype = group), size = 0.8, se = FALSE) +
#  geom_point(aes(color = group), size = 1.0) +
  scale_color_manual(
    name = "Group",
    labels = c(
      "CVD Standard", "Stroke Standard", "Dementia Standard", "Death Standard",
      "CVD Prevention", "Stroke Prevention", "Dementia Prevention", "Death Prevention"
    ),
    values = c(
      "cvd_soc" = "#ff6347", "cvd_pre" = "#ff6347",
      "stk_soc" = "#619CFF", "stk_pre" = "#619CFF",
      "dem_soc" = "#00BA38", "dem_pre" = "#00BA38",
      "death_soc" = "#9F00FF", "death_pre" = "#9F00FF"
    )
  ) +
  scale_linetype_manual(
    name = "Group",
    labels = c(
      "CVD Standard", "Stroke Standard", "Dementia Standard", "Death Standard",
      "CVD Prevention", "Stroke Prevention", "Dementia Prevention", "Death Prevention"
    ),
    values = c(
      "cvd_soc" = "solid", "stk_soc" = "solid", "dem_soc" = "solid", "death_soc" = "solid",
      "cvd_pre" = "11", "stk_pre" = "11", "dem_pre" = "11", "death_pre" = "11"
    )
  ) +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.title = element_blank()) +
  labs(x = "Year",
       y = "Proportion",
       color = NULL)


# plots for the cumulated number of prevented cases----
res_cuminc_diff <- res_cuminc %>% 
  summarise(dem = (cumu_dem_sta - cumu_dem_pre) * 100000,
            cvd = (cumu_cvd_sta - cumu_cvd_pre) * 100000,
            stk = (cumu_stk_sta - cumu_stk_pre) * 100000) %>% 
  mutate(year = 1:30) %>% 
  select(year, everything())

res_cuminc_diff_long <- res_cuminc_diff %>%
  pivot_longer(cols = c(dem, cvd, stk), 
               names_to = "condition", 
               values_to = "value")


ggplot(res_cuminc_diff_long, aes(x = year, y = value, color = condition)) +
  geom_line(size = 0.8) +
  geom_point(size = 1.0) +
  scale_color_manual(
    # The values should map the original data values to colors
    values = c("cvd" = "#ff6347", 
               "stk" = "#619CFF", 
               "dem" = "#00BA38"),
    # The labels should map the original data values to the desired display names
    labels = c("cvd" = "CVD", 
               "stk" = "Stroke", 
               "dem" = "Dementia")
  ) +
  theme_minimal() +
  theme(legend.position = "bottom",
        legend.title = element_blank())


wtp <- 600000
nmb = utility * wtp - cost
nhb = utility - cost/wtp


# main results and ICER, NMB, NHB


ICER <- cost / utility
ICER

wtp <- 600000
# sum <- summary(res_mod)

nmb = utility * wtp - cost
nhb = utility - cost/wtp

nmb 
nhb
# res_sum <- summary(res_mod)$res_values %>% 
#   mutate(nmb = utility * wtp - cost,
#          nhb = utility - cost/wtp)
# res_sum
# 
# res_values <- res_sum$res_values 




#plot(res_mod)
cohdist <- rbind(
  res_mod$eval_strategy_list$prevention$counts %>% mutate(
    Cycle = row_number(),
    Arm = 'Intervention'),
  res_mod$eval_strategy_list$standard$counts %>% mutate(Cycle = row_number(),
                                                        Arm = 'Control')
)


View(cohdist)


cost_utility <- rbind(
  res_mod$eval_strategy_list$prevention$counts %>% mutate(
    Cycle=row_number(),
    Arm='Intervention'),
  res_mod$eval_strategy_list$standard$counts %>% mutate(Cycle=row_number(),
                                                        Arm='Control')
)


## state trace plot   # standard care vs. prevention in each state   
library(ggplot2)
library(RColorBrewer)


cohdist_standard<-res_mod$eval_strategy_list$standard$counts
cohdist_prevention<-res_mod$eval_strategy_list$prevention$counts

cohdist_plotdata<- cohdist_standard %>% 
  mutate(cycle=row_number()) %>% 
  pivot_longer(!cycle, names_to = "state", values_to = "prob") %>% 
  mutate(group="Standard") %>% 
  rbind(cohdist_prevention %>% 
          mutate(cycle=row_number()) %>% 
          pivot_longer(!cycle, names_to = "state", values_to = "prob") %>% 
          mutate(group="Prevention"))

ggplot(cohdist_plotdata, aes(x = cycle, y = prob, color = group)) +
  geom_line() +
  facet_wrap(~ state, ncol = 2, nrow = 5, scales = "free_y") +
  theme_bw() +
  scale_color_brewer(name = "Strategy", palette = "Set1")


# 7. sensitivity analyses-----
## Uncertainty & sensitivity analysis --- deterministic and probabilistic sensitivity analyses
# sex- and age-specific 

def_dsa <- define_dsa(
  age_initial,        70,   80,     # initial age of 70 and 80, for men and women, separately??? (coding needs to be 4 scenarios??)
  cycle,              30,   20,     # 30 and 20 cycles that until age 100
  # relative risk for dementia CAIDE risk score
  RR_dem,            0.94, 0.94,    # CAIDE score as an alternative intervention effect for dementia
  rr_dth_cvd_hischd, 3.89, 3.89,    # alternative for cvd-specific mortality
  rr_dth_cvd_hisstr, 3.89, 3.89,   
  r,                 0.01,  0.05    # discount rates 1% and 7% instead of 3%
)

res_dsa <- run_dsa(res_mod, dsa = def_dsa)


















