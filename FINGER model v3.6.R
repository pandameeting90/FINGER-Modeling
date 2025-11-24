

rm(list=ls())      # clear environment
cat("\014")        # clear console


# Load libraries
library(tidyverse)
library(heemod)
library(readxl)
library(ggplot2)

# incidence table and mortality table----
inci_table <- read.csv("Data/Incidence table.csv")
mort_table <- read_excel("Data/mort_table.xlsx")  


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
gen_tp <- function(age, male, rx = FALSE, age_init = 70) {
  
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

tp_1_list <- gen_tp_list(age_init = 70, male = 0, rx = FALSE, n_cycles = 31)    # standard care
tp_2_list <- gen_tp_list(age_init = 70, male = 0, rx = TRUE, n_cycles = 31)     # prevention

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
  u_dem = 0.656,                
  u_cvd = 0.975,                
  u_stk = 0.873, 
  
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
  cost_cvd = ifelse(state_time == 1, 253007 * disc, 0),
  cost_stk = ifelse(state_time == 1, 412494 * disc, 0),
  
  cost_dem_cvd = 677605 * disc,   # with dementia 
  cost_dem_stk = 725268 * disc,   # with dementia 
  cost_cvd_stk = ifelse(state_time == 1, 479516 * disc, 0), 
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
  init = c((1 - 0.05 - 0.06), 0.05, 0.06, 0, 0, 0, 0, 0, 0, 0),  
  cycles = 30,
  state_time_limit=list(
    standard = c(at_risk = 1,   # set tunnel state.
                 cvd = 1,       # tunnel state
                 stk = 1,
                 dem = 1,
                 cvd_stk = 1,
                 dem_cvd = 1,
                 dem_stk = 1,
                 dem_cvd_stk = 1,
                 dth_cvd = 1,
                 dth_oth = 1)),
  cost = cost,
  effect = utility,
  method = 'beginning'
)

res_mod
sum <- summary(res_mod)
View(sum)
plot(res_mod)




