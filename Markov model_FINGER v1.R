
rm(list=ls())      # clear environment
cat("\014")        # clear console



# Load libraries----
library(tidyverse)
library(heemod)
library(readxl)
library(ggplot2)


# Define state names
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

# incidence table and mortality table
inci_table <- read.csv("Incidence table.csv")
mort_table <- read_excel("mort_table.xlsx")     
# death_pro <- read.csv("death_propor.csv")
# preva_table <- read.csv("Prevalence table.csv")

# Parameters-----------------  
param <- define_parameters(
  male = 1,                     # male=1 if the reference in this model
  age_init = 60,                # initial age from 60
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
  
  disu_cvd = 0.036, 
  disu_stk = 0.170,
   
  # relative risk (cvd caused death)
  rr_dth_cvd_dem = 0.876,    
  rr_dth_cvd_cvd = 1.813,    
  rr_dth_cvd_stk = 1.362,    
  
  # relative risk (other caused death)
  rr_dth_oth_dem = 1.197,    
  rr_dth_oth_cvd = 0.863,    
  rr_dth_oth_stk = 0.928,    
  
  # relative risk to target population  (not changed yet)
  RR_pop_cvd = ifelse(male == 1, 1.15562398984548, 1.18808254743951),
  RR_pop_stk = ifelse(male == 1, 1.15562398984548, 1.18808254743951),
  RR_pop_dem = 4.285071924055,
  
  # natural disease risk & mortality (based on incidence and mortality tables)
  a = (1 - exp(-exp( -7.54 + 0.065 * age - 0.381 * (1 - male)) * RR_pop_cvd)),    ## or use the formula or from incidence table          
  b = (1 - exp(-exp( -7.76 + 0.050 * age + 0.174 * (1 - male)) * RR_pop_stk)),
  c1 = (1 - exp(-exp(-12.20 + 0.103 * age + 0.033 * (1 - male)) * RR_pop_dem)),
  # a = (1 - exp(-exp(ifelse(male == 1, inci_table$cvd_m, inci_table$cvd_f)))),
  # b = (1 - exp(-exp(ifelse(male == 1, inci_table$stk_m, inci_table$stk_f)))),
  # c1 = (1 - exp(-exp(ifelse(male == 1, inci_table$dem_m, inci_table$dem_f)))),
  d_cvd = case_when(male == 1 ~ mort_table$m_CVD[age - 50 + 1] / 1000, 
              TRUE ~ mort_table$f_CVD[age - 50 + 1] / 1000),
  d_oth = case_when(male == 1 ~ mort_table$m_oth[age - 50 + 1] / 1000,        
              TRUE ~ mort_table$f_oth[age - 50 + 1] / 1000),
  
  # relative risk of disease histories
  # RR1: cvd to stroke; RR2: stroke to cvd; RR3: dementia to cvd; RR4: cvd to dememtia; RR5: dementia to stroke; RR6: stroke to dementia
  # RR7: cvd to m_cvd; RR8: stroke to m_cvd; RR9: dementia to m_cvd; RR10: cvd to oth_cvd; RR11: stroke to oth_cvd; RR12: dementia to oth_cvd
  RR1  = 2.004,      
  RR2  = 1.306,     
  RR3  = 1.225,     
  RR4  = 0.812,   
  RR5  = 1.707,     
  RR6  = 0.710,  
  RR7  = 1.813,  
  RR8  = 1.362,   
  RR9  = 0.876, 
  RR10 = 0.863, 
  RR11 = 0.928, 
  RR12 = 1.197,   
  
  # probability of cvd caused death by considering the relative risk of disease histories
  d1 = 1 - exp(-d_cvd),          
  d2 = 1 - exp(-d_cvd * RR7),
  d3 = 1 - exp(-d_cvd * RR8),
  d4 = 1 - exp(-d_cvd * RR9),
  d5 = 1 - exp(-d_cvd * RR7 * RR8),
  d6 = 1 - exp(-d_cvd * RR7 * RR9),
  d7 = 1 - exp(-d_cvd * RR8 * RR9),
  d8 = 1 - exp(-d_cvd * RR7 * RR8 * RR9),
  
  # probability of other caused death by considering the relative risk of disease histories
  e1 = 1 - exp(-d_oth),         
  e2 = 1 - exp(-d_oth * RR10),
  e3 = 1 - exp(-d_oth * RR11),
  e4 = 1 - exp(-d_oth * RR12),
  e5 = 1 - exp(-d_oth * RR10 * RR11),
  e6 = 1 - exp(-d_oth * RR10 * RR12),
  e7 = 1 - exp(-d_oth * RR11 * RR12),
  e8 = 1 - exp(-d_oth * RR10 * RR11 * RR12),
  
  # intervention effects   
  RR_dem = 0.87,
  RR_cvd = 0.84,
  RR_stk = 0.71,
  
  # discount rate  #continuously compounded
  r = 0.03,             
  disc = 1/(1 + r)^(model_time - 1), 
  
  # costs in each state and intervention cost
  cost_dem = 566839 * disc,  
  cost_cvd = 253007 * disc,  
  cost_stk = 412494 * disc, 
  
  cost_dem_cvd = 677605 * disc,   
  cost_dem_stk = 725268 * disc,   
  cost_cvd_stk = 479516 * disc,  
  cost_dem_cvd_stk = 737160 * disc,   
  
  cost_intervention = 6364,   
  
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
    prevention = cost_intervention * disc
  ),
  
  # #Add adjustment factors for mortality - if probabilities sum up to more than 1, reduce mortality so that the sum of probabilities is very close to 1
  m1 = ifelse(d_cvd*RR9 + d_oth*RR12 > (1 - a*RR4 - b*RR6), 0.999*(1 - a*RR4 - b*RR6)/(d_cvd*RR9 + d_oth*RR12), 1.000),
  m2 = ifelse(d_cvd*RR7*RR8 + d_oth*RR10*RR11 > (1 - c1*RR3*RR5), 0.999*(1 - c1*RR3*RR5)/(d_cvd*RR7*RR8 + d_oth*RR10*RR11), 1.000),
  m3 = ifelse(d_cvd*RR7*RR9 + d_oth*RR10*RR12 > 1 - b*RR1*RR6, 0.999*(1 - b*RR1*RR6)/(d_cvd*RR7*RR9 + d_oth*RR10*RR12), 1.000),
  m4 = ifelse(d_cvd*RR8*RR9 + d_oth*RR11*RR12 > (1 - a*RR2*RR4), 0.999*(1 - a*RR2*RR4)/(d_cvd*RR8*RR9 + d_oth*RR11*RR12), 1.000),
  m5 = ifelse(d_cvd*RR7*RR8*RR9 + d_oth*RR10*RR11*RR12 > 1, 0.999/(d_cvd*RR7*RR8*RR9 + d_oth*RR10*RR11*RR12), 1.000),
 )

##### Transitions----------------------------------------------------------

#at_risk      cvd                stk                   dem                 cvd_stk            dem_cvd               dem_stk               dem_cvd_stk              dth_cvd     dth_oth
transmat <- define_transition(
  state_names = statenames, 
  C,   rx_cvd*a*(1-d1-e1),   rx_stk*b*(1-d1-e1),   rx_dem*c*(1-d1-e1),         0,                0,                    0,                        0,                       d1,        e1,  
  0,          C,                  0,                    0,       rx_cvd*b*RR1*(1-d2-e2),  rx_dem*c*RR3*(1-d2-e2),      0,                        0,                       d2,        e2,  
  0,          0,                  C,                    0,       rx_cvd*a*RR2*(1-d3-e3),         0,                 rx_stk*c*RR5*(1-d3-e3),      0,                       d3,        e3,  
  0,          0,                  0,                    C,                0,        rx_dem*a*RR4*(1-d4*m1-e4*m1),   rx_stk*b*RR6*(1-d4*m1-e4*m1), 0,                      d4*m1,     e4*m1,  
  0,          0,                  0,                    0,                C,                     0,                    0,              rx_dem*c*RR3*RR5*(1-d5*m2-e5*m2),  d5*m2,     e5*m2,  
  0,          0,                  0,                    0,                0,                     C,                    0,              rx_stk*b*RR1*RR6*(1-d6*m3-e6*m3),  d6*m3,     e6*m3,  
  0,          0,                  0,                    0,                0,                     0,                    C,              rx_cvd*a*RR2*RR4*(1-d7*m4-e7*m4),  d7*m4,     e7*m4,  
  0,          0,                  0,                    0,                0,                     0,                    0,                        C,                       d8*m5,     e8*m5,  
  0,          0,                  0,                    0,                0,                     0,                    0,                        0,                        1,        0,  
  0,          0,                  0,                    0,                0,                     0,                    0,                        0,                        0,        1
)

transition_matrix_logit <- function(){
  
  logit_matrix <- 
  # at_risk  cvd    stk     dem     cvd_stk     dem_cvd    dem_stk   dem_cvd_stk     dth_cvd     dth_oth
  c(0,  log(a),  log(b),  log(c1),       0,       0,            0,         0,         log(d1),   log(e1),    #at_risk
    0,     0,      0,      0,   log(b)*RR1, log(c1)*RR3,        0,         0,         log(d2),   log(e2),    #cvd
    0,     0,      0,      0,   log(a)*RR2,       0,    log(c1)*RR5,       0,         log(d3),   log(e3),    #stk
    0,     0,      0,      0,            0,  log(a)*RR4, log(b)*RR6,       0,         log(d4),   log(e4),    #dem
    0,     0,      0,      0,            0,       0,            0, log(c1)*RR3*RR5,   log(d5),   log(e5),    #cvd_stk
    0,     0,      0,      0,            0,       0,            0, log(b)*RR1*RR6,    log(d6),   log(e6),    #dem_cvd
    0,     0,      0,      0,            0,       0,            0, log(a)*RR2*RR4,    log(d7),   log(e7),    #dem_stk
    0,     0,      0,      0,            0,       0,            0,         0,         log(d8),   log(e8),    #dem_cvd_stk
    0,     0,      0,      0,            0,       0,            0,         0,               0,         0,    #dth_cvd
    0,     0,      0,      0,            0,       0,            0,         0,               0,         0     #dth_oth
  )
  
  logit_matrix <- matrix(logit_matrix, nrow = 10, byrow = TRUE)
  diag(logit_matrix) <- -rowSums(logit_matrix)
  tp <- expm::expm(logit_matrix)
  
}
  

# Define states----
at_risk = define_state(
  utility = u_gen * disc,
  cost_soc = 0,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
cvd = define_state(
  utility = ifelse(state_time == 1 & model_time > 1, 
                   (u_cvd * u_gen - disu_cvd) * disc, u_cvd * u_gen * disc),
  cost_soc = cost_cvd,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
stk = define_state(
  utility = ifelse(state_time == 1 & model_time > 1, 
                   (u_stk * u_gen - disu_stk) * disc, u_stk * u_gen * disc),
  cost_soc = cost_stk,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
dem = define_state(
  utility = u_dem * u_gen * disc,  # utility also need to be discount??
  cost_soc = cost_dem,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
cvd_stk = define_state(
  utility = ifelse(state_time == 1 & model_time > 1, 
                   (u_cvd * u_stk * u_gen - disu_cvd - disu_stk) * disc, 
                   u_cvd * u_stk * u_gen * disc),   # disutility for cvd and stroke was considered to be linear
  cost_soc = cost_cvd_stk,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
dem_cvd = define_state(
  utility = ifelse(state_time == 1 & model_time > 1,
                   (u_dem * u_cvd * u_gen - disu_cvd) * disc,
                   u_dem * u_cvd * u_gen * disc),
  cost_soc = cost_dem_cvd,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
dem_stk = define_state(
  utility = ifelse(state_time == 1 & model_time > 1, 
                   (u_dem * u_stk * u_gen - disu_stk) * disc, 
                   u_dem * u_stk * u_gen * disc),
  cost_soc = cost_dem_stk,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)
dem_cvd_stk = define_state(
  utility = ifelse(state_time == 1 & model_time > 1, 
                   (u_dem * u_cvd * u_stk * u_gen - disu_cvd - disu_stk) * disc, 
                   u_dem * u_cvd * u_stk * u_gen * disc),    # disutility is lineared for cvd and stroke??
  cost_soc = cost_dem_cvd_stk,
  cost_int = cost_pre,
  cost = cost_soc + cost_int
)

dth_cvd = define_state(                         
  utility =  0,
  cost_soc = 0,
  cost_int = 0,
  cost = cost_soc + cost_int,
)
dth_oth = define_state(
  utility =  0,
  cost_soc = 0,
  cost_int = 0,
  cost = cost_soc + cost_int,
)

# Strategies----
## standard care
strat <- define_strategy(
  transition = transmat,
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

#################### Run model ####################
res_mod <- run_model(
  standard = strat,
  prevention = strat,
  parameters = param,
  init = c((1 - 0.05 - 0.06), 0.05, 0.06, 0, 0, 0, 0, 0, 0, 0),  
  cycles = 40,
  state_time_limit = list(
    standard = c(at_risk = 1,      # at_risk state only needs one tunnel.
                 cvd = 2,          # tunnel state
                 stk = 2,
                 dem = 2,
                 cvd_stk = 2,
                 dem_cvd = 2,
                 dem_stk = 2,
                 dem_cvd_stk = 2)
  ),
  cost = cost,
  effect = utility,
  method = 'beginning'
)

res_mod
sum <- summary(res_mod)
View(sum)


sapply(param, class)
str(param)
strat

str(cost)
str(utility)
sapply(cost, class)
sapply(utility, class)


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




#### Process results-----
## Uncertainty & sensitivity analysis --- deterministic and probabilistic sensitivity analyses
# sex- and age-specific 

def_dsa <- define_dsa(
  age_initial,        50,   70,    # initial age of 50 and 70  # May be not necessary? Should keep insistent with FINGER 
  cycle,         10,  20,   30,    # time horizon to age 70, 80 and 90 instead of 100
  # relative risk for dementia CAIDE risk score
  init, c(1,0,0,0,0,0,0,0,0,0),   # no cvd and stroke at baseline
  # combination of age- & sex-specific and time horizon???
  # alternative disease incidence rates
  rr_dth_cvd_hischd, 3.89, 3.89,   # alternative for cvd-specific mortality
  rr_dth_cvd_hisstr, 3.89, 3.89,   
  r,           0.01,  0.07         # discount rates 1% and 7% instead of 3%
     # informal costs for dementia
     # informal costs for cvd
     # informal costs for stroke
)

res_dsa <- run_dsa(res_mod, das=def_dsa)

## define the parameter distributions ???
def_psa <- define_psa(
  
)

















