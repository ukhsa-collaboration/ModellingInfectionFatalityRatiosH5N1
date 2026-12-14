#################################################################
# This script is needed to prepare COVID data and              #
# run model v1.1 or above                                       #
# RULES: playing as if it was February 2020                     #
#                                                               # 
#  Author: Leonardo Gada                                        #   
#                                                               # 
################################################################


############################ Load Libraries ####################################

library(readxl)
library(tidyverse)
library(cmdstanr)
library(posterior)
library(bayesplot)
library(priorsense)
library(binom)
library(bayestestR)
library(patchwork)
library(coda)

# Stan set up
options(mc.cores = parallel::detectCores()) # if running on multicore machine for parallel computing
setwd("~/h5n1")

############################# Load dataset #####################################

confirmed_cases <- read_excel("time_series_covid19_confirmed_global.xls")

confirmed_deaths <- read_excel("time_series_covid19_deaths_global.xls")

cluster_lookup <- read_excel("CART_Clusters_1.xlsx", sheet = "Sheet2")

pop_data_2019 <- read_excel("All Countries Population 2019.xlsx", sheet = "Data")

pop_data_2019 <- pop_data_2019 %>% select(`Country Name`, `2019 [YR2019]`) # keep only what we need
pop_data_2019$`2019 [YR2019]` <- as.integer(pop_data_2019$`2019 [YR2019]`) # make into integer or it gives issues later

# We want to take only up to end of February 2020, before measures in place


########################### Clean dataset ######################################

# The data is cumulative, so we take the column at end of February (29/02/2020)

EndOfFeb_Cases <- confirmed_cases %>% 
  select(`Country/Region`,`2/29/20`)%>%
  group_by(`Country/Region`) %>%
  summarise(TotCases = sum(`2/29/20`))

EndOfFeb_Deaths <- confirmed_deaths %>% 
  select(`Country/Region`,`2/29/20`)%>%
  group_by(`Country/Region`) %>%
  summarise(TotDeaths = sum(`2/29/20`))

# Removing non-country entities 

EndOfFeb_Cases <- EndOfFeb_Cases %>%
  filter(!(`Country/Region` %in% c("Diamond Princess", "MS Zaandam", 
                                   "Winter Olympics 2022", "Summer Olympics 2020",
                                   "Holy See", "Antarctica")))

EndOfFeb_Deaths <- EndOfFeb_Deaths %>%
  filter(!(`Country/Region` %in% c("Diamond Princess", "MS Zaandam", 
                                   "Winter Olympics 2022", "Summer Olympics 2020",
                                   "Holy See", "Antarctica")))

# Join

EoFeb_Cases_Deaths <- left_join(EndOfFeb_Cases, EndOfFeb_Deaths, by = "Country/Region")


############################ Cluster Grouping ##################################

# Sort out naming inconsistencies

EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Bahamas"] <- "Bahamas, The"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Brunei"] <- "Brunei Darussalam"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Burma"] <- "Myanmar"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Congo (Brazzaville)"] <- "Congo, Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Congo (Kinshasa)"] <- "Congo, Dem. Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Egypt"] <- "Egypt, Arab Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Gambia"] <- "Gambia, The"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Iran"] <- "Iran, Islamic Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Korea, North"] <- "Korea, Dem. People's Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Korea, South"] <- "Korea, Rep."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Kyrgyzstan"] <- "Kyrgyz Republic"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Laos"] <- "Lao PDR"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Micronesia"] <- "Micronesia, Fed. Sts."
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Russia"] <- "Russian Federation"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Saint Kitts and Nevis"] <- "St. Kitts and Nevis"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Saint Lucia"] <- "St. Lucia"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Saint Vincent and the Grenadines"] <- "St. Vincent and the Grenadines"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Slovakia"] <- "Slovak Republic"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Syria"] <- "Syrian Arab Republic"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Taiwan*"] <- "China"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Turkey"] <- "Turkiye"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "US"] <- "United States"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Venezuela"] <- "Venezuela, RB"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Vietnam"] <- "Viet Nam"
EoFeb_Cases_Deaths$`Country/Region`[EoFeb_Cases_Deaths$`Country/Region` == "Yemen"] <- "Yemen, Rep."

# Join to add population data from 2020

EoFeb_Cases_Deaths <- left_join(EoFeb_Cases_Deaths, pop_data_2019, by = c("Country/Region" = "Country Name"))

# Join to add cluster memberships

EoFeb_Cases_Deaths_Clust <- left_join(EoFeb_Cases_Deaths, cluster_lookup, by = c("Country/Region" = "Country"))
EoFeb_Cases_Deaths_Clust <- EoFeb_Cases_Deaths_Clust %>% filter(TotCases > 0) # if we decide to use the tot pop as all countries you can remove this line

# Group by cluster 

covid_stan_data <- EoFeb_Cases_Deaths_Clust %>%
  filter(is.na(Cluster) == FALSE) %>% 
  select(Cluster, TotCases, TotDeaths,`2019 [YR2019]`) %>%
  group_by(Cluster) %>%
  summarise(TotClustCases = sum(TotCases), TotClustDeaths = sum(TotDeaths), TotClustPop = sum(`2019 [YR2019]`))

# Add fake year variable to make it fit the stan model structure

covid_stan_data$year <- 1

############################## Crude CFRs ######################################

# Calculate overall CFR
overall_cfr <- sum(covid_stan_data$TotClustDeaths)/sum(covid_stan_data$TotClustCases) # 3.4%

# Calculate CFR by cluster
cluster_cfr <- covid_stan_data %>%
  mutate(cfr = TotClustDeaths/TotClustCases)

# Uncertainty - overall
overall_cfr_int <- binom::binom.confint(sum(covid_stan_data$TotClustDeaths),
                                        sum(covid_stan_data$TotClustCases),
                                        conf.level = 0.95, methods = "exact")

# Uncertainty by cluster
clust_cfr_int <- binom::binom.confint(cluster_cfr$TotClustDeaths, 
                                      cluster_cfr$TotClustCases,
                                      conf.level = 0.95, methods = "exact")

# Plot Overall & by Cluster
d_int <- rbind(clust_cfr_int, overall_cfr_int)
d_int$id <- c(paste("Cluster", "", cluster_cfr$Cluster), "Overall")


ggplot(d_int, aes(x = mean, y = id)) +
  geom_vline(xintercept = overall_cfr, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = lower, xmax = upper), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 2, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format()) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")

############################# Bayesian CFRs ####################################
# Assuming:
# - Deaths as "successes" of N trials
# - Cases as the "trials"
# D is a Binomial such that avg p = D/N

# Using Jeffreys prior (given some countries have small counts or no deaths)
# For Binomial it's the Beta(0.5,0.5) that leads to a posterior such that
# The 95% CrI has bounds [2.5% quantile of Beta(D + 0.5, N - D + 0.5), 97.5% quantile of Beta(D + 0.5, N - D + 0.5)]

# Hence, for overall CFR
overall_cfr <- as.data.frame(overall_cfr) %>%
  mutate(LB_95 = qbeta(p = 0.025,
                       shape1 = sum(covid_stan_data$TotClustDeaths) + 0.5,
                       shape2 = sum(covid_stan_data$TotClustCases) - sum(covid_stan_data$TotClustDeaths) + 0.5),
         UB_95 = qbeta(p = 0.975,
                       shape1 = sum(covid_stan_data$TotClustDeaths) + 0.5,
                       shape2 = sum(covid_stan_data$TotClustCases) - sum(covid_stan_data$TotClustDeaths) + 0.5))

# by cluster
cluster_cfr <- cluster_cfr %>%
  mutate(LB_95 = qbeta(p = 0.025,
                       shape1 = TotClustDeaths + 0.5,
                       shape2 = TotClustCases - TotClustDeaths + 0.5),
         UB_95 = qbeta(p = 0.975,
                       shape1 = TotClustDeaths + 0.5,
                       shape2 = TotClustCases - TotClustDeaths + 0.5)) %>%
  rename(CFR = cfr)

# Plot Overall & by Cluster
d_int <- rbind(cluster_cfr[c("CFR","LB_95","UB_95")], overall_cfr)
d_int$id <- c(paste("Cluster", "", cluster_cfr$Cluster), "Overall")

ggplot(d_int, aes(x = CFR, y = id)) +
  geom_vline(xintercept = overall_cfr$CFR, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = LB_95, xmax = UB_95), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 2, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format(), limits = c(0,0.08)) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")


############################ Prepare Stan Input ################################

covid_list <- list(
  N = nrow(covid_stan_data),                                # Number of observations
  C = length(unique(covid_stan_data$Cluster)),              # Number of clusters
  cases = covid_stan_data$TotClustCases,                    # Observed cases by cluster
  deaths = covid_stan_data$TotClustDeaths,                  # Observed deaths by cluster
  cluster = as.integer(as.factor(covid_stan_data$Cluster)), # Grouping variable, encoding which cluster the observation comes from
  population_size = covid_stan_data$TotClustPop             # Number of people by cluster
)


############################### Stan Model #####################################

covid_mod_file <- file.path("covid_model_v2.stan") # find model file
covid_mod <- cmdstan_model(covid_mod_file) # compile model file

n_warmup = 5000
n_iter = 10000
n_chains = 4

# Fit with CmdStanR "Sample" method - runs NUTS MCMC algorithm

covid_model_fit <- covid_mod$sample(data = covid_list,
                                    seed = 123,
                                    init = 0,
                                    chains = n_chains,
                                    parallel_chains = n_chains,
                                    iter_warmup = n_warmup,
                                    iter_sampling = n_iter,
                                    max_treedepth = 13,
                                    adapt_delta = 0.99,
                                    step_size = 0.01,
                                    diagnostics = c("divergences", "treedepth", "ebfmi"))

covid_model_summary <- covid_model_fit$summary() # Use 'posterior' package for summaries

covid_model_draws <- covid_model_fit$draws()        # Get posterior draws
covid_model_draws <- as_draws_df(covid_model_draws) # Convert to data frame

############################## Routine Checks ##################################

covid_model_fit$diagnostic_summary() # check sampling diagnostics

rhats <- covid_model_fit$summary(NULL, "rhat") # check to see if Rhat is pathological

names(covid_model_draws) # check column indexes of parameters

traces <- list() # set empty list to save trace plots
acf <- list()    # set empty list to save autocorrelation plots

color_scheme_set("mix-brightblue-gray")
traces[[1]] <- mcmc_trace(covid_model_draws, pars = names(covid_model_draws)[c(2,18:21)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (Infections and InfProb)
traces[[2]] <- mcmc_trace(covid_model_draws, pars = names(covid_model_draws)[3]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (IFR)
traces[[3]] <- mcmc_trace(covid_model_draws, pars = names(covid_model_draws)[c(4,5,42:49)]) +
  xlab("Post-warmup iteration") # check convergence diagnostics (alphas and betas)
traces[[4]] <- mcmc_trace(covid_model_draws, pars = names(covid_model_draws)[c(22:29,6,7)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (MUs and PHIs)
traces[[5]] <- mcmc_trace(covid_model_draws, pars = names(covid_model_draws)[30:41]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (ReportingProbs, true deaths)

# Loop through the plots and save them all as PNG
for (i in seq_along(traces)) {
  filename <- paste0("traces_covid_2_", i, ".png")
  # Save using ggsave
  ggsave(filename, plot = traces[[i]], bg = "white", width = 20, height = 15, units = "in", dpi = 300)
}

acf[[1]] <- mcmc_acf(covid_model_draws, pars = names(covid_model_draws)[c(2,18:21)], lags = 15)
acf[[2]] <- mcmc_acf(covid_model_draws, pars = names(covid_model_draws)[c(3)], lags = 15)
acf[[3]] <- mcmc_acf(covid_model_draws, pars = names(covid_model_draws)[c(4,5,42:49)], lags = 15)
acf[[4]] <- mcmc_acf(covid_model_draws, pars = names(covid_model_draws)[c(22:29,6,7)], lags = 15)
acf[[5]] <- mcmc_acf(covid_model_draws, pars = names(covid_model_draws)[30:41], lags = 15)

# Loop through the plots and save them all as PNG
for (i in seq_along(acf)) {
  filename <- paste0("autocorr_covid_2_", i, ".png")
  # Save using ggsave
  ggsave(filename, plot = acf[[i]], bg = "white", width = 20, height = 15, units = "in", dpi = 300)
}

color_scheme_set("blue")
mcmc_nuts_energy(nuts_params(covid_model_fit), bins = 20) # check energy
ggsave("covid_energy_2.png")

# Geweke Plots
covid_iter_mcmc <- as_mcmc.list(covid_model_fit) # convert CmdStanMCMC to MCMC list obj
geweke.plot(covid_iter_mcmc, frac1 = 0.50, frac2 = 0.50, ask = TRUE)   # mostly behave well

########################### Display Key Results ################################

param <- names(covid_model_draws) # check column indexes of parameters

color_scheme_set(scheme = "blue")

# Use 'bayesplot' package for histograms
mcmc_hist(covid_model_fit$draws("true_ifr"), bins = 20)
ggsave("covid_true_ifr_hist_2.png", width = 20, height = 15, units = "in", dpi = 300)

# True IFR
quantile(covid_model_fit$draws("true_ifr"), probs = c(0.025,0.50,0.975), digits = 2)
true_ifr_wide <- as.data.frame(covid_model_fit$draws("true_ifr"))
names(true_ifr_wide) <- c("Chain 1", "Chain 2", "Chain 3", "Chain 4")

true_ifr_long <- reshape2::melt(true_ifr_wide,
                                variable.name = "Chain",
                                value.name = "True IFR")

true_ifr_hdi <- ci(true_ifr_long$`True IFR`, method = "HDI")

# Plot IFR - with high density intervals
ggplot(true_ifr_long) +
  annotate('rect', 
           xmin=true_ifr_hdi$CI_low, 
           xmax=true_ifr_hdi$CI_high, 
           ymin=0, ymax=33, alpha=.6, fill='darkgray') + # shade credible interval HDI
  scale_x_continuous(breaks = seq(0,1,0.05), labels = scales::percent_format()) +
  geom_density(aes(x=`True IFR`), alpha=0.5) +
  geom_density(aes(x=`True IFR`), colour = "#1D57A5", fill = "#1D57A5", alpha=0.8) +
  geom_vline(xintercept = median(true_ifr_long$`True IFR`), linetype = "longdash") +  # median line
  geom_vline(xintercept = true_ifr_hdi$CI_low, linetype = "dotted") + # LB line HD CrI
  geom_vline(xintercept = true_ifr_hdi$CI_high, linetype = "dotted") + # UB line HD CrI
  theme_minimal() +
  theme(axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        legend.position = "none")

ggsave("TrueIFR_Dist_Covid.png")

# Cluster Random Effect Coefficients
# Cases
mcmc_intervals(covid_model_fit$draws("beta_cases")) # equi-tailed
beta_cases_hdi_95 <- ci(covid_model_fit$draws("beta_cases"), method = "HDI", ci = 0.95)
beta_cases_hdi_50 <- ci(covid_model_fit$draws("beta_cases"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(covid_model_fit$draws(format = "array"), 
                         pars = param[42:45],
                         prob_outer = 0.95)
d <- inner_join(d, beta_cases_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, beta_cases_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("beta cases", 1:nrow(covid_stan_data))

p1 <- 
  ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  xlab("Cluster Random Effect Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Deaths
mcmc_intervals(covid_model_fit$draws("beta_deaths"))
beta_deaths_hdi_95 <- ci(covid_model_fit$draws("beta_deaths"), method = "HDI", ci = 0.95)
beta_deaths_hdi_50 <- ci(covid_model_fit$draws("beta_deaths"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(covid_model_fit$draws(format = "array"), 
                         pars = param[46:49],
                         prob_outer = 0.95)

d <- inner_join(d, beta_deaths_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, beta_deaths_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("beta deaths", 1:nrow(covid_stan_data))

p2 <-
ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  xlab("Cluster Random Effect Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Combine
p1 + p2

# Reporting probabilities
# Cases
mcmc_intervals(covid_model_fit$draws("p_report_cases"))
p_report_cases_hdi_95 <- ci(covid_model_fit$draws("p_report_cases"), method = "HDI", ci = 0.95)
p_report_cases_hdi_50 <- ci(covid_model_fit$draws("p_report_cases"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(covid_model_fit$draws(format = "array"), 
                         pars = param[30:33],
                         prob_outer = 0.95)

d <- inner_join(d, p_report_cases_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, p_report_cases_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("p report cases", 1:nrow(covid_stan_data))

p1 <-
  ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 1.5, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  scale_x_continuous(breaks = seq(0,1,0.25), limits = c(0,1), labels = scales::percent_format()) +
  xlab("Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Deaths
mcmc_intervals(covid_model_fit$draws("p_report_deaths"))
p_report_deaths_hdi_95 <- ci(covid_model_fit$draws("p_report_deaths"), method = "HDI", ci = 0.95)
p_report_deaths_hdi_50 <- ci(covid_model_fit$draws("p_report_deaths"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(covid_model_fit$draws(format = "array"), 
                         pars = param[34:37],
                         prob_outer = 0.95)

d <- inner_join(d, p_report_deaths_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, p_report_deaths_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("p report deaths", 1:nrow(covid_stan_data))

p2 <-
  ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 1.5, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  scale_x_continuous(breaks = seq(0,1,0.25), limits = c(0,1), labels = scales::percent_format()) +
  xlab("Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Combine
p1 + p2


########################### Posterior Predictive ###############################

cases_rep <- covid_model_fit$draws("cases_rep", format = "draws_matrix") # workaround CmdStan output Env
dim(cases_rep)
# note that each row is a sample (predicted set of obs for each line in the dataset)

rep_select <- sample(1:40000, 1000, replace = FALSE) # sample IDs of random iterations to plot
graph_cases <- ppc_dens_overlay(y = covid_stan_data$TotClustCases, yrep = cases_rep[rep_select,]) + xlim(c(0,1.5e3))
ggsave("PostPredCases_Density_COVID_2.png", plot = graph_cases, dpi = 300, bg = "white")

rep_select_hist <- sample(1:40000, 10, replace = FALSE) # sample IDs of random iterations to plot
ppc_hist(covid_stan_data$TotClustCases, cases_rep[rep_select, ], binwidth = 10)

deaths_rep <- covid_model_fit$draws("deaths_rep", format = "draws_matrix") # workaround CmdStan output Env
dim(deaths_rep)

graph_deaths <- ppc_dens_overlay(y = covid_stan_data$TotClustDeaths, yrep = deaths_rep[rep_select,]) + xlim(c(0,100))
ggsave("PostPredDeaths_Density_COVID_2.png", plot = graph_deaths, dpi = 300, bg = "white")

rep_select_hist <- sample(1:40000, 10, replace = FALSE) # sample IDs of random iterations to plot
ppc_hist(covid_stan_data$TotClustDeaths, deaths_rep[rep_select,], binwidth = 10)

########################## Sensitivity to Priors ###############################

# Check documentation of function
# https://n-kall.github.io/priorsense/reference/powerscale-sensitivity.html 

covid_sens <-powerscale_sensitivity(covid_model_fit,
                                   div_measure = "cjs_dist",
                                   component = c("prior", "likelihood"),
                                   sensitivity_threshold = 0.05,
                                   moment_match = FALSE,
                                   k_threshold = 0.5,
                                   transform = NULL,
                                   prediction = NULL)

View(covid_sens)

covid_sens <- covid_sens %>% filter(diagnosis != "-")

powerscale_plot_dens(covid_model_fit, variable = covid_sens$variable[1])
powerscale_plot_dens(covid_model_fit, variable = covid_sens$variable[2:5])
powerscale_plot_dens(covid_model_fit, variable = covid_sens$variable[6:9])
powerscale_plot_dens(covid_model_fit, variable = covid_sens$variable[10:13])
powerscale_plot_dens(covid_model_fit, variable = covid_sens$variable[14:17])
