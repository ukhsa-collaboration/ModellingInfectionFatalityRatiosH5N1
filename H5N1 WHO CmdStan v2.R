############################ Load Libraries ####################################

library(readxl)
library(tidyverse)
library(cmdstanr)
library(posterior)
library(bayesplot)
library(priorsense)
library(binom)
library(bayestestR)
library(coda)
library(patchwork)

# Stan set up
options(mc.cores = parallel::detectCores()) # if running on multicore machine for parallel computing
setwd("~/h5n1")

####################### Read Data ##############################################

# Read in data prepared by Joe Gibson by taking info from the WHO H5N1 cases and deaths tracker (2003-2024)

who_0324 <- read.csv("WHO 2003-2024 Clean Dataset.csv")

unique(who_0324$country) # 24 different countries all over the world


# Read in World Bank Population Data for the countries in the WHO Tracker

pop_data_0324 <- read_excel("TotPop 2003 2024 WHO Tracker Countries.xlsx", sheet = "Data")
pop_data_0324$MeanPop <- as.numeric(round(pop_data_0324$MeanPop, digits = 0))   # Round to integer

pop_data_0324$`Country Name`[pop_data_0324$`Country Name` == "Egypt, Arab Rep."] <- "Egypt"                     # consistency changes
pop_data_0324$`Country Name`[pop_data_0324$`Country Name` == "Turkiye"] <- "Turkey"                             # consistency changes
pop_data_0324$`Country Name`[pop_data_0324$`Country Name` == "United States"] <- "United States of America"     # consistency changes
pop_data_0324$`Country Name`[pop_data_0324$`Country Name` == "Lao PDR"] <- "Lao People's Democratic Republic"   # consistency changes

sum(unique(pop_data_0324$`Country Name`) == unique(who_0324$country))  # Check all countries match now (they do)

pop_data_0324 <- pop_data_0324 %>% 
  select(- c(`Series Name`,`Series Code`, `Country Code`)) 

for (i in 2:(length(names(pop_data_0324))-1)){ # we don't want to rename the mean column so -1
  if (i < 9){
    names(pop_data_0324)[i] <- paste0("200",i+1) # rename
  } else {
    names(pop_data_0324)[i] <- paste0("20",i+1) # rename
  }
}
# Change format of pop size dataset to match format of cases deaths data
pop_data_0324_long <- reshape2::melt(pop_data_0324, id.vars = "Country Name", variable.name = "Year", value.name = "PopSize")

# Join pop size info to the cases deaths tracker data

who_0324$year <- as.factor(who_0324$year) # consistency change to make the join work, note no cases in a few years
who_popsize <- left_join(who_0324, pop_data_0324_long, by = c("country" = "Country Name",
                                                              "year" = "Year"))

############################ Create Clusters  ##################################

# Instead of working with individual countries, we work with clusters.
# Clustering was achieved with hierarchical clustering based on a set of 
# World Development Indicators relevant to characterisation for H5N1 response

# CLUSTER SUBDIVISION v1 (Manhattan + CART + dynamic tree cutting)
# As per clustering paper, outlined in the excel file: CART_Clusters_1 from Mwandida Afuleni

clustered_data <- who_popsize %>% 
  mutate(
    cluster = case_when(country %in% c("Australia", "Canada", "Spain", "United Kingdom", "United States of America") ~ "Cluster0",
                        country %in% c("Bangladesh", "Cambodia", "China", "Djibouti", 
                                       "India", "Indonesia", "Lao People's Democratic Republic", "Myanmar", "Nepal", 
                                       "Nigeria", "Pakistan", "Thailand", "Viet Nam") ~ "Cluster1",
                        country %in% c("Azerbaijan", "Ecuador", "Egypt", "Iraq", "Turkey") ~ "Cluster2",
                        country %in% c("Chile") ~ "Cluster3"))

# Let's save the mapping country to cluster
clustered_data_PreAggregation <- clustered_data

# Let's sort the population size, cases and deaths by cluster rather than by country

clustered_data <- clustered_data %>% 
  group_by(cluster, year) %>% 
  summarise(ClusterPop = sum(PopSize), ClusterCases = sum(cases), ClusterDeaths = sum(deaths))

############################## Crude CFRs ######################################

# Calculate overall CFR
overall_cfr <- sum(clustered_data$ClusterDeaths)/sum(clustered_data$ClusterCases) # 51%

# Calculate CFR by cluster
cluster_cfr <- clustered_data %>%
  group_by(cluster) %>%
  summarise(
    cases = sum(ClusterCases),
    deaths = sum(ClusterDeaths),
    CFR = deaths / cases,
    .groups = "drop")

# Calculate CFR by cluster-year
clusteryear_cfr <- clustered_data %>%
  mutate(cfr = ClusterDeaths/ClusterCases)

# Uncertainty - overall
overall_cfr_int <- binom::binom.confint(sum(clustered_data$ClusterDeaths),
                                        sum(clustered_data$ClusterCases),
                                        conf.level = 0.95, methods = "exact")

# Uncertainty by cluster
clust_cfr_int <- binom::binom.confint(cluster_cfr$deaths, cluster_cfr$cases,
                                      conf.level = 0.95, methods = "exact")

# Uncertainty by cluster year
clustyear_cfr_int <- binom::binom.confint(clusteryear_cfr$ClusterDeaths, 
                                          clusteryear_cfr$ClusterCases,
                                          conf.level = 0.95, methods = "exact")
clustyear_cfr_int$id <- paste(clusteryear_cfr$cluster, "", clusteryear_cfr$year)

# Plot Overall & by Cluster
d_int <- rbind(clust_cfr_int, overall_cfr_int)
d_int$id <- c(cluster_cfr$cluster, "Overall")

p1 <- 
  ggplot(d_int, aes(x = mean, y = id)) +
  geom_vline(xintercept = overall_cfr, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = lower, xmax = upper), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format()) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")

p2 <- ggplot(clustyear_cfr_int, aes(x = mean, y = id)) +
  geom_vline(xintercept = overall_cfr, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = lower, xmax = upper), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format()) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")

# Create composite figure

p1 + p2

############################## Bayesian CFRs ###################################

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
                       shape1 = sum(clustered_data$ClusterDeaths) + 0.5,
                       shape2 = sum(clustered_data$ClusterCases) - sum(clustered_data$ClusterDeaths) + 0.5),
         UB_95 = qbeta(p = 0.975,
                       shape1 = sum(clustered_data$ClusterDeaths) + 0.5,
                       shape2 = sum(clustered_data$ClusterCases) - sum(clustered_data$ClusterDeaths) + 0.5)) %>%
  rename(CFR = overall_cfr)

# by cluster
cluster_cfr <- cluster_cfr %>%
  mutate(LB_95 = qbeta(p = 0.025,
                       shape1 = deaths + 0.5,
                       shape2 = cases - deaths + 0.5),
         UB_95 = qbeta(p = 0.975,
                       shape1 = deaths + 0.5,
                       shape2 = cases - deaths + 0.5))

# Calculate CFR by cluster-year
clusteryear_cfr <- clustered_data %>%
  mutate(cfr = ClusterDeaths/ClusterCases,
         LB_95 = qbeta(p = 0.025,
                       shape1 = ClusterDeaths + 0.5,
                       shape2 = ClusterCases - ClusterDeaths + 0.5),
         UB_95 = qbeta(p = 0.975,
                       shape1 = ClusterDeaths + 0.5,
                       shape2 = ClusterCases - ClusterDeaths + 0.5))
clusteryear_cfr$id <- paste(clusteryear_cfr$cluster, "", clusteryear_cfr$year)

# Plot Overall & by Cluster
d_int <- rbind(cluster_cfr[c("CFR","LB_95","UB_95")], overall_cfr)
d_int$id <- c(cluster_cfr$cluster, "Overall")

p1 <- 
  ggplot(d_int, aes(x = CFR, y = id)) +
  geom_vline(xintercept = overall_cfr$CFR, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = LB_95, xmax = UB_95), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format()) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")

p2 <- ggplot(clusteryear_cfr, aes(x = cfr, y = id)) +
  geom_vline(xintercept = overall_cfr$CFR, linetype = "dashed", linewidth = 0.2) + # WHO
  geom_errorbar(aes(xmin = LB_95, xmax = UB_95), lineend = "butt", width = 0.1, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_x_continuous(labels = scales::percent_format()) +
  xlab("CFR Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none")

# Create composite figure

p1 + p2


############################## Prepare Stan List ###############################

h5n1_data <- list(N = nrow(clustered_data),                                # Number of observations in the dataset
                  C = length(unique(clustered_data$cluster)),              # Number of distinct clusters in the dataset
                  Ye = length(unique(clustered_data$year)),                # Number of distinct years in the dataset
                  cases = clustered_data$ClusterCases,                     # Recorded cases observations by cluster by year
                  deaths = clustered_data$ClusterDeaths,                   # Recorded deaths observations by cluster by year
                  cluster = as.integer(as.factor(clustered_data$cluster)), # Vector of matching cluster per case/death pair row
                  population_size = clustered_data$ClusterPop,             # Vector of pop size  by cluster by year
                  year =as.integer(as.factor(clustered_data$year)))        # Vector of matching year per case/death pair row


############################### Stan Model #####################################

h5n1_mod_file <- file.path("H5N1_model_v2.stan") # find model file
h5n1_mod <- cmdstan_model(h5n1_mod_file) # compile model file

n_warmup = 5000
n_iter = 10000
n_chains = 4

# Fit with CmdStanR "Sample" method - runs NUTS MCMC algorithm

h5n1_model_fit <- h5n1_mod$sample(data = h5n1_data,
                                  seed = 1234,
                                  init = 0.25,
                                  chains = n_chains,
                                  parallel_chains = n_chains,
                                  iter_warmup = n_warmup,
                                  iter_sampling = n_iter,
                                  max_treedepth = 13,
                                  adapt_delta = 0.99,
                                  step_size = 0.01,
                                  diagnostics = c("divergences", "treedepth", "ebfmi"))

h5n1_mod_summary <- h5n1_model_fit$summary() # Use 'posterior' package for summaries

h5n1_model_draws <- h5n1_model_fit$draws()        # Get posterior draws
h5n1_model_draws <- as_draws_df(h5n1_model_draws) # Convert to data frame

############################## Routine Checks ##################################

h5n1_model_fit$diagnostic_summary() # check sampling diagnostics

rhats <- h5n1_model_fit$summary(NULL, "rhat") # check to see if Rhat is pathological

names(h5n1_model_draws) # check column indexes of parameters

traces_h5n1 <- list()   # empty list to save trace plots
autocorr_h5n1 <- list() # empty list to save autocorrelation plots

color_scheme_set("mix-brightblue-gray")

traces_h5n1[[1]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[3]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (IFR)
traces_h5n1[[2]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[2]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (InfectionProb)
traces_h5n1[[3]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(4,8:17)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (alphas and betas std)
traces_h5n1[[4]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(18:39)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (gammas 1)
traces_h5n1[[5]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(40:61)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (gammas 2)
traces_h5n1[[6]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(62:100)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (infections)
traces_h5n1[[7]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(101:139,6)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (mu cases and phi cases)
traces_h5n1[[8]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(140:178,7)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (mu deaths and phi deaths)
traces_h5n1[[9]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(179:217)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (reporting prob cases)
traces_h5n1[[10]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(218:256)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (reporting prob deaths)
traces_h5n1[[11]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(257:295)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (true deaths)
traces_h5n1[[12]] <- mcmc_trace(h5n1_model_draws, pars = names(h5n1_model_draws)[c(296:345)]) + 
  xlab("Post-warmup iteration") # check convergence diagnostics (beta and gammas cases and deaths)

# Loop through the plots and save them all as PNG

for (i in seq_along(traces_h5n1)) {
  filename <- paste0("traces_h5n1_2_", i, ".png")
  # Save using ggsave
  ggsave(filename, plot = traces_h5n1[[i]], bg = "white", width = 20, height = 15, units = "in", dpi = 300)
}

autocorr_h5n1[[1]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[3], lags = 10) # autocorrelation true ifr
autocorr_h5n1[[2]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[2], lags = 10)  # autocorrelation infection prob
autocorr_h5n1[[3]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[c(4,8:17)], lags = 10)  # autocorrelation alphas and betas std
autocorr_h5n1[[4]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[18:35], lags = 10) # autocorrelation gammas
autocorr_h5n1[[5]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[36:49], lags = 10) # autocorrelation gammas
autocorr_h5n1[[6]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[50:61], lags = 10) # autocorrelation gammas
autocorr_h5n1[[7]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[62:75], lags = 10) # autocorrelation infections
autocorr_h5n1[[8]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[76:88], lags = 10) # autocorrelation infections
autocorr_h5n1[[9]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[89:100], lags = 10) # autocorrelation infections
autocorr_h5n1[[10]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[c(6,101:110)], lags = 10) # autocorrelation mu and phi cases
autocorr_h5n1[[11]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[111:125], lags = 10) # autocorrelation mu and phi cases
autocorr_h5n1[[12]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[126:139], lags = 10) # autocorrelation mu and phi cases
autocorr_h5n1[[13]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[c(7,140:150)], lags = 10) # autocorrelation mu deaths and phi deaths
autocorr_h5n1[[14]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[151:164], lags = 10) # autocorrelation mu deaths and phi deaths
autocorr_h5n1[[15]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[165:178], lags = 10) # autocorrelation mu deaths and phi deaths
autocorr_h5n1[[16]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[179:193], lags = 10) # autocorrelation reporting prob cases
autocorr_h5n1[[17]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[194:210], lags = 10) # autocorrelation reporting prob cases
autocorr_h5n1[[18]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[211:217], lags = 10) # autocorrelation reporting prob cases
autocorr_h5n1[[19]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[218:230], lags = 10) # autocorrelation reporting prob deaths
autocorr_h5n1[[20]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[231:243], lags = 10) # autocorrelation reporting prob deaths
autocorr_h5n1[[21]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[244:256], lags = 10) # autocorrelation reporting prob deaths
autocorr_h5n1[[22]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[257:270], lags = 10) # autocorrelation true deaths
autocorr_h5n1[[23]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[271:282], lags = 10) # autocorrelation true deaths
autocorr_h5n1[[24]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[283:295], lags = 10) # autocorrelation true deaths
autocorr_h5n1[[25]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[296:310], lags = 10) # autocorrelation beta and gammas cases and deaths
autocorr_h5n1[[26]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[311:325], lags = 10) # autocorrelation beta and gammas cases and deaths
autocorr_h5n1[[27]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[326:338], lags = 10) # autocorrelation beta and gammas cases and deaths
autocorr_h5n1[[28]] <- mcmc_acf(h5n1_model_draws, pars = names(h5n1_model_draws)[339:345], lags = 10) # autocorrelation beta and gammas cases and deaths

for (i in seq_along(autocorr_h5n1)) {
  filename <- paste0("autocorr_h5n1_2_", i, ".png")
  # Save using ggsave
  ggsave(filename, plot = autocorr_h5n1[[i]], bg = "white", width = 20, height = 15, units = "in", dpi = 300)
}

color_scheme_set("blue")
mcmc_nuts_energy(nuts_params(h5n1_model_fit), bins = 50) # check energy, https://arxiv.org/pdf/1701.02434 
ggsave("h5n1 energy 2.png")

# Geweke Plots
h5n1_iter_mcmc <- as_mcmc.list(h5n1_model_fit) # convert CmdStanMCMC to MCMC list obj
geweke.plot(h5n1_iter_mcmc, frac1 = 0.50, frac2 = 0.50, ask = FALSE)   # mostly behave well

########################### Display Key Results ################################

param <- names(h5n1_model_draws) # check column indexes of parameters

color_scheme_set(scheme = "blue")

# Use 'bayesplot' package for histograms
mcmc_hist(h5n1_model_fit$draws("true_ifr"), bins = 20)
ggsave("h5n1_true_ifr_hist_2.png", width = 20, height = 15, units = "in", dpi = 300)

# True IFR
quantile(h5n1_model_fit$draws("true_ifr"), probs = c(0.025,0.50,0.975), digits = 2)
true_ifr_wide <- as.data.frame(h5n1_model_fit$draws("true_ifr"))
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
           ymin=0, ymax=1.65, alpha=.6, fill='darkgray') + # shade credible interval HDI
  scale_x_continuous(breaks = seq(0,1,0.1), labels = scales::percent_format()) +
  geom_density(aes(x=`True IFR`), alpha=0.5) +
  geom_density(aes(x=`True IFR`), colour = "#1D57A5", fill = "#1D57A5", alpha=0.8) +
  geom_vline(xintercept = median(true_ifr_long$`True IFR`), linetype = "longdash") +  # median line
  geom_vline(xintercept = true_ifr_hdi$CI_low, linetype = "dotted") + # LB line HD CrI
  geom_vline(xintercept = true_ifr_hdi$CI_high, linetype = "dotted") + # UB line HD CrI
  theme_minimal() +
  xlab("IFR Estimate") +
  theme(axis.text.y=element_blank(),
        axis.ticks.y=element_blank(),
        legend.position = "none")

ggsave("TrueIFR_test.png")

# Cluster Random Effect Coefficients
# Cases
mcmc_intervals(h5n1_model_fit$draws("beta_cases")) # equi-tailed
beta_cases_hdi_95 <- ci(h5n1_model_fit$draws("beta_cases"), method = "HDI", ci = 0.95)
beta_cases_hdi_50 <- ci(h5n1_model_fit$draws("beta_cases"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[296:299],
                         prob_outer = 0.95)
d <- inner_join(d, beta_cases_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, beta_cases_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("beta cases", 1:length(unique(clustered_data$cluster)))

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
mcmc_intervals(h5n1_model_fit$draws("beta_deaths"))
beta_deaths_hdi_95 <- ci(h5n1_model_fit$draws("beta_deaths"), method = "HDI", ci = 0.95)
beta_deaths_hdi_50 <- ci(h5n1_model_fit$draws("beta_deaths"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[300:303],
                         prob_outer = 0.95)

d <- inner_join(d, beta_deaths_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, beta_deaths_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("beta deaths", 1:length(unique(clustered_data$cluster)))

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


# Year Random Effect Coefficients
# Cases
mcmc_intervals(h5n1_model_fit$draws("gamma_cases"))
gamma_cases_hdi_95 <- ci(h5n1_model_fit$draws("gamma_cases"), method = "HDI", ci = 0.95)
gamma_cases_hdi_50 <- ci(h5n1_model_fit$draws("gamma_cases"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[304:324],
                         prob_outer = 0.95)

d <- inner_join(d, gamma_cases_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, gamma_cases_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("gamma cases", 1:length(unique(clustered_data$year)))

p1 <-
  ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  xlab("Year Random Effect Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Deaths
mcmc_intervals(h5n1_model_fit$draws("gamma_deaths"))
gamma_deaths_hdi_95 <- ci(h5n1_model_fit$draws("gamma_deaths"), method = "HDI", ci = 0.95)
gamma_deaths_hdi_50 <- ci(h5n1_model_fit$draws("gamma_deaths"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[325:345],
                         prob_outer = 0.95)

d <- inner_join(d, gamma_deaths_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, gamma_deaths_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("gamma deaths", 1:length(unique(clustered_data$year)))

p2 <- 
  ggplot(d, aes(x = m, y = parameter)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.2) +
  geom_errorbar(aes(xmin = CI_low.x, xmax = CI_high.x), lineend = "butt", width = 0.1, orientation = "y") +
  geom_errorbar(aes(xmin = CI_low.y, xmax = CI_high.y), lineend = "butt", width = 0.1, linewidth = 2, orientation = "y") +
  geom_point(size = 3, colour = "black", fill = "white", shape=21) +
  scale_y_discrete(label = labels) +
  xlab("Year Random Effect Estimate") +
  ylab("") +
  theme_minimal() +
  theme(legend.position = "none") 

# Combine
p1 + p2

# Reporting probabilities
# Cases
mcmc_intervals(h5n1_model_fit$draws("p_report_cases"))
p_report_cases_hdi_95 <- ci(h5n1_model_fit$draws("p_report_cases"), method = "HDI", ci = 0.95)
p_report_cases_hdi_50 <- ci(h5n1_model_fit$draws("p_report_cases"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[179:217],
                         prob_outer = 0.95)

d <- inner_join(d, p_report_cases_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, p_report_cases_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("p report cases", 1:nrow(clustered_data))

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
mcmc_intervals(h5n1_model_fit$draws("p_report_deaths"))
p_report_deaths_hdi_95 <- ci(h5n1_model_fit$draws("p_report_deaths"), method = "HDI", ci = 0.95)
p_report_deaths_hdi_50 <- ci(h5n1_model_fit$draws("p_report_deaths"), method = "HDI", ci = 0.50)

# Customise mcmc intervals to HDI
d <- mcmc_intervals_data(h5n1_model_fit$draws(format = "array"), 
                         pars = param[218:256],
                         prob_outer = 0.95)

d <- inner_join(d, p_report_deaths_hdi_95, by = c("parameter"="Parameter"))
d <- inner_join(d, p_report_deaths_hdi_50, by = c("parameter"="Parameter"))
labels <- paste("p report deaths", 1:nrow(clustered_data))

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


########################### Posterior Predictive ###############################

cases_rep <- h5n1_model_fit$draws("cases_rep", format = "draws_matrix") # workaround CmdStan output Env
dim(cases_rep)
# note that each row is a sample (predicted set of obs for each line in the dataset)

rep_select <- sample(1:40000, 1000, replace = FALSE) # sample IDs of random iterations to plot
graph_cases <- ppc_dens_overlay(y =clustered_data$ClusterCases, yrep = cases_rep[rep_select,]) + xlim(c(0,1.5e3))
ggsave("PostPredCases_Density_H5N1_2.png", plot = graph_cases, dpi = 300, bg = "white")

rep_select_hist <- sample(1:40000, 10, replace = FALSE) # sample IDs of random iterations to plot
ppc_hist(clustered_data$ClusterCases, cases_rep[rep_select, ], binwidth = 10)

deaths_rep <- h5n1_model_fit$draws("deaths_rep", format = "draws_matrix") # workaround CmdStan output Env
dim(deaths_rep)

graph_deaths <- ppc_dens_overlay(y = clustered_data$ClusterDeaths, yrep = deaths_rep[rep_select,]) + xlim(c(0,100))
ggsave("PostPredDeaths_Density_H5N1_2.png", plot = graph_deaths, dpi = 300, bg = "white")

rep_select_hist <- sample(1:40000, 10, replace = FALSE) # sample IDs of random iterations to plot
ppc_hist(clustered_data$ClusterDeaths, deaths_rep[rep_select,], binwidth = 10)

########################## Sensitivity to Priors ###############################

# Check documentation of function
# https://n-kall.github.io/priorsense/reference/powerscale-sensitivity.html 

h5n1_sens <-powerscale_sensitivity(h5n1_model_fit,
                                   div_measure = "cjs_dist",
                                   component = c("prior", "likelihood"),
                                   sensitivity_threshold = 0.05,
                                   moment_match = FALSE,
                                   k_threshold = 0.5,
                                   transform = NULL,
                                   prediction = NULL)

View(h5n1_sens)

h5n1_sens <- h5n1_sens %>% filter(diagnosis != "-")

powerscale_plot_dens(h5n1_model_fit, variable = h5n1_sens$variable[1]) # true ifr 
# all the ones that need checking are in Supplementary

