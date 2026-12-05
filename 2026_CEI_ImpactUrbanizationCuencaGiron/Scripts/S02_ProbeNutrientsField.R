###############################################################################
# Script developed for the analysis of the data associated with all eight field 
# campaigns to assess the combined impact of urbanisation (and drought) on the 
# physicochemical conditions in the river.
# 
# Contact: Wout Van Echelpoel - Last update: 10/2026
###############################################################################

#### PART 0: Setting up -------------------------------------------------------
#### Section 1: Identify packages --------------------------------------------
# install.packages('dplyr') # To work with pipes
# install.packages('tidyr') # To reshape dataframes
# install.packages('ggplot2') # To create plots
# install.packages('ggpubr') # To bring several ggplots together
# install.packages('corrplot') # To plot correlations
# install.packages('lme4') # To perform mixed-effect modelling
# install.packages('lmerTest') # To assess mixed-effect models
# install.packages('emmeans') # To derive specific influence from LMEM
# install.packages('geomtextpath') # To generate arrows for PCA-plot
# install.packages('leaflet') # To generate spatial view on map

#### Section 2: Load libraries ------------------------------------------------
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(corrplot)
library(lme4)
library(lmerTest)
library(emmeans)
library(geomtextpath)
library(leaflet)

#### Section 3: Specify folder environment ------------------------------------
# Add Figure folder and specify paths
if (!dir.exists('Figures')) dir.create('Figures')
s.data <- './Data/'
s.figs <- './Figures/'

#### Section 4: Define specific functions -------------------------------------
# Function for equal number of breaks in faceted plots
equal_breaks <- function(n = 3, s = 0.05, ...){
  function(x){
    # Rescaling
    d <- s * diff(range(x)) / (1 + 2 * s)
    round(seq(min(x) + d, max(x) - d, length = n), 2)
  }
}

#### Section 5: (De)activate output -------------------------------------------
b.save <- T

#### PART 1: Load data and link information -----------------------------------
#### Section 1: Load location info --------------------------------------------
# Load data
df.loc <- read.table(paste0(s.data, 'D_Locations.txt'), header = T, 
                     sep = '\t', check.names = F)

# Create map for visualising locations
leaflet(unique(df.loc[, c('Latitude', 'Longitude')])) %>%
  addTiles() %>%
  addCircles()

#### Section 2: Load probe data -----------------------------------------------
# Load data
df.prb <- read.table(paste0(s.data, 'D_InSitu.txt'), header = T, 
                     sep = '\t', check.names = F)

# Remove strange values
df.prb[df.prb$Code == 'UC2_T1', 'DO'] <- NA
df.prb[df.prb$Code == 'UC2_T1', 'DOsat'] <- NA

#### Section 3: Load nutrient data --------------------------------------------
# Load data
df.nut <- read.table(paste0(s.data, 'D_Nutrients.txt'), header = T, 
                     sep = '\t', check.names = F)

# Select variables
df.nut <- df.nut[, c('Code', 'TOC', 'NO3-N_AVG', 'NO2-N_AVG', 'NH4-N_AVG', 'PO4-P_AVG')]

# Merge with probe data
df.dat <- merge(df.prb, df.nut)

#### Section 4: Save data and graphs ------------------------------------------
if (b.save) {
  # Data
  write.table(df.dat, file = paste0(s.data, 'D_DataMerged.txt'), 
              row.names = F, sep = '\t')
}

#### Section 5: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs', 'equal_breaks')))

#### PART 2: Check homogeneity UC3 --------------------------------------------
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_DataMerged.txt'), header = T, 
                     sep = '\t', stringsAsFactors = F, check.names = F)

# Select subset and add grouping
df.dat <- df.dat %>%
  filter(grepl('UC3', Code)) %>%
  select(-DOsat) %>% 
  mutate(Group = c(1, 1, 1, 1, 2, 2, 2, 2))

# Load info on variables
df.varUnits <- read.table(paste0(s.data, 'D_VarUnits.txt'), header = T,
                          sep = '\t', check.names = F)
df.varUnits$Unit <- gsub('oC', '°C', df.varUnits$Unit)
df.varUnits$VarUnit <- paste0(df.varUnits$Full, ' [', df.varUnits$Unit, ']')

#### Section 2: Non-parametric tests ------------------------------------------
# Hypothesis: There is no significant difference in the water quality observed
# in the first location during the first sampling year (T1-T4) and the second 
# location during the second sampling year (T5-T8). Hence, two-sided tests are
# used to compare conditions, followed by a correction for multiple testing.

# Prepare output table
df.wil <- data.frame('Variable' = names(df.dat)[2:11], 'W' = NA, 'p.value' = NA)

# Perform test for all variables
for (i in c(2:11)) {
  # Perform test
  t.tmp <- wilcox.test(df.dat[, i] ~ df.dat$Group, exact = F)
  
  # Save results in dataframe
  df.wil$W[i-1] <- t.tmp$statistic
  df.wil$p.value[i-1] <- t.tmp$p.value
}

# Update p-values
df.wil$p.adjust <- p.adjust(df.wil$p.value, method = 'BH')

# Create and update proper variable name
df.wil %>%
  merge(df.varUnits[, c('Variable', 'VarUnit')]) %>%
  mutate(Variable = VarUnit) %>%
  select(-VarUnit)

#### Section 3: PCA -----------------------------------------------------------
# Continue without grouping, and NO3 (no variability)
df.pca <- df.dat %>%
  select(-c(Group, `NO3-N_AVG`))

# Fill incomplete observations by mean
for (i in c(2:ncol(df.pca))) {
  df.pca[is.na(df.pca[, i]), i] <- mean(df.pca[, i], na.rm = T)
}

# Perform PCA and add rownames
o.pca <- prcomp(df.pca[, 2:ncol(df.pca)], scale. = T)
row.names(o.pca$x) <- df.pca$Code

# Extract arrows
df.var <- 8 * as.data.frame(o.pca$rotation)
df.var$Variable <- row.names(df.var)

# Extract locations
df.loc <- as.data.frame(o.pca$x)
df.loc$Time <- as.factor(ifelse(as.numeric(gsub('.*_T', '', row.names(df.loc))) < 5, 1, 2))

# Extract maximal extension
v.lmt <- c('X' = 0.01 * ceiling(100 * max(abs(df.var$PC1))),
           'Y' = 0.01 * ceiling(100 * max(abs(df.var$PC2))))

# Extract explained variance
v.sd <- round(100 * o.pca$sdev^2 / sum(o.pca$sdev^2), 1)

# Plot biplot
p.pcaUC3 <- ggplot(df.var, aes(x = 0, y = 0)) + 
  geom_point() + 
  geom_textsegment(aes(xend = PC1, yend = PC2, label = Variable),
                   arrow = arrow(length = unit(0.15, 'inches')), 
                   colour = 'grey10', size = rel(2)) + 
  geom_point(data = df.loc, aes(x = PC1, y = PC2, colour = Time)) + 
  geom_hline(yintercept = 0, alpha = 0.2) +
  geom_vline(xintercept = 0, alpha = 0.2) + 
  scale_x_continuous(paste0('PC1 (explained variance: ', v.sd[1], '%)'),
                     limits = c(-1, 1) * v.lmt[1]) +
  scale_y_continuous(paste0('PC2 (explained variance: ', v.sd[2], '%)'),
                     limits = c(-1, 1) * v.lmt[2]) +
  scale_colour_manual(values = c('firebrick', 'navy'), labels = c('Year 1', 'Year 2')) + 
  ggtitle('Upstream Cuenca - Location 3 - Tomebamba') +
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(colour = 'grey95'),
        legend.text = element_text(size = rel(0.5)),
        legend.title = element_blank(),
        legend.key = element_blank())
p.pcaUC3

#### Section 4: Save data and graphs ------------------------------------------
if (b.save) {
  # Save data
  write.table(df.wil, file = paste0(s.data, 'D_OutS1_WilcoxonUC3.txt'), 
              sep = '\t', row.names = F)
}

#### Section 5: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs', 'equal_breaks')))

#### PART 3: Time series plots of probe and nutrient data ---------------------
#### Section 1: Load and update data frame ------------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_DataMerged.txt'), header = T, 
                     sep = '\t', stringsAsFactors = F, check.names = F)

# Add column on N:P ratio
df.dat$NP <- (14 * (df.dat$`NO3-N_AVG` + df.dat$`NO2-N_AVG` + df.dat$`NH4-N_AVG`) / 
                31 * df.dat$`PO4-P_AVG`)

# Load info on variables
df.varUnits <- read.table(paste0(s.data, 'D_VarUnits.txt'), header = T,
                          sep = '\t', check.names = F)
df.varUnits$Unit <- gsub('oC', '°C', df.varUnits$Unit)
df.varUnits$VarUnit <- paste0(df.varUnits$Full, ' [', df.varUnits$Unit, ']')

#### Section 2: Prepare data for plots ----------------------------------------
# Stack merged data
df.datL <- cbind.data.frame(df.dat[, 1], stack(df.dat[, 2:ncol(df.dat)]))
names(df.datL) <- c('Code', 'Value', 'Variable')

# Add information on Campaign, City, Region, and Location
df.datL$Campaign <- factor(gsub('.*_', '', df.datL$Code), 
                           levels = c('T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'T7', 'T8'))
df.datL$City <- as.factor(ifelse(grepl('C', df.datL$Code), 'Cuenca', 'Giron'))
df.datL$Region <- substring(df.datL$Code, first = 1, last = 2)
df.datL$Location <- factor(gsub('_.*', '', df.datL$Code),
                           levels = c('UC1', 'UC2', 'UC3', 'DC1', 'DC2', 'DC3', 
                                      'UG1', 'UG2', 'UG3', 'DG1', 'DG2', 'DG3'))

# Create proper variable name
df.datL <- merge(df.datL, df.varUnits[, c('Variable', 'VarUnit')])

# Separate probe and nutrient data
df.prbL <- df.datL[df.datL$Variable %in% c('Temperature', 'pH', 'DO', 'DOsat', 'SpCond', 'Turbidity', 'TOC'), ]
df.nutL <- df.datL[grepl('AVG', df.datL$Variable), ]

# Update variable name
df.prbL$Variable <- df.prbL$VarUnit
df.nutL$Variable <- df.nutL$VarUnit

#### Section 3: Plot data Cuenca ----------------------------------------------
# Define graph limits and plot probe data
df.lmt <- data.frame('Variable' = sort(unique(df.prbL$Variable)),
                     'Min' = c(0, 75, 6, 5, 7, 0, 0), 'Max' = c(0.6, 150, 15, 9.5, 25, 21, 180))
p.probeCuenca <- ggplot(df.prbL[df.prbL$City == 'Cuenca', ], 
                        aes(x = Campaign, y = Value)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_line(aes(group = Location, colour = Region), linetype = 'dotted') + 
  geom_point(aes(colour = Region, shape = Location)) + 
  geom_point(data = df.lmt, aes(x = 4, y = Min), alpha = 0) + 
  geom_text(data = df.lmt, aes(x = 1.5, y = Max), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(data = df.lmt, aes(x = 4.5, y = Max), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(data = df.lmt, aes(x = 7.5, y = Max), size = 3, colour = 'grey60', label = '2025') + 
  facet_wrap(Variable~., ncol = 2, scales = 'free_y', strip.position = 'left') + 
  scale_colour_manual(values = c('firebrick', '#89B374')) + 
  scale_shape_manual(values = c(3, 4, 8, 15, 16, 17)) + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous(breaks = equal_breaks(n = 4), 
                     labels = function(x) format(x, nsmall = 1)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black', size = 9),
        axis.title = element_blank(),
        strip.placement = 'outside',
        strip.background = element_blank(),
        strip.text = element_text(size = 8))
p.probeCuenca

# Define graph limits and plot nutrient data
df.lmt <- data.frame('Variable' = sort(unique(df.nutL$Variable)),
                     'Min' = c(0, 0.25, 0, 0), 'Max' = c(9, 3, 0.9, 0.9))
p.nutrientCuenca <- ggplot(df.nutL[df.nutL$City == 'Cuenca', ], 
                           aes(x = Campaign, y = Value)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_line(aes(group = Location, colour = Region), linetype = 'dotted') + 
  geom_point(aes(colour = Region, shape = Location)) + 
  geom_point(data = df.lmt, aes(x = 4, y = Min), alpha = 0) + 
  geom_text(data = df.lmt, aes(x = 1.5, y = Max), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(data = df.lmt, aes(x = 4.5, y = Max), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(data = df.lmt, aes(x = 7.5, y = Max), size = 3, colour = 'grey60', label = '2025') + 
  facet_wrap(Variable~., ncol = 2, scales = 'free_y', strip.position = 'left') + 
  scale_colour_manual(values = c('firebrick', '#89B374')) + 
  scale_shape_manual(values = c(3, 4, 8, 15, 16, 17)) + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous(breaks = equal_breaks(n = 4), 
                     labels = function(x) format(x, nsmall = 1)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black', size = 9),
        axis.title = element_blank(),
        strip.placement = 'outside',
        strip.background = element_blank(),
        strip.text = element_text(size = 8))
p.nutrientCuenca

#### Section 4: Plot data Giron -----------------------------------------------
# Define graph limits and plot probe data
df.lmt <- data.frame('Variable' = sort(unique(df.prbL$Variable)),
                     'Min' = c(0, 80, 6, 6, 10, 0, 0), 'Max' = c(0.6, 170, 15, 10.5, 25, 27, 120))
p.probeGiron <- ggplot(df.prbL[df.prbL$City == 'Giron', ], 
                       aes(x = Campaign, y = Value)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_line(aes(group = Location, colour = Region), linetype = 'dotted') + 
  geom_point(aes(colour = Region, shape = Location)) + 
  geom_point(data = df.lmt, aes(x = 4, y = Min), alpha = 0) + 
  geom_text(data = df.lmt, aes(x = 1.5, y = Max), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(data = df.lmt, aes(x = 4.5, y = Max), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(data = df.lmt, aes(x = 7.5, y = Max), size = 3, colour = 'grey60', label = '2025') + 
  facet_wrap(Variable~., ncol = 2, scales = 'free_y', strip.position = 'left') + 
  scale_colour_manual(values = c('orange', 'navy')) + 
  scale_shape_manual(values = c(3, 4, 8, 15, 16, 17)) + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous(breaks = equal_breaks(n = 4), 
                     labels = function(x) format(x, nsmall = 1)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black', size = 9),
        axis.title = element_blank(),
        strip.placement = 'outside',
        strip.background = element_blank(),
        strip.text = element_text(size = 8))
p.probeGiron

# Define graph limits and plot nutrient data
df.lmt <- data.frame('Variable' = sort(unique(df.nutL$Variable)),
                     'Min' = c(0, 0.25, 0, 0), 'Max' = c(4.5, 1.75, 0.3, 0.9))
p.nutrientGiron <- ggplot(df.nutL[df.nutL$City == 'Giron', ],  
                          aes(x = Campaign, y = Value)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_line(aes(group = Location, colour = Region), linetype = 'dotted') + 
  geom_point(aes(colour = Region, shape = Location)) + 
  geom_point(data = df.lmt, aes(x = 4, y = Min), alpha = 0) + 
  geom_text(data = df.lmt, aes(x = 1.5, y = Max), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(data = df.lmt, aes(x = 4.5, y = Max), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(data = df.lmt, aes(x = 7.5, y = Max), size = 3, colour = 'grey60', label = '2025') + 
  facet_wrap(Variable~., ncol = 2, scales = 'free_y', strip.position = 'left') + 
  scale_colour_manual(values = c('orange', 'navy')) + 
  scale_shape_manual(values = c(3, 4, 8, 15, 16, 17)) + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous(breaks = equal_breaks(n = 4), 
                     labels = function(x) format(x, nsmall = 1)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black', size = 9),
        axis.title = element_blank(),
        strip.placement = 'outside',
        strip.background = element_blank(),
        strip.text = element_text(size = 8))
p.nutrientGiron

#### Section 5: Extra plots ---------------------------------------------------
# Define graph limits and plot N:P data Cuenca & Giron
df.lmt <- data.frame('City' = c('Cuenca', 'Giron'), 
                     'Min' = c(0, 0), 'Max' = c(4.5, 3))
p.nutrientNP <- ggplot(df.datL[df.datL$Variable == 'NP', ], 
                       aes(x = Campaign, y = Value)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_line(aes(group = Location, colour = Region), linetype = 'dotted') + 
  geom_point(aes(colour = Region, shape = Location)) + 
  geom_point(data = df.lmt, aes(x = 4, y = Min), alpha = 0) + 
  geom_text(data = df.lmt, aes(x = 1.5, y = Max), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(data = df.lmt, aes(x = 4.5, y = Max), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(data = df.lmt, aes(x = 7.5, y = Max), size = 3, colour = 'grey60', label = '2025') + 
  facet_wrap(City~., ncol = 2, scales = 'free_y') + 
  scale_colour_manual(values = c('firebrick', 'orange', '#89B374', 'navy')) + 
  scale_shape_manual(values = c(3, 4, 8, 15, 16, 17, 3, 4, 8, 15, 16, 17)) + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous('N:P [-]', breaks = equal_breaks(n = 4), 
                     labels = function(x) format(x, nsmall = 1)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black', size = 9),
        axis.title.x = element_blank(),
        strip.placement = 'outside',
        strip.background = element_blank())
p.nutrientNP

#### Section 6: Save data and graphs ------------------------------------------
if (b.save) {
  # Save graphs
  tiff(paste0(s.figs, 'F_Fig04_NutrientsCuenca.tiff'), units = 'mm', 
       width = 190, height = 90, res = 300, pointsize = 7)
  plot(p.nutrientCuenca)
  dev.off()
  tiff(paste0(s.figs, 'F_Fig05_NutrientsGiron.tiff'), units = 'mm', 
       width = 190, height = 90, res = 300, pointsize = 7)
  plot(p.nutrientGiron)
  dev.off()
  tiff(paste0(s.figs, 'F_FigS1_ProbeCuenca.tiff'), units = 'mm', 
       width = 160, height = 150, res = 300, pointsize = 7)
  plot(p.probeCuenca)
  dev.off()
  tiff(paste0(s.figs, 'F_FigS2_ProbeGiron.tiff'), units = 'mm', 
       width = 160, height = 150, res = 300, pointsize = 7)
  plot(p.probeGiron)
  dev.off()
  tiff(paste0(s.figs, 'F_FigS3_NitrogenPhosphorus.tiff'), units = 'mm', 
       width = 160, height = 90, res = 300, pointsize = 7)
  plot(p.nutrientNP)
  dev.off()
}

#### Section 7: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs')))

#### PART 4: Simple statistical analyses --------------------------------------
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_DataMerged.txt'), header = T, 
                     sep = '\t', stringsAsFactors = F, check.names = F)

# Load info on variables
df.varUnits <- read.table(paste0(s.data, 'D_VarUnits.txt'), header = T,
                          sep = '\t', check.names = F)
df.varUnits$Unit <- gsub('oC', '°C', df.varUnits$Unit)
df.varUnits$VarUnit <- paste0(df.varUnits$Full, ' [', df.varUnits$Unit, ']')

#### Section 2: Prepare data ---------------------------------------------------
# Stack merged data
df.datL <- cbind.data.frame(df.dat[, 1], stack(df.dat[, 2:ncol(df.dat)]))
names(df.datL) <- c('Code', 'Value', 'Variable')

# Add information on Campaign and Location
df.datL$Campaign <- factor(gsub('.*_', '', df.datL$Code),
                           levels = c('T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'T7', 'T8'))
df.datL$Location <- factor(gsub('_.*', '', df.datL$Code),
                           levels = c('UC1', 'UC2', 'UC3', 'DC1', 'DC2', 'DC3', 
                                      'UG1', 'UG2', 'UG3', 'DG1', 'DG2', 'DG3'))

# Define time point representing droughts
v.dry <- c('T2', 'T5', 'T6')

#### Section 3: Calculations over space/time ----------------------------------
# Calculate averages per location, independent of time
df.sptAvg <- df.dat %>% 
  mutate(Location = substring(Code, first = 1, last = 3)) %>%
  select(-Code) %>%
  group_by(Location) %>%
  summarise(across(everything(), \(x) mean(x, na.rm = T))) %>%
  as.data.frame()

# Calculate standard deviation per location, independent of time
df.sptSD <- df.dat %>% 
  mutate(Location = substring(Code, first = 1, last = 3)) %>%
  select(-Code) %>%
  group_by(Location) %>%
  summarise(across(everything(), \(x) sd(x, na.rm = T))) %>%
  as.data.frame()

# Calculate averages per period, independent of individual location
df.tmpAvg <- df.dat %>% 
  filter(grepl('D', Code)) %>%
  mutate(Location = substring(Code, first = 1, last = 3),
         Period = ifelse(gsub('.*_', '', Code) %in% v.dry, 'Dry', 'Normal')) %>%
  select(-Code) %>%
  group_by(Location, Period) %>%
  summarise(across(everything(), \(x) mean(x, na.rm = T))) %>%
  as.data.frame()

# Calculate standard deviation per period, independent of individual location
df.tmpSD <- df.dat %>% 
  filter(grepl('D', Code)) %>%
  mutate(Location = substring(Code, first = 1, last = 3),
         Period = ifelse(gsub('.*_', '', Code) %in% v.dry, 'Dry', 'Normal')) %>%
  select(-Code) %>%
  group_by(Location, Period) %>%
  summarise(across(everything(), \(x) sd(x, na.rm = T))) %>%
  as.data.frame()

#### Section 4: Cuenca - Up- versus downstream --------------------------------
# Hypothesis: The city of Cuenca negatively affects the abiotic water quality.
# Hence, an INCREASE in almost all variables is expected (except Oxygen) and 
# a one-sided test is used, followed by correction for multiple testing.

# Select data for statistical analysis
df.dc1 <- data.frame('Variable' = df.datL$Variable[df.datL$Location == 'UC1'],
                     'Time' = df.datL$Campaign[df.datL$Location == 'UC1'],
                     'UC1' = df.datL$Value[df.datL$Location == 'UC1'], 
                     'UC2' = df.datL$Value[df.datL$Location == 'UC2'], 
                     'UC3' = df.datL$Value[df.datL$Location == 'UC3'], 
                     'DC1' = df.datL$Value[df.datL$Location == 'DC1'])

# Comparison with Wilcoxon (KW leads to lower p, due to use of Chi-squared)
l.rgn <- split(df.dc1, df.dc1$Variable); l.wil <- list()
for (i in c(1:length(l.rgn))){
  v.stat <- v.pval <- c()
  for (j in c(1:3)) {
    # Perform tests
    if (l.rgn[[i]]$Variable[1] != 'DO') {
      t.tmp <- wilcox.test(l.rgn[[i]][, j+2], l.rgn[[i]]$DC1, paired = T, 
                           alternative = 'less', exact = F)
    } else {
      t.tmp <- wilcox.test(l.rgn[[i]][, j+2], l.rgn[[i]]$DC1, paired = T, 
                           alternative = 'greater', exact = F)
    }
    
    # Save results
    v.stat[j] <- t.tmp$statistic
    v.pval[j] <- t.tmp$p.value
  }
  
  # Save results in dataframe
  l.wil[[i]] <- data.frame('Variable' = l.rgn[[i]]$Variable[1],
                           'Comparison' = c('UC1-DC1', 'UC2-DC1', 'UC3-DC1'), 
                           'W' = v.stat, 'p-value' = v.pval, row.names = NULL)
}

# Bring results together
df.wilC <- do.call('rbind', l.wil)
df.wilC$padjusted <- p.adjust(df.wilC$p.value, method = 'BH')
df.wilC

#### Section 5: Giron - Up- versus downstream ---------------------------------
# Hypothesis: The town of Giron negatively affects the abiotic water quality.
# Hence, an INCREASE in almost all variables is expected (except Oxygen) and 
# a one-sided test is used, followed by correction for multiple testing.

# Select data
df.dg1 <- data.frame('Variable' = df.datL$Variable[df.datL$Location == 'UG1'],
                     'Time' = df.datL$Campaign[df.datL$Location == 'UG1'],
                     'UG1' = df.datL$Value[df.datL$Location == 'UG1'],
                     'UG2' = df.datL$Value[df.datL$Location == 'UG2'], 
                     'UG3' = df.datL$Value[df.datL$Location == 'UG3'], 
                     'DG1' = df.datL$Value[df.datL$Location == 'DG1'])

# Comparison with Wilcoxon (KW leads to lower p, due to use of Chi-squared)
l.rgn <- split(df.dg1, df.dg1$Variable); l.wil <- list()
for (i in c(1:length(l.rgn))){
  v.stat <- v.pval <- c()
  for (j in c(1:3)) {
    # Perform tests
    if (l.rgn[[i]]$Variable[1] != 'DO') {
      t.tmp <- wilcox.test(l.rgn[[i]][, j+2], l.rgn[[i]]$DG1, paired = T, 
                           alternative = 'less', exact = F)
    } else {
      t.tmp <- wilcox.test(l.rgn[[i]][, j+2], l.rgn[[i]]$DG1, paired = T, 
                           alternative = 'greater', exact = F)
    }
    
    # Save results
    v.stat[j] <- t.tmp$statistic
    v.pval[j] <- t.tmp$p.value
  }
  
  # Save results in dataframe
  l.wil[[i]] <- data.frame('Variable' = l.rgn[[i]]$Variable[1],
                           'Comparison' = c('UG1-DG1', 'UG2-DG1', 'UG3-DG1'), 
                           'W' = v.stat, 'p-value' = v.pval, row.names = NULL)
}

# Bring results together
df.wilG <- do.call('rbind', l.wil)
df.wilG$padjusted <- p.adjust(df.wilG$p.value, method = 'BH')
df.wilG

#### Section 6: Comparison between campaigns in downstream --------------------
# Hypothesis: Droughts negatively affect the abiotic water quality. Hence, 
# HIGHER values for almost all variables are expected (except Oxygen) and 
# a one-sided test is used, followed by correction for multiple testing.

# Create new data and introduce info on variable and city in new column
df.cmp <- df.datL[grepl('D.1', df.datL$Code), ]
df.cmp$Group <- ifelse(df.cmp$Campaign %in% v.dry, 'Dry', 'Normal')
df.cmp$Split <- paste0(df.cmp$Variable, df.cmp$Location)

# Comparison with Wilcoxon
l.cmp <- split(df.cmp, df.cmp$Split); l.dry <- list()
for (i in c(1:length(l.cmp))){
  # Perform tests
  if (l.cmp[[i]]$Variable[1] != 'DO') {
    t.tmp <- wilcox.test(l.cmp[[i]]$Value ~ l.cmp[[i]]$Group, 
                         alternative = 'greater', exact = F)
  } else {
    t.tmp <- wilcox.test(l.cmp[[i]]$Value ~ l.cmp[[i]]$Group, 
                         alternative = 'less', exact = F)
  }
  
  
  # Save results in dataframe
  l.dry[[i]] <- data.frame("Variable" = l.cmp[[i]]$Variable[1],
                           "City" = l.cmp[[i]]$Location[1],
                           "W" = t.tmp$statistic,
                           "p-value" = t.tmp$p.value,
                           row.names = NULL)
}

# Bring results together
df.wilD <- do.call('rbind', l.dry)
df.wilD$padjusted <- p.adjust(df.wilD$p.value, method = 'BH')
df.wilD

#### Section 7: Save data and graphs ----------------------------------------
if (b.save) {
  # Means and SD up-/downstream
  write.table(df.sptAvg, file = paste0(s.data, 'D_Out01_UpDown_AVG.txt'),
              row.names = F, sep = '\t')
  write.table(df.sptSD, file = paste0(s.data, 'D_Out02_UpDown_SD.txt'),
              row.names = F, sep = '\t')
  
  # Means and SD dry/normal
  write.table(df.tmpAvg, file = paste0(s.data, 'D_Out03_Campaigns_AVG.txt'),
              row.names = F, sep = '\t')
  write.table(df.tmpSD, file = paste0(s.data, 'D_Out04_Campaigns_SD.txt'),
              row.names = F, sep = '\t')
  
  # Tests up-/downstream
  write.table(df.wilC, file = paste0(s.data, 'D_Out05_UpDownCuenca_Tests.txt'),
              row.names = F, sep = '\t')
  write.table(df.wilG, file = paste0(s.data, 'D_Out06_UpDownGiron_Tests.txt'),
              row.names = F, sep = '\t')
  
  # Tests dry/normal
  write.table(df.wilD, file = paste0(s.data, 'D_Out07_Campaigns_Tests.txt'),
              row.names = F, sep = '\t')
}

#### Section 8: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs')))

#### PART 5: Linear mixed-effect modelling ------------------------------------
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_DataMerged.txt'), header = T, 
                     sep = '\t', stringsAsFactors = F, check.names = F)

# Load info on variables
df.varUnits <- read.table(paste0(s.data, 'D_VarUnits.txt'), header = T,
                          sep = '\t', check.names = F)
df.varUnits$Unit <- gsub('oC', '°C', df.varUnits$Unit)
df.varUnits$VarUnit <- paste0(df.varUnits$Full, ' [', df.varUnits$Unit, ']')

#### Section 2: Prepare data ---------------------------------------------------
# Stack merged data
df.datL <- cbind.data.frame(df.dat[, 1], stack(df.dat[, 2:ncol(df.dat)]))
names(df.datL) <- c('Code', 'Value', 'Variable')

# Define time point representing droughts
v.dry <- c('T2', 'T5', 'T6')

# Add information on Campaign, Location, Region, and Condition
df.datL$Campaign <- factor(gsub('.*_', '', df.datL$Code),
                           levels = c('T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'T7', 'T8'))
df.datL$Location <- factor(gsub('_.*', '', df.datL$Code),
                           levels = c('UC1', 'UC2', 'UC3', 'DC1', 'DC2', 'DC3', 
                                      'UG1', 'UG2', 'UG3', 'DG1', 'DG2', 'DG3'))
df.datL$Urban <- factor(ifelse(substr(df.datL$Location, 2, 2) == 'C', 'Cuenca', 'Giron'),
                        levels = c('Cuenca', 'Giron'))
df.datL$Region <- factor(ifelse(substr(df.datL$Location, 1, 1) == 'U', 'Upstream', 'Downstream'),
                         levels = c('Upstream', 'Downstream'))
df.datL$Condition <- factor(ifelse(df.datL$Campaign %in% v.dry, 'Dry', 'Normal'),
                            levels = c('Normal', 'Dry'))

#### Section 3: Perform mixed modelling ---------------------------------------
# Define function for per-variable modelling
f.fitMod <- function(input, plt = TRUE) {
  # Remove missing values
  df.dat <- input[!is.na(input$Value), ]
  
  # Log-transform when possible (all values > 0), except temperature and pH
  df.sub <- df.dat[df.dat$Variable %in% c('Temperature', 'pH'), ]
  df.log <- df.dat[!df.dat$Variable %in% c('Temperature', 'pH'), ]
  df.log$Value <- log(df.log$Value)
  df.dat <- rbind.data.frame(df.sub, df.log)
  
  # Fit model
  m <- lmer(Value ~ Region * Condition + (1 | Location) + (1 | Campaign),
            data = df.dat)
  
  # Extract fixed effects with 95% Wald confidence intervals
  df.coef <- as.data.frame(summary(m)$coefficients)
  names(df.coef) <- c('Estimate', 'SE', 'DF', 't', 'P')
  df.coef$Term <- rownames(df.coef)
  df.coef$CI_low <- df.coef$Estimate - qt(0.975, df.coef$DF) * df.coef$SE
  df.coef$CI_up  <- df.coef$Estimate + qt(0.975, df.coef$DF) * df.coef$SE
  
  # Add model information
  df.coef$N <- nrow(df.dat)
  df.coef$Singular <- isSingular(m)
  df.coef$SD_Location <- attr(VarCorr(m)$Location, 'stddev')
  df.coef$SD_Campaign <- attr(VarCorr(m)$Campaign, 'stddev')
  df.coef$SD_Resid <- sigma(m)
  df.coef$Converged <- is.null(m@optinfo$conv$lme4$messages)
  df.coef$P_Shapiro <- shapiro.test(resid(m))$p.value
  df.coef$P_Fligner <- fligner.test(resid(m), interaction(df.dat$Region, df.dat$Condition))$p.value
  rownames(df.coef) <- NULL
  
  # Extract condition effects
  emm <- emmeans(m, ~ Region | Condition)
  df.sim <- as.data.frame(pairs(emm, reverse = TRUE), infer = TRUE)
  
  # Plot insights (residual and QQ-plot)
  if (plt) {
    par(mfrow = c(1, 2))
    plot(fitted(m), resid(m), main = df.dat$Variable[1], xlab = 'Fitted', ylab = 'Residuals')
    abline(h = 0, lty = 2)
    qqnorm(resid(m), main = df.dat$Variable[1]); qqline(resid(m))
  }
  
  # Return results
  return(list(df.coef, df.sim))
}

# Apply to each variable for city of Cuenca (errors are caught)
df.cnc <- df.datL[df.datL$Urban == 'Cuenca', ]
l.var <- unique(as.character(df.cnc$Variable))
pdf(paste0(s.data, 'D_OutS2_Diagnostics_Cuenca.pdf'), width = 8, height = 4)
l.fit <- lapply(l.var, function(v) {
  df.sub <- df.cnc[df.cnc$Variable == v, ]
  res <- tryCatch(f.fitMod(df.sub)[[1]],
                  error = function(e) {
                    message('Model failed for ', v, ': ', conditionMessage(e))
                    return(NULL)
                  })
  if (!is.null(res)) res$Variable <- v
  return(res)
})
dev.off()
df.rsdC <- bind_rows(l.fit)

# Apply to each variable for city of Giron (errors are caught)
df.grn <- df.datL[df.datL$Urban == 'Giron', ]
l.var <- unique(as.character(df.grn$Variable))
pdf(paste0(s.data, 'D_OutS3_Diagnostics_Giron.pdf'), width = 8, height = 4)
l.fit <- lapply(l.var, function(v) {
  df.sub <- df.grn[df.grn$Variable == v, ]
  res <- tryCatch(f.fitMod(df.sub)[[1]],
                  error = function(e) {
                    message('Model failed for ', v, ': ', conditionMessage(e))
                    return(NULL)
                  })
  if (!is.null(res)) res$Variable <- v
  return(res)
})
dev.off()
df.rsdG <- bind_rows(l.fit)

# Extract diagnostics information
df.diagC <- df.rsdC %>% 
  select('Variable', 'N', 'Converged', 'Singular', 'SD_Location',
         'SD_Campaign', 'SD_Resid', 'P_Shapiro', 'P_Fligner') %>% 
  filter(!duplicated(.)) %>% 
  mutate(Urban = 'Cuenca')
df.diagG <- df.rsdG %>% 
  select('Variable', 'N', 'Converged', 'Singular', 'SD_Location',
         'SD_Campaign', 'SD_Resid', 'P_Shapiro', 'P_Fligner') %>% 
  filter(!duplicated(.)) %>% 
  mutate(Urban = 'Giron')
df.diag <- rbind.data.frame(df.diagC, df.diagG)

# Perform diagnostics on convergence and singularity
colSums(df.diag[, c('Converged', 'Singular')])
df.diag[!df.diag$Converged | df.diag$Singular, ]

# Examine random-effects approaching zero (threshold of 1%)
df.diag$Var_Location <- df.diag$SD_Location^2 /
  (df.diag$SD_Location^2 + df.diag$SD_Campaign^2 + df.diag$SD_Resid^2) * 100
df.diag$Var_Campaign <- df.diag$SD_Campaign^2 /
  (df.diag$SD_Location^2 + df.diag$SD_Campaign^2 + df.diag$SD_Resid^2) * 100

# Adjust p-values for identifying variables that potentially violate assumptions
df.diag <- df.diag %>% 
  group_by(Urban) %>% 
  mutate(P_Shapiro.adj = p.adjust(P_Shapiro, method = 'BH'),
         P_Fligner.adj = p.adjust(P_Fligner, method = 'BH')) %>% 
  ungroup() %>% 
  as.data.frame()

# Identify potential violations
df.diag[df.diag$P_Shapiro.adj < 0.05 | df.diag$P_Fligner.adj < 0.05, 
        c('Variable', 'Urban', 'P_Shapiro.adj', 'P_Fligner.adj')]

#### Section 4: Post-process results ------------------------------------------
# Correct for multiple testing across variables (per model term)
df.rsdC <- df.rsdC %>% 
  filter(Term != '(Intercept)') %>% 
  group_by(Term) %>% 
  mutate(P.adj = p.adjust(P, method = 'BH')) %>% 
  ungroup() %>% 
  left_join(df.varUnits[, c('Variable', 'VarUnit')], by = 'Variable') %>% 
  as.data.frame()
df.rsdG <- df.rsdG %>% 
  filter(Term != '(Intercept)') %>% 
  group_by(Term) %>% 
  mutate(P.adj = p.adjust(P, method = 'BH')) %>% 
  ungroup() %>% 
  left_join(df.varUnits[, c('Variable', 'VarUnit')], by = 'Variable') %>% 
  as.data.frame()

# Overview of significant effects
df.rsdC <- df.rsdC %>% 
  filter(!Variable %in% c('Temperature', 'pH')) %>% 
  mutate(Estimate = exp(Estimate),
         CI_low = exp(CI_low),
         CI_up = exp(CI_up)) %>% 
  rbind(., df.rsdC[df.rsdC$Variable %in% c('Temperature', 'pH'), ]) %>% 
  select('Variable', 'Term', 'Estimate', 'CI_low', 'CI_up', 'P', 'P.adj') %>% 
  mutate(Urban = 'Cuenca')

df.rsdG <- df.rsdG %>% 
  filter(!Variable %in% c('Temperature', 'pH')) %>% 
  mutate(Estimate = exp(Estimate),
         CI_low = exp(CI_low),
         CI_up = exp(CI_up)) %>% 
  rbind(., df.rsdG[df.rsdG$Variable %in% c('Temperature', 'pH'), ]) %>% 
  select('Variable', 'Term', 'Estimate', 'CI_low', 'CI_up', 'P', 'P.adj') %>% 
  mutate(Urban = 'Giron')

df.rsdC[df.rsdC$P.adj < 0.05, ]
df.rsdG[df.rsdG$P.adj < 0.05, ]

#### Section 5: Sensitivity analysis of LMEM ----------------------------------
# Apply to each variable for city of Cuenca (errors are caught)
df.cnc <- df.cnc[df.cnc$Location %in% c('UC1', 'UC2', 'UC3', 'DC1'), ]
l.var <- unique(as.character(df.cnc$Variable))
pdf(paste0(s.data, 'D_OutS4_Diagnostics_Cuenca_Reduced.pdf'), width = 8, height = 4)
l.fit <- lapply(l.var, function(v) {
  df.sub <- df.cnc[df.cnc$Variable == v, ]
  res <- tryCatch(f.fitMod(df.sub)[[1]],
                  error = function(e) {
                    message('Model failed for ', v, ': ', conditionMessage(e))
                    return(NULL)
                  })
  if (!is.null(res)) res$Variable <- v
  return(res)
})
dev.off()
df.ssaC <- bind_rows(l.fit)

# Apply to each variable for city of Giron (errors are caught)
df.grn <- df.grn[df.grn$Location %in% c('UG1', 'UG2', 'UG3', 'DG1'), ]
l.var <- unique(as.character(df.grn$Variable))
pdf(paste0(s.data, 'D_OutS5_Diagnostics_Giron_Reduced.pdf'), width = 8, height = 4)
l.fit <- lapply(l.var, function(v) {
  df.sub <- df.grn[df.grn$Variable == v, ]
  res <- tryCatch(f.fitMod(df.sub)[[1]],
                  error = function(e) {
                    message('Model failed for ', v, ': ', conditionMessage(e))
                    return(NULL)
                  })
  if (!is.null(res)) res$Variable <- v
  return(res)
})
dev.off()
df.ssaG <- bind_rows(l.fit)

# Extract diagnostics information
df.diagC <- df.ssaC %>% 
  select('Variable', 'N', 'Converged', 'Singular', 'SD_Location',
         'SD_Campaign', 'SD_Resid', 'P_Shapiro', 'P_Fligner') %>% 
  filter(!duplicated(.)) %>% 
  mutate(Urban = 'Cuenca')
df.diagG <- df.ssaG %>% 
  select('Variable', 'N', 'Converged', 'Singular', 'SD_Location',
         'SD_Campaign', 'SD_Resid', 'P_Shapiro', 'P_Fligner') %>% 
  filter(!duplicated(.)) %>% 
  mutate(Urban = 'Giron')
df.diag <- rbind.data.frame(df.diagC, df.diagG)

# Perform diagnostics on convergence and singularity
colSums(df.diag[, c('Converged', 'Singular')])
df.diag[!df.diag$Converged | df.diag$Singular, ]

# Examine random-effects approaching zero (threshold of 1%)
df.diag$Var_Location <- df.diag$SD_Location^2 /
  (df.diag$SD_Location^2 + df.diag$SD_Campaign^2 + df.diag$SD_Resid^2) * 100
df.diag$Var_Campaign <- df.diag$SD_Campaign^2 /
  (df.diag$SD_Location^2 + df.diag$SD_Campaign^2 + df.diag$SD_Resid^2) * 100

# Adjust p-values for identifying variables that potentially violate assumptions
df.diag <- df.diag %>% 
  group_by(Urban) %>% 
  mutate(P_Shapiro.adj = p.adjust(P_Shapiro, method = 'BH'),
         P_Fligner.adj = p.adjust(P_Fligner, method = 'BH')) %>% 
  ungroup() %>% 
  as.data.frame()

# Identify potential violations
df.diag[df.diag$P_Shapiro.adj < 0.05 | df.diag$P_Fligner.adj < 0.05, 
        c('Variable', 'Urban', 'P_Shapiro.adj', 'P_Fligner.adj')]

# Correct for multiple testing across variables (per model term)
df.ssaC <- df.ssaC %>% 
  filter(Term != '(Intercept)') %>% 
  group_by(Term) %>% 
  mutate(P.adj = p.adjust(P, method = 'BH')) %>% 
  ungroup() %>% 
  left_join(df.varUnits[, c('Variable', 'VarUnit')], by = 'Variable') %>% 
  as.data.frame()
df.ssaG <- df.ssaG %>% 
  filter(Term != '(Intercept)') %>% 
  group_by(Term) %>% 
  mutate(P.adj = p.adjust(P, method = 'BH')) %>% 
  ungroup() %>% 
  left_join(df.varUnits[, c('Variable', 'VarUnit')], by = 'Variable') %>% 
  as.data.frame()

# Overview of significant effects
df.ssaC <- df.ssaC %>% 
  filter(!Variable %in% c('Temperature', 'pH')) %>% 
  mutate(Estimate = exp(Estimate),
         CI_low = exp(CI_low),
         CI_up = exp(CI_up)) %>% 
  rbind(., df.ssaC[df.ssaC$Variable %in% c('Temperature', 'pH'), ]) %>% 
  select('Variable', 'Term', 'Estimate', 'CI_low', 'CI_up', 'P', 'P.adj') %>% 
  mutate(Urban = 'Cuenca')

df.ssaG <- df.ssaG %>% 
  filter(!Variable %in% c('Temperature', 'pH')) %>% 
  mutate(Estimate = exp(Estimate),
         CI_low = exp(CI_low),
         CI_up = exp(CI_up)) %>% 
  rbind(., df.ssaG[df.ssaG$Variable %in% c('Temperature', 'pH'), ]) %>% 
  select('Variable', 'Term', 'Estimate', 'CI_low', 'CI_up', 'P', 'P.adj') %>% 
  mutate(Urban = 'Giron')

df.ssaC[df.ssaC$P.adj < 0.05, ]
df.ssaG[df.ssaG$P.adj < 0.05, ]

#### Section 6: Save data and graphs ----------------------------------------
if (b.save) {
  # Main analysis
  write.table(rbind.data.frame(df.rsdC, df.rsdG), file = paste0(s.data, 'D_Out08_LMEM.txt'),
              row.names = F, sep = '\t', quote = F)
  # Sensitivity assessment
  write.table(rbind.data.frame(df.ssaC, df.ssaG), file = paste0(s.data, 'D_OutS6_LMEM_Reduced.txt'),
              row.names = F, sep = '\t', quote = F)
}
#### Section 7: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs')))

#### PART 6: Calculate nutrient loads -----------------------------------------
#### Section 1: Load location and nutrient data -------------------------------
# Load location data
df.loc <- read.table(paste0(s.data, 'D_Locations.txt'), header = T, sep = '\t', 
                     check.names = F)

# Load data
df.nut <- read.table(paste0(s.data, 'D_Nutrients.txt'), header = T, 
                     sep = '\t', check.names = F)

# Select variables
df.nut <- df.nut[, c('Code', 'NO3-N_AVG', 'NO2-N_AVG', 'NH4-N_AVG', 'PO4-P_AVG')]

# Merge location and nutrient data
df.dat <- merge(df.loc[, c('Code', 'Date', 'Time')], df.nut)

#### Section 2: Identify sampling dates ---------------------------------------
# Measurements in location DC3 in mg/L
df.sub <- df.dat[grepl('DC3', df.dat$Code), ]
df.sub$Code <- substr(df.sub$Code, start = 5, stop = 7)

# Add flow data (hour-specific) in m³/s
# Obtained from: https://generacioncsr.celec.gob.ec/graficasproduccion/
df.sub$Flow <- c(98.34, 47.04, 50.73, 78.97, 41.61, 29.78, 93.39, 259.19)

#### Section 3: Calculate relative flows and loads###################
# Calculations
df.sub <- within(df.sub, {
  FlowRel = Flow / Flow[1] * 100
  `Orthophosphate-P` = `PO4-P_AVG` / `PO4-P_AVG`[1] * FlowRel
  `Nitrite-N` = `NO2-N_AVG` / `NO2-N_AVG`[1] * FlowRel
  `Nitrate-N` = `NO3-N_AVG` / `NO3-N_AVG`[1] * FlowRel
  `Ammonium-N` = `NH4-N_AVG` / `NH4-N_AVG`[1] * FlowRel
})

#### Section 4: Graphical representation#############################
# Create long table
df.plt <- cbind.data.frame(df.sub$Code, stack(df.sub[, c(9:13)]))
names(df.plt) <- c('Time', 'Value', 'Variable')

# Plot relative flow
p.flows <- ggplot(df.plt[df.plt$Variable == 'FlowRel', ], 
                  aes(x = Time, y = Value, group = Variable)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_hline(yintercept = 100, colour = 'grey40', linetype = 'dotted') +
  geom_line(colour = '#702E52', linetype = 'dotted') + 
  geom_point(colour = '#702E52') + 
  geom_text(aes(x = 1.5, y = 300), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(aes(x = 4.5, y = 300), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(aes(x = 7.5, y = 300), size = 3, colour = 'grey60', label = '2025') + 
  scale_x_discrete(labels = rep(c('Jul', 'Oct', 'Jan', 'Apr'), 2)) + 
  scale_y_continuous('Flow relative to T1 [%]', limits = c(0, 300)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black'),
        axis.title.x = element_blank())
p.flows

# Plot nutrient loads
p.loads <- ggplot(df.plt[df.plt$Variable != 'FlowRel', ], 
                  aes(x = Time, y = Value, group = Variable)) + 
  geom_vline(xintercept = 2.5, linetype = 'dotted', colour = 'grey60') + 
  geom_vline(xintercept = 6.5, linetype = 'dotted', colour = 'grey60') + 
  geom_hline(yintercept = 100, colour = 'grey40', linetype = 'dotted') +
  geom_line(aes(colour = Variable), linetype = 'dotted') + 
  geom_point(aes(colour = Variable)) + 
  geom_text(aes(x = 1.5, y = 350), size = 3, colour = 'grey60', label = '2023') + 
  geom_text(aes(x = 4.5, y = 350), size = 3, colour = 'grey60', label = '2024') + 
  geom_text(aes(x = 7.5, y = 350), size = 3, colour = 'grey60', label = '2025') + 
  scale_x_discrete(labels = c('Jul', 'Oct', 'Jan', 'May', 'Jul', 'Oct', 'Jan', 'Apr')) + 
  scale_y_continuous('Load relative to T1 [%]', limits = c(0, 350)) + 
  scale_colour_manual(values = c('firebrick', '#89B374', 'orange', 'navy')) + 
  guides(colour = guide_legend(position = 'inside')) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = 'black'),
        axis.title.x = element_blank(),
        legend.position.inside = c(0.08, 0.78),
        legend.text = element_text(size = rel(0.45)),
        legend.key.size = unit(0.65, 'lines'),
        legend.title = element_blank(),
        legend.background = element_blank())
p.loads

# Combine flows
p.flowLoads <- ggarrange(p.flows, p.loads, ncol = 1)
p.flowLoads

#### Section 5: Save data and graphs ------------------------------------------
if (b.save) {
  # Save data
  write.table(df.sub, file = paste0(s.data, 'D_OutS7_NutrientLoads.txt'), 
              sep = '\t', row.names = F)
  # Save graphs
  tiff(paste0(s.figs, 'F_FigS4_NutrientLoads.tiff'), units = 'mm', width = 160,
       height = 105, res = 300, pointsize = 7)
  plot(p.flowLoads)
  dev.off()
}

#### Section 6: Remove obsolete variables -------------------------------------
rm(list = setdiff(ls(), c('b.save', 's.data', 's.figs')))

#### PART 7: Correlations and PCA ---------------------------------------------
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_DataMerged.txt'), header = T, 
                     sep = '\t', stringsAsFactors = F, check.names = F)

# Exclude oxygen saturation
df.dat <- df.dat %>% 
  select(-DOsat)

# Load info on variables
df.varUnits <- read.table(paste0(s.data, 'D_VarUnits.txt'), header = T,
                          sep = '\t', check.names = F)
df.varUnits$Unit <- gsub('oC', '°C', df.varUnits$Unit)
df.varUnits$VarUnit <- paste0(df.varUnits$Full, ' [', df.varUnits$Unit, ']')

# Stack merged data
df.datL <- cbind.data.frame(df.dat[, 1], stack(df.dat[, 2:ncol(df.dat)]))
names(df.datL) <- c('Code', 'Value', 'Variable')

# Add information on Campaign, City, Region, and Location
df.datL$Campaign <- factor(gsub('.*_', '', df.datL$Code), 
                           levels = c('T1', 'T2', 'T3', 'T4', 'T5', 'T6', 'T7', 'T8'))
df.datL$City <- as.factor(ifelse(grepl('C', df.datL$Code), 'Cuenca', 'Giron'))
df.datL$Region <- as.factor(substring(df.datL$Code, first = 1, last = 2))
df.datL$Location <- factor(gsub('_.*', '', df.datL$Code),
                           levels = c('UC1', 'UC2', 'UC3', 'DC1', 'DC2', 'DC3', 
                                      'UG1', 'UG2', 'UG3', 'DG1', 'DG2', 'DG3'))

#### Section 2: Correlations --------------------------------------------------
# Fill incomplete observations by mean
df.datC <- df.dat
for (i in c(2:ncol(df.datC))) {
  df.datC[is.na(df.datC[, i]), i] <- mean(df.datC[, i], na.rm = T)
}

# Update column names
names(df.datC)[which(names(df.datC) %in% df.varUnits$Variable)] <- 
  df.varUnits$Full[which(df.varUnits$Variable %in% colnames(df.datC))]

# Derive correlation matrix
df.cor <- as.data.frame(cor(df.datC[, -1]))

# Display correlation matrix
heatmap(as.matrix(df.cor), symm = T, margins = c(9, 7))

#### Section 3: Create PCAs ---------------------------------------------------
#### Subsection 1: Create complete PCA ####
# Perform complete PCA and add rownames
o.pcaAll <- prcomp(df.datC[, 2:ncol(df.datC)], scale. = T)
row.names(o.pcaAll$x) <- df.datC$Code

# Extract correlations (aka loadings of standardized data frame)
df.corAll <- as.data.frame(o.pcaAll$rotation %*% diag(o.pcaAll$sdev))
names(df.corAll) <- colnames(o.pcaAll$rotation)

# Extract arrows
df.varAll <- 4 * as.data.frame(o.pcaAll$rotation)
df.varAll$Variable <- row.names(df.varAll)

# Extract locations
df.locAll <- as.data.frame(o.pcaAll$x)
df.locAll$Location <- substring(row.names(df.locAll), first = 1, last = 2)
df.locAll$Time <- gsub('.*_', '', row.names(df.locAll))

# Extract maximal extension
v.lmtAll <- c('X' = 0.01 * ceiling(100 * max(abs(df.locAll$PC1))), 
              'Y' = 0.01 * ceiling(100 * max(abs(df.locAll$PC2))))

# Extract explained variance
v.sdAll <- round(100 * o.pcaAll$sdev^2 / sum(o.pcaAll$sdev^2), 1)

# Plot biplot
p.pcaAll <- ggplot(df.varAll, aes(x = 0, y = 0)) + 
  geom_point() + 
  geom_textsegment(aes(xend = PC1, yend = PC2, label = Variable),
                   arrow = arrow(length = unit(0.15, 'inches')), 
                   colour = 'grey10', size = rel(2)) + 
  geom_point(data = df.locAll, aes(x = PC1, y = PC2, colour = Location, shape = Time)) + 
  geom_text(data = df.locAll, aes(x = PC1, y = PC2, 
                                  label = substring(row.names(df.locAll), first = 1, last = 3), 
                                  colour = Location), nudge_y = -0.15, show.legend = F, size = rel(2)) + 
  geom_hline(yintercept = 0, alpha = 0.2) +
  geom_vline(xintercept = 0, alpha = 0.2) + 
  scale_x_continuous(paste0('PC1 (explained variance: ', v.sdAll[1], '%)'), 
                     limits = c(-0.5, 1) * v.lmtAll[1]) + 
  scale_y_continuous(paste0('PC2 (explained variance: ', v.sdAll[2], '%)'), 
                     limits = c(-1.1, 1.1) * v.lmtAll[2]) + 
  scale_colour_manual(values = c('firebrick', 'orange', '#89B374', 'navy'), 
                      labels = c('Downstream Cuenca', 'Downstream Giron',
                                 'Upstream Cuenca', 'Upstream Giron')) + 
  scale_shape_manual(values = c(15, 16, 17, 18, 3, 4, 8, 9), 
                     labels = c('Time point 1', 'Time point 2', 'Time point 3', 
                                'Time point 4', 'Time point 5', 'Time point 6', 
                                'Time point 7', 'Time point 8')) + 
  ggtitle('Complete dataset') +
  guides(colour = guide_legend(position = 'inside'),
         shape = guide_legend(position = 'inside')) + 
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(colour = 'grey95'),
        legend.text = element_text(size = rel(0.7)),
        legend.title = element_blank(),
        legend.key = element_blank(),
        legend.key.size = unit(7.5, 'lines'),
        legend.spacing.y = unit(0, 'lines'),
        legend.position.inside = c(0.12, 0.775),
        legend.background = element_blank(),
        legend.box.background = element_blank())
p.pcaAll

#### Subsection 2: Create temporally reduced PCA ####
# Stack data, then remove timepoint in code to merge at temporal level
df.pcaL <- cbind.data.frame(df.datC[, 1], stack(df.datC[, -1]))
names(df.pcaL) <- c('Code', 'Value', 'Variable')
df.pcaL$Location <- gsub('_T.', '', df.pcaL$Code)

# Create an average value by combining upstream and downstream sites
df.avg <- df.pcaL[, -1] %>%
  group_by(Variable, Location) %>%
  summarise(Average = mean(Value, na.rm = T),
            SD = sd(Value))

# Convert to dataframe/tibble
df.pcaRed <- as.data.frame(pivot_wider(df.avg, id_cols = Location, 
                                       names_from = Variable, values_from = Average))

# Perform reduced PCA
o.pcaRed <- prcomp(df.pcaRed[, c(2:ncol(df.pcaRed))], scale. = T)
row.names(o.pcaRed$x) <- df.pcaRed$Location

# Extract correlations (aka loadings of standardized data frame)
df.corTmp <- as.data.frame(o.pcaRed$rotation %*% diag(o.pcaRed$sdev))
names(df.corTmp) <- colnames(o.pcaRed$rotation)

# Extract arrows
df.varTmp <- 4 * as.data.frame(o.pcaRed$rotation)
df.varTmp$Variable <- row.names(df.varTmp)

# Extract locations
df.locTmp <- as.data.frame(o.pcaRed$x)
df.locTmp$Location <- gsub('_.*$', '', row.names(df.locTmp))
df.locTmp$Region <- substring(df.locTmp$Location, first = 1, last = 2)

# Extract maximal extension
v.lmtTmp <- c('X' = 0.01 * ceiling(100 * max(abs(df.locTmp$PC1))), 
              'Y' = 0.01 * ceiling(100 * max(abs(df.locTmp$PC2))))

# Extract explained variance
v.sdTmp <- round(100 * o.pcaRed$sdev^2 / sum(o.pcaRed$sdev^2), 1)

# Plot biplot
p.pcaTemporal <- ggplot(df.varTmp, aes(x = 0, y = 0)) + 
  geom_point() + 
  geom_textsegment(aes(xend = -PC1, yend = PC2, label = Variable),
                   arrow = arrow(length = unit(0.1, 'inches')), 
                   colour = 'grey10', size = rel(2)) + 
  geom_text(data = df.locTmp, aes(x = -PC1, y = PC2, 
                                  label = row.names(df.locTmp), 
                                  colour = Region), size = rel(2)) + 
  geom_hline(yintercept = 0, alpha = 0.2) +
  geom_vline(xintercept = 0, alpha = 0.2) + 
  scale_x_continuous(paste0('PC1 (explained variance: ', v.sdTmp[1], '%)'),
                     limits = c(-1, 1) * v.lmtTmp[1]) +
  scale_y_continuous(paste0('PC2 (explained variance: ', v.sdTmp[2], '%)'),
                     limits = c(-1, 1) * v.lmtTmp[2]) +
  scale_colour_manual(values = c('firebrick', 'orange', '#89B374', 'navy'), 
                      labels = c('Downstream Cuenca', 'Downstream Giron',
                                 'Upstream Cuenca', 'Upstream Giron')) + 
  ggtitle('A. Temporally simplified dataset') +
  guides(colour = guide_legend(position = 'inside')) + 
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(colour = 'grey95'),
        legend.text = element_text(size = rel(0.5)),
        legend.title = element_blank(),
        legend.key = element_blank(),
        legend.key.size = unit(0.5, 'lines'),
        legend.spacing.y = unit(0, 'lines'),
        legend.position.inside = c(0.2, 0.9),
        legend.background = element_blank(),
        legend.box.background = element_blank())
p.pcaTemporal

#### Subsection 3: Create spatially reduced PCA ####
# Stack data, then remove number in code to merge at up-/downstream level
df.pcaL <- cbind.data.frame(df.datC[, 1], stack(df.datC[, -1]))
names(df.pcaL) <- c('Code', 'Value', 'Variable')
df.pcaL$Location <- gsub('._', '_', df.pcaL$Code)

# Create an average value by combining upstream and downstream sites
df.avg <- df.pcaL[, -1] %>%
  group_by(Variable, Location) %>%
  summarise(Average = mean(Value, na.rm = T),
            SD = sd(Value))

# Convert to dataframe/tibble
df.pcaRed <- as.data.frame(pivot_wider(df.avg, id_cols = Location, 
                                       names_from = Variable, values_from = Average))

# Perform reduced PCA
o.pcaRed <- prcomp(df.pcaRed[, c(2:ncol(df.pcaRed))], scale. = T)
row.names(o.pcaRed$x) <- df.pcaRed$Location

# Extract correlations (aka loadings of standardized data frame)
df.corSpt <- as.data.frame(o.pcaRed$rotation %*% diag(o.pcaRed$sdev))
names(df.corSpt) <- colnames(o.pcaRed$rotation)

# Extract arrows
df.varSpt <- 4 * as.data.frame(o.pcaRed$rotation)
df.varSpt$Variable <- row.names(df.varSpt)

# Extract locations
df.locSpt <- as.data.frame(o.pcaRed$x)
df.locSpt$Location <- gsub('_.*$', '', row.names(df.locSpt))
df.locSpt$Time <- gsub('.*_', '', row.names(df.locSpt))

# Extract maximal extension
v.lmtSpt <- c('X' = 0.01 * ceiling(100 * max(abs(df.locSpt$PC1))), 
              'Y' = 0.01 * ceiling(100 * max(abs(df.locSpt$PC2))))

# Extract explained variance
v.sdSpt <- round(100 * o.pcaRed$sdev^2 / sum(o.pcaRed$sdev^2), 1)

# Plot biplot
p.pcaSpatial <- ggplot(df.varSpt, aes(x = 0, y = 0)) + 
  geom_point() + 
  geom_textsegment(aes(xend = PC1, yend = PC2, label = Variable),
                   arrow = arrow(length = unit(0.1, 'inches')), 
                   colour = 'grey10', size = rel(2)) + 
  geom_text(data = df.locSpt, aes(x = PC1, y = PC2, 
                                  label = Time, 
                                  colour = Location), size = rel(2)) + 
  geom_hline(yintercept = 0, alpha = 0.2) +
  geom_vline(xintercept = 0, alpha = 0.2) + 
  scale_x_continuous(paste0('PC1 (explained variance: ', v.sdSpt[1], '%)'), 
                     limits = c(-0.5, 1) * v.lmtSpt[1]) + 
  scale_y_continuous(paste0('PC2 (explained variance: ', v.sdSpt[2], '%)'), 
                     limits = c(-1, 1) * v.lmtSpt[2]) + 
  scale_colour_manual(values = c('firebrick', 'orange', '#89B374', 'navy'), guide = 'none') + 
  scale_shape_manual(values = c(15, 16, 17, 18, 3, 4, 8, 9), guide = 'none') + 
  ggtitle('B. Spatially simplified dataset') +
  theme(panel.grid = element_blank(),
        panel.border = element_blank(),
        panel.background = element_rect(colour = 'grey95'))
p.pcaSpatial

#### Subsection 4: Bring plots together ####
p.pcaRed <- ggarrange(p.pcaTemporal, p.pcaSpatial, nrow = 1)

p.pcaRed

#### Section 4: Save data and graphs ------------------------------------------
if (b.save) {
  # Save loadings (check multiplication variable loadings!)
  write.table(df.corTmp, 
              file = paste0(s.data, 'D_Out09_LoadingsSimplifiedTemporalPCA.txt'),
              sep = '\t', row.names = T)
  write.table(df.corSpt, 
              file = paste0(s.data, 'D_Out10_LoadingsSimplifiedSpatialPCA.txt'),
              sep = '\t', row.names = T)
  write.table(df.corAll, 
              file = paste0(s.data, 'D_OutS8_LoadingsCompletePCA.txt'),
              sep = '\t', row.names = T)
  
  # Save graphs
  tiff(paste0(s.figs, 'F_Fig06_PCAReduced.tiff'), units = 'mm', width = 190,
       height = 90, res = 300, pointsize = 1)
  plot(p.pcaRed)
  dev.off()
  tiff(paste0(s.figs, 'F_FigS5_PCAComplete.tiff'), units = 'mm', width = 160,
       height = 120, res = 300, pointsize = 1)
  plot(p.pcaAll)
  dev.off()
}

#### Section 5: Remove obsolete variables -------------------------------------
rm(list = ls())
