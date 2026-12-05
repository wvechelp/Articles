###############################################################################
# Script developed for the cleaning and analysis of hydrological data from 
# CELEC (https://generacioncsr.celec.gob.ec/graficasproduccion/) to illustrate 
# observed droughts and identify the moments with the strongest impact. The 
# data files were individually downloaded prior to merging and analysis. These 
# analyses include (1) Paute flow 2023-2025 versus flow 2000-2022, (2) Mazar 
# level 2023-2025 versus 2010-2022, and (3) Minas level 2023-2025 versus 
# 2019-2022.
# 
# Contact: Wout Van Echelpoel - Last update: 10/2026
###############################################################################

#### PART 0: Setting up -------------------------------------------------------
#### Section 1: Identify packages --------------------------------------------
# install.packages('dplyr') # To work with pipes
# install.packages('ggplot2') # To create plots
# install.packages('ggpubr') # To bring plots together

#### Section 2: Load libraries ------------------------------------------------
library(dplyr)
library(ggplot2)
library(ggpubr)

#### Section 3: Specify folder environment ------------------------------------
# Add Figure folder and specify paths
if (!dir.exists('Figures')) dir.create('Figures')
s.data <- './Data/'
s.figs <- './Figures/'

#### Section 4: (De)activate output -------------------------------------------
b.save <- T

#### PART 1: Analyse reservoir data -------------------------------------------
# REMARK: The analyses performed here start from daily hydrological data from 
# the CELEC website (see header) that has already been brought together to a 
# single time series. No additional cleaning or analyses was performed on the 
# data.
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_HydrologyCELEC_DMY.txt'),
                     header = T, check.names = F, sep = '\t')

# Change date-column in actual Date
df.dat$Date <- as.Date(df.dat$Date, format = '%Y-%m-%d')

#### Section 2: Prepare data set ----------------------------------------------
# Add month/year and calculate average values
df.avg <- df.dat %>%
  mutate(Month = format(Date, '%m'),
         Year = format(Date, '%Y')) %>% 
  select(-Date) %>% 
  group_by(Month, Year) %>% 
  summarise(across(everything(), \(x) mean(x, na.rm = T))) %>% 
  as.data.frame()

# Define dates and labels
df.avg <- df.avg %>% 
  mutate(Date = as.Date(paste('01', Month, Year, sep = '/'), format = '%d/%m/%Y')) %>% 
  mutate(Month = format(Date, '%b'))

#### Section 3: Calculate monthly flow stats (06/2003-05/2022) ----------------
# Split in reference and two analysis years
df.ref <- df.avg[df.avg$Date > as.Date('31/05/2003', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2023', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CaudalCuencaPaute')]
df.lst <- df.avg[df.avg$Date > as.Date('31/05/2023', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2025', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CaudalCuencaPaute')]

# Calculate monthly statistics of reference period, year one and year two
df.mnth <- df.ref %>%
  group_by(Month) %>%
  summarise(Min = min(CaudalCuencaPaute, na.rm = T),
            Q1 = quantile(CaudalCuencaPaute, 0.25, na.rm = T),
            Median = median(CaudalCuencaPaute, na.rm = T),
            Q3 = quantile(CaudalCuencaPaute, 0.75, na.rm = T),
            Max = max(CaudalCuencaPaute, na.rm = T),
            Mean = mean(CaudalCuencaPaute, na.rm = T),
            SD = sd(CaudalCuencaPaute, na.rm = T))
df.one <- df.lst[df.lst$Date <= as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CaudalCuencaPaute, na.rm = T))
df.two <- df.lst[df.lst$Date > as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CaudalCuencaPaute, na.rm = T))

# Plot
df.mnth$Month <- factor(df.mnth$Month, c('Jun', 'Jul', 'Aug', 'Sept', 'Oct', 'Nov', 
                                         'Dec', 'Jan', 'Feb', 'Mar', 'Apr', 'May'))
p.flows <- ggplot(df.mnth, aes(x = Month, group = 1)) + 
  # Add areas (first largest)
  geom_area(aes(y = Max), fill = 'grey95') + 
  geom_area(aes(y = Q3), fill = 'grey85') + 
  geom_area(aes(y = Q1), fill = 'grey95') + 
  geom_area(aes(y = Min), fill = 'white') + 
  # Add lines
  geom_line(aes(y = Median), color = 'black', lwd = 1) + 
  geom_line(aes(y = Q3), color = 'grey40', linetype = 'dashed') + 
  geom_line(aes(y = Q1), color = 'grey40', linetype = 'dashed') + 
  # Add latest data
  geom_line(data = df.one, aes(y = Mean), color = 'firebrick', lwd = 1) + 
  geom_line(data = df.two, aes(y = Mean), color = 'navy', lwd = 1) + 
  # Change labels
  ggtitle('Flow of the Paute river', 
          subtitle = 'Including flows in 06/2023-05/2024 (red line) and 06/2024-05/2025 (blue line)') + 
  scale_y_continuous('Flow [m³/s]') + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.title.x = element_blank())
p.flows

#### Section 4: Calculate monthly Mazar level (06/2010-05/2023) ---------------
# Split in reference and two analysis years
df.ref <- df.avg[df.avg$Date > as.Date('31/05/2010', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2023', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CotaMaz')]
df.lst <- df.avg[df.avg$Date > as.Date('31/05/2023', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2025', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CotaMaz')]

# Calculate monthly statistics of reference period, year one and year two
df.mnth <- df.ref %>%
  group_by(Month) %>%
  summarise(Min = min(CotaMaz, na.rm = T),
            Q1 = quantile(CotaMaz, 0.25, na.rm = T),
            Median = median(CotaMaz, na.rm = T),
            Q3 = quantile(CotaMaz, 0.75, na.rm = T),
            Max = max(CotaMaz, na.rm = T),
            Mean = mean(CotaMaz, na.rm = T),
            SD = sd(CotaMaz))
df.one <- df.lst[df.lst$Date <= as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CotaMaz, na.rm = T))
df.two <- df.lst[df.lst$Date > as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CotaMaz, na.rm = T))

# Plot
df.mnth$Month <- factor(df.mnth$Month, c('Jun', 'Jul', 'Aug', 'Sept', 'Oct', 'Nov', 
                                         'Dec', 'Jan', 'Feb', 'Mar', 'Apr', 'May'))
p.mazar <- ggplot(df.mnth, aes(x = Month, group = 1)) + 
  # Add areas (first largest)
  geom_area(aes(y = Max), fill = 'grey95') + 
  geom_area(aes(y = Q3), fill = 'grey85') + 
  geom_area(aes(y = Q1), fill = 'grey95') + 
  geom_area(aes(y = Min), fill = 'white') + 
  # Add lines
  geom_line(aes(y = Median), color = 'black', lwd = 1) + 
  geom_line(aes(y = Q3), color = 'grey40', linetype = 'dashed') + 
  geom_line(aes(y = Q1), color = 'grey40', linetype = 'dashed') + 
  # Add latest data
  geom_line(data = df.one, aes(y = Mean), color = 'firebrick', lwd = 1) + 
  geom_line(data = df.two, aes(y = Mean), color = 'navy', lwd = 1) + 
  # Change labels
  ggtitle('Water level of the Mazar reservoir',
          subtitle = 'Including levels in 06/2023-05/2024 (red line) and 06/2024-05/2025 (blue line)') +
  scale_y_continuous('Water level [m a.s.l.]') + 
  coord_cartesian(ylim = c(2100, 2160)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.title.x = element_blank())
p.mazar

#### Section 5: Calculate monthly Minas level (06/2019-05/2023) ---------------
# Split in reference and two analysis years
df.ref <- df.avg[df.avg$Date > as.Date('31/05/2019', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2023', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CotaMsf')]
df.lst <- df.avg[df.avg$Date > as.Date('31/05/2023', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2025', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CotaMsf')]

# Calculate monthly statistics of reference period, year one and year two
df.mnth <- df.ref %>%
  group_by(Month) %>%
  summarise(Min = min(CotaMsf, na.rm = T),
            Q1 = quantile(CotaMsf, 0.25, na.rm = T),
            Median = median(CotaMsf, na.rm = T),
            Q3 = quantile(CotaMsf, 0.75, na.rm = T),
            Max = max(CotaMsf, na.rm = T),
            Mean = mean(CotaMsf, na.rm = T),
            SD = sd(CotaMsf))
df.one <- df.lst[df.lst$Date <= as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CotaMsf, na.rm = T))
df.two <- df.lst[df.lst$Date > as.Date('31/05/2024', format = '%d/%m/%Y'), ] %>% 
  group_by(Month) %>%
  summarise(Mean = mean(CotaMsf, na.rm = T))

# Plot
df.mnth$Month <- factor(df.mnth$Month, c('Jun', 'Jul', 'Aug', 'Sept', 'Oct', 'Nov', 
                                         'Dec', 'Jan', 'Feb', 'Mar', 'Apr', 'May'))
p.minas <- ggplot(df.mnth, aes(x = Month, group = 1)) + 
  # Add areas (first largest)
  geom_area(aes(y = Max), fill = 'grey95') + 
  geom_area(aes(y = Q3), fill = 'grey85') + 
  geom_area(aes(y = Q1), fill = 'grey95') + 
  geom_area(aes(y = Min), fill = 'white') + 
  # Add lines
  geom_line(aes(y = Median), color = 'black', lwd = 1) + 
  geom_line(aes(y = Q3), color = 'grey40', linetype = 'dashed') + 
  geom_line(aes(y = Q1), color = 'grey40', linetype = 'dashed') + 
  # Add latest data
  geom_line(data = df.one, aes(y = Mean), color = 'firebrick', lwd = 1) + 
  geom_line(data = df.two, aes(y = Mean), color = 'navy', lwd = 1) + 
  # Change labels
  ggtitle('Water level of the Minas San Francisco reservoir',
          subtitle = 'Including levels in 06/2023-05/2024 (red line) and 06/2024-05/2025 (blue line)') +
  scale_y_continuous('Water level [m a.s.l.]') + 
  coord_cartesian(ylim = c(775, 795)) + 
  theme_bw() + 
  theme(panel.grid = element_blank(),
        axis.title.x = element_blank())
p.minas

#### Section 5: Save data and graphs ------------------------------------------
if (b.save) {
  # Save graphs
  tiff(filename = paste0(s.figs, 'F_Fig02_FlowPauteLevelMazar.tiff'), res = 300, 
       units = 'mm', width = 190, height = 180, pointsize = 7)
  plot(ggarrange(p.flows, p.mazar, p.minas, nrow = 3, align = 'v'))
  dev.off()
}

#### Section 6: Remove obsolete variables -------------------------------------
rm()

#### PART 2: Calculate drought index for Paute --------------------------------
#### Section 1: Load data and define constants --------------------------------
# Read data
df.dat <- read.table(paste0(s.data, 'D_HydrologyCELEC_DMY.txt'),
                     header = T, check.names = F, sep = '\t')

# Change date-column in actual Date
df.dat$Date <- as.Date(df.dat$Date, format = '%Y-%m-%d')

#### Section 2: Prepare data set ----------------------------------------------
# Add month/year and calculate average values
df.avg <- df.dat %>%
  mutate(Month = format(Date, '%m'),
         Year = format(Date, '%Y')) %>% 
  select(-Date) %>% 
  group_by(Month, Year) %>% 
  summarise(across(everything(), \(x) mean(x, na.rm = T))) %>% 
  as.data.frame()

# Define dates and labels
df.avg <- df.avg %>% 
  mutate(Date = as.Date(paste('01', Month, Year, sep = '/'), format = '%d/%m/%Y')) %>% 
  mutate(Month = format(Date, '%b'))

#### Section 3: Calculate monthly flow stats (06/2003-05/2022) ----------------
# Split in reference and two analysis years
df.ref <- df.avg[df.avg$Date > as.Date('31/05/2003', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2023', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CaudalCuencaPaute')]
df.lst <- df.avg[df.avg$Date > as.Date('31/05/2023', format = '%d/%m/%Y') & 
                   df.avg$Date <= as.Date('31/05/2025', format = '%d/%m/%Y'), 
                 c('Date', 'Month', 'CaudalCuencaPaute')]

# Fit gamma distribution on the reference period for each calendar month
df.par <- df.ref %>% 
  group_by(Month) %>% 
  summarise(Shape = MASS::fitdistr(CaudalCuencaPaute[!is.na(CaudalCuencaPaute)], 
                                   'gamma')$estimate['shape'],
            Rate  = MASS::fitdistr(CaudalCuencaPaute[!is.na(CaudalCuencaPaute)], 
                                   'gamma')$estimate['rate'])

# Bring reference and study years together
df.all <- bind_rows(
  df.ref %>% mutate(Period = 'Reference'),
  df.lst %>% mutate(Period = ifelse(Date <= as.Date('31/05/2024', format = '%d/%m/%Y'), 
                                    'Year 1', 'Year 2'))
) %>% 
  left_join(df.par, by = 'Month') %>% 
  arrange(Date)

# Calculate cumulative probability and SSI (standardized streamflow index)
df.all <- df.all %>% 
  mutate(Prob = pgamma(CaudalCuencaPaute, shape = Shape, rate = Rate),
         Prob = pmin(pmax(Prob, 0.001), 0.999),
         SSI  = qnorm(Prob))

# Classes follow the commonly used SSI thresholds
df.all <- df.all %>% 
  mutate(Class = cut(SSI, 
                     breaks = c(-Inf, -2, -1.5, -1, 1, 1.5, 2, Inf),
                     labels = c('Extreme drought', 'Severe drought', 'Moderate drought',
                                'Normal', 
                                'Moderately wet', 'Very wet', 'Extremely wet'),
                     right = TRUE),
         Dry = SSI <= -1)

# Drought EVENT requires at least three consecutive dry months (SSI <= -1)
df.all <- df.all %>% 
  group_by(Period) %>% 
  arrange(Date, .by_group = TRUE) %>% 
  mutate(Run = with(rle(Dry), rep(lengths, lengths)),
         Drought = Dry & Run >= 3) %>% 
  ungroup() %>% 
  select(-Run) %>% 
  as.data.frame()

df.drought <- df.all %>% 
  group_by(Period) %>% 
  summarise(Months = n(),
            MeanSSI = mean(SSI, na.rm = T),
            MinSSI = min(SSI, na.rm = T),
            DryMonths = sum(Dry, na.rm = T),
            DroughtMonths = sum(Drought, na.rm = T),
            PctDrought = 100 * DroughtMonths / Months) %>% 
  as.data.frame()

# Number of months in each class per period
df.class <- table(df.all$Period, df.all$Class)

#### Section 4: Plot SSI and classes ------------------------------------------
# Prepare plotting data: one value per month and period
df.plt <- df.all %>% 
  filter(Period != 'Reference') %>% 
  group_by(Period, Month) %>% 
  summarise(SSI = mean(SSI, na.rm = T), .groups = 'drop') %>% 
  mutate(Month = factor(Month, levels = c('Jun', 'Jul', 'Aug', 'Sept', 'Oct', 'Nov', 
                                          'Dec', 'Jan', 'Feb', 'Mar', 'Apr', 'May')),
         Period = factor(Period, levels = c('Reference', 'Year 1', 'Year 2'))) %>% 
  as.data.frame()

# Class boundaries and class labels (for secondary axis)
v.brk <- c(-2, -1.5, -1, 1, 1.5, 2)
v.mid <- c(-2.5, -1.75, -1.25, 0, 1.25, 1.75, 2.5)
v.lbl <- c('Extreme drought', 'Severe drought', 'Moderate drought', 'Normal',
           'Moderately wet', 'Very wet', 'Extremely wet')

# Make plot
p.ssi <- ggplot(df.plt, aes(x = Month, y = SSI, colour = Period, group = Period)) +
  geom_hline(yintercept = v.brk, linetype = 'dashed', colour = 'grey50', 
             linewidth = 0.4) +
  geom_hline(yintercept = 0, colour = 'grey30', linewidth = 0.4) +
  geom_line(linewidth = 1) +
  geom_point(size = 2) +
  scale_colour_manual(values = c('Year 1' = 'firebrick', 
                                 'Year 2' = 'navy')) +
  scale_y_continuous(name = 'SSI [-]', breaks = seq(-3, 3, 1),
                     sec.axis = dup_axis(name = NULL, breaks = v.mid, 
                                         labels = v.lbl)) +
  coord_cartesian(ylim = c(-3, 3)) +
  labs(x = NULL, colour = NULL) +
  theme_bw() +
  theme(legend.position = 'none',
        panel.grid = element_blank(),
        axis.text = element_text(colour = 'black'))

p.ssi

#### Section 5: Save data and graphs ------------------------------------------
if (b.save) {
  # Save graphs
  tiff(filename = paste0(s.figs, 'F_Fig03_PauteStreamflowIndex.tiff'), res = 300, 
       units = 'mm', width = 160, height = 60, pointsize = 7)
  plot(p.ssi)
  dev.off()
}

#### Section 6: Remove obsolete variables -------------------------------------
rm(list = ls())
