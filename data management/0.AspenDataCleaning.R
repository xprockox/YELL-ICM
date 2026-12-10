### Aspen Recovery Analysis - Data Cleaning Script
### Last Updated: Oct. 29, 2026
### Contact: xprockox@gmail.com

#########################################################################################
### packages
library(dplyr)

#########################################################################################
### import data
aspen_dat <- read.csv('data/2024-02-25_AspenData.csv') # height measurements

#########################################################################################
### cleaning

# per Dan's advice here are the plots/years we should remove from our data:
# PLOT 15
# PLOT 34
# PLOT 36, YEAR 2018, STEMS > 300 CM 
aspen_dat_clean <- aspen_dat %>%
  filter(!plot %in% c(15, 34))

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 36 & year == 2018)) # only 5T measured, so can remove all

# create a dummy row (indicating tree = 0) for plot 36, year 2018, so it tracks that
# it was visited, but that there were no stems.
aspen_dat_clean <- rbind(aspen_dat_clean, data.frame(plot = 36, 
                                                     year = 2018, 
                                                     tree = 0,
                                                     new = NA,
                                                     browse_winter = NA,
                                                     cag_cm = NA,
                                                     height_cm = NA))

# also removing the following:

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 14 & year == 2010)) # PLOT 14, YEAR 2010

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 40 & year == 2011)) # PLOT 40, YEAR 2011

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 51 & year == 2014)) # PLOT 51, YEAR 2014

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 53 & year == 2020)) # PLOT 53, YEAR 2020

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 68 & year == 2013)) # PLOT 68, YEAR 2013

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 73 & (year == 2017 | year == 2019 | year == 2021))) # PLOT 73, YEARS 2017, 2019, 2021

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 76 & year == 2020 & height_cm > 500)) # PLOT 76, YEAR 2020, STEMS > 500 CM 
                                                         # (SINGLE LARGE MATURE STEM MEASURED THIS YEAR ONLY)

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 105 & year == 2018)) # PLOT 105, YEAR 2018

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 105 & year == 1999)) # PLOT 105, YEAR 2018

aspen_dat_clean <- aspen_dat_clean %>%
  filter(!(plot == 105 & year == 2006)) # PLOT 105, YEAR 2018


#########################################################################################
### export cleaned data
write.csv(aspen_dat_clean, 'data/2024-02-25_AspenData_Clean.csv')

#########################################################################################