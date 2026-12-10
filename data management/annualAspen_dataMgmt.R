### Data management - Aspen Annual Metrics
### Last updated: Dec. 10, 2026
### xprockox@gmail.com

################################################################################
# packages
library(tidyverse)
library(patchwork)

################################################################################
# data import
dat <- read.csv('data/2024-02-25_AspenData_Clean.csv')

################################################################################
# data management

# plot-level annual metrics
dat_plot <- dat %>%
  group_by(year, plot) %>%
  summarise(n_new = sum(new, na.rm = TRUE),
            n_total = sum(tree != 0, na.rm = TRUE),
            n_over_120 = sum(height_cm > 120, na.rm = TRUE),
            .groups = "drop")

# annual metrics across plots
dat2 <- dat_plot %>%
  group_by(year) %>%
  summarise(n_plots = n_distinct(plot),
            
            # mean counts per plot
            n_new_per_plot = mean(n_new),
            n_total_per_plot = mean(n_total),
            n_over_120_per_plot = mean(n_over_120),
            
            # percentiles of stems > 120 cm
            q10_over_120 = quantile(n_over_120, 0.10),
            q20_over_120 = quantile(n_over_120, 0.20),
            q30_over_120 = quantile(n_over_120, 0.30),
            q40_over_120 = quantile(n_over_120, 0.40),
            q50_over_120 = quantile(n_over_120, 0.50),
            q60_over_120 = quantile(n_over_120, 0.60),
            q70_over_120 = quantile(n_over_120, 0.70),
            q80_over_120 = quantile(n_over_120, 0.80),
            q90_over_120 = quantile(n_over_120, 0.90),
            q95_over_120 = quantile(n_over_120, 0.95),
            
            # recruitment prevalence
            prop_plots_over_120 = mean(n_over_120 > 0),
            .groups = "drop")

################################################################################
# data viz

dat2 %>%
  mutate(year = as.numeric(as.character(year))) %>%
  pivot_longer(cols = c(n_new_per_plot,
                        n_total_per_plot),
               names_to = "metric",
               values_to = "value") %>%
  mutate(metric = factor(metric,
                         levels = c("n_total_per_plot",
                                    "n_new_per_plot"),
                         labels = c("Total stems per plot",
                                    "New sprouts per plot"))) %>%
  ggplot(aes(x = year, y = value)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  scale_x_continuous(breaks = seq(1999, 2024, 5)) +
  labs(x = "Year",
       y = "Mean number of stems per plot") +
  theme_bw() +
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        panel.grid.minor = element_blank())

# recruitment magnitude
p1 <- dat2 %>%
  mutate(year = as.numeric(as.character(year))) %>%
  pivot_longer(cols = matches("^q[0-9]+_over_120$"),
               names_to = "percentile",
               values_to = "value") %>%
  mutate(percentile = factor(parse_number(percentile),
                             levels = c(seq(10, 90, 10), 95))) %>%
  ggplot(aes(x = year)) +
  
  # percentiles
  geom_line(aes(y = value,
                color = percentile,
                group = percentile),
            linewidth = 0.8) +
  
  # mean
  geom_line(data = ~ distinct(.x, year, n_over_120_per_plot),
            aes(y = n_over_120_per_plot),
            color = "black",
            linetype = "dashed",
            linewidth = 1.2) +
  
  scale_color_manual(values = c("10" = "#1F78B4",
                                "20" = "#E31A1C",
                                "30" = "#33A02C",
                                "40" = "#FF7F00",
                                "50" = "#6A3D9A",
                                "60" = "#B15928",
                                "70" = "#E7298A",
                                "80" = "#008B8B",
                                "90" = "#757575",
                                "95" = "#B5A000")) +
  scale_x_continuous(breaks = seq(1999, 2024, 5)) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(x = NULL,
       y = "Number of stems > 120 cm per plot",
       color = "Percentile",
       caption = "Dashed black line represents the mean") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.key.width = unit(1.2, "cm"))#,
        #axis.text.x = element_blank(),
        #axis.ticks.x = element_blank())


# recruitment prevalence
p2 <- dat2 %>%
  mutate(year = as.numeric(as.character(year))) %>%
  ggplot(aes(x = year, y = prop_plots_over_120)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1) +
  scale_x_continuous(breaks = seq(1999, 2024, 5)) +
  scale_y_continuous(labels = scales::label_percent(),
                     limits = c(0, 1)) +
  labs(x = "Year",
       y = "Plots with stems > 120 cm (%)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Annual sampling effort
p3 <- dat2 %>%
  mutate(year = as.numeric(as.character(year))) %>%
  ggplot(aes(x = year, y = n_plots)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1) +
  scale_x_continuous(breaks = seq(1999, 2024, 5)) +
  labs(x = "Year",
       y = "Number of plots \n measured") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())


# combine plots
# Combine plots
p1 / p2 / p3 +
  plot_layout(heights = c(2, 1.5, 0.5)) 

################################################################################
# write data
stop("Warning: The following lines will overwrite data. Are you sure you would like to proceed?")

write.csv(dat2, 'data/aspen_annual_data.csv')
################################################################################