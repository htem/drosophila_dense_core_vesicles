# ------------------------------------------------------------------------------
# Code to visualize manual DCV assessment
# ------------------------------------------------------------------------------


# ------------------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------------------
library(tidyverse)
library(dplyr)
library(ggplot2)

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------
# percentiles associated with shared images
DCV_percentile <- read_delim("input/1000_sample_meta_fafb.csv",
                             col_types = cols(root_783 = col_character(),
                                              old_id = col_character(),
                                              new_id = col_character()),
                             delim = ",")

# assessment file - yes/no
DCV_assessment <- read_delim("input/DCV_assessment_SC_fafb.csv",
                             col_types = cols(root_783 = col_character()),delim = ",")

# classification to review super_class, etc.
classification <- read_delim("input/classification_v783.csv",
                             delim = ",",
                             escape_double = FALSE,
                             col_types = cols(root_id = col_character(), 
                                              flow = col_character()),
                             trim_ws = TRUE)

# ------------------------------------------------------------------------------
# Format & join tables | Review counts by super_class
# ------------------------------------------------------------------------------

# rename id for join
classification <- classification %>%
  rename(root_783 = root_id)

# add meta data to percentile table
joined_data <- DCV_percentile %>%
  left_join(classification, by = "root_783")

# count neurons by super_class
class_counts <- joined_data %>%
  count(super_class, sort = TRUE)
# many optic neurons in the dataset

# count per percentile & super_class
percentile_counts <- joined_data %>%
  count(dcv_score_percentile_100, super_class) %>%
  arrange(dcv_score_percentile_100, desc(n))

# look for duplicates
duplicates <- joined_data %>%
  group_by(root_783) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  arrange(root_783)
# no duplicates

DCV_assessment <- DCV_assessment %>%
  left_join(joined_data, by = c("root_783" = "new_id"))


# ------------------------------------------------------------------------------
# plot
# ------------------------------------------------------------------------------

# 1. Prepare and bin the data explicitly
DCV_plot_data <- DCV_assessment %>%
  # Pivot the assessment columns to long format
  pivot_longer(
    cols = c(Yes, No), 
    names_to = "Response", 
    values_to = "Value"
  ) %>%
  # Filter for only the selected responses
  filter(Value == 1) %>%
  # Explicitly group into bins of 5 (e.g., 0-4, 5-9, ..., 95-99)
  # floor(x/5)*5 maps 0-4 to 0, 5-9 to 5, etc.
  mutate(bin_start = floor(dcv_score_percentile_100 / 5) * 5) %>%
  # Ensure the categories appear in a logical order in the legend
  mutate(Response = factor(Response, levels = c("Yes", "No")))

# 2. Create the aesthetically pleasing plot
ggplot(DCV_plot_data, aes(x = bin_start, fill = Response)) +
  geom_bar(
    width = 4.5,          # Leaves a small gap between bars for a cleaner look
    color = "white",      # Adds a subtle border to separate stacked segments
    linewidth = 0.2
  ) +
  # Use a professional color palette (Soft Green, Muted Yellow, Soft Red)
  scale_fill_manual(values = c(
    "Yes"   = "#69b3a2", 
    "No"    = "#ff6f69"
  )) +
  # Fix X-axis breaks to match the bins
  scale_x_continuous(
    breaks = seq(0, 95, by = 10),
    labels = function(x) paste0(x, "-", x + 4) # Optional: labels as ranges
  ) +
  # Polish the theme
  theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),         # Remove clutter
    panel.grid.major.x = element_blank(),       # Focus on horizontal lines for scale
    legend.position = "top",                    # Move legend to top
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 15)),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40")
  ) +
  labs(
    title = "DCV assessment",
    # subtitle = "Aggregated into bins of 5 percentile units",
    x = "DCV Score Percentile Group",
    y = "Neuron count",
    fill = "Category:"
  )


