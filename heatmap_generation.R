# --- Required Packages ---
library(ggplot2)        # A popular package for creating visually appealing plots and graphs.
library(dplyr)          # Provides tools for data manipulation and analysis using pipe-friendly functions.
library(tidyr)          # Helps tidy up and reshape data for visualization or analysis.
library(patchwork)      # Enables combining multiple ggplot objects into composite plots.
library(viridis)        # Offers perceptually uniform color palettes for plots.
library(rlang)          # Provides tools for programming with R, including symbols and expressions.
library(forcats)        # Contains functions for manipulating factors in a user-friendly way.
library(ggtext)         # Allows rendering of rich text elements (e.g., markdown) in ggplots.

# ---- Load data and variables -----
source("prep_data.R")                        # Loads a custom R script (`prep_data.R`) for data preparation.
prep <- prep_data(use_case = "hurricane")   # Calls the function to prepare data for the "hurricane" use case.
df <- prep[[1]]                             # Extracts the prepared dataset (`df`) for analysis.
outcome_var <- prep[[2]]                    # Defines the name of the outcome variable (dependent variable).
strip_vars <- prep[[4]]                     # Retrieves the vector of variable names representing the analytical decisions
variable_labels <- prep[[5]]                # Obtains labels for these decision variables for use in visualizations.

# --- Binning Setup ---
n_bins <- 20                                # Specifies the number of bins for dividing the outcome variable.
x_min <- min(df[[outcome_var]], na.rm = TRUE) # Finds the minimum value of the outcome variable (ignoring missing values).
x_max <- max(df[[outcome_var]], na.rm = TRUE) # Finds the maximum value of the outcome variable (ignoring missing values).
x_buffer <- 0.1 * (x_max - x_min)           # Adds a 10% buffer to the range for better plot scaling.
common_xlim <- c(x_min, x_max + x_buffer)   # Defines the common X-axis limits for visualizations (with buffer).
breaks <- seq(x_min, x_max, length.out = n_bins + 1) # Creates evenly spaced breaks for binning the outcome variable.

# Assign outcome bin
bin_mids <- head(breaks, -1) + diff(breaks) / 2 # Calculates the midpoints of the bins for reference.
df <- df %>% mutate(outcome_bin = cut(.data[[outcome_var]], breaks = breaks, include.lowest = TRUE)) # Bins the outcome variable and adds a new column (`outcome_bin`) to the dataset.

# --- Fit Linear Model ---
reg_formula <- as.formula(paste(outcome_var, "~", paste(strip_vars, collapse = " + "))) # Constructs a regression formula, linking the outcome variable to the strip variables.
lm_model <- lm(reg_formula, data = df)  # Fits a linear regression model using the formula and dataset.
coefs <- coef(lm_model)                # Extracts the coefficients (estimates) from the fitted model.

# Format coefficients
tidy_coefs <- tibble::enframe(coefs, name = "term", value = "estimate") %>% # Converts the coefficients into a tidy format (data frame).
  filter(term != "(Intercept)") %>%    # Filters out the intercept term, since it doesn't represent a variable's effect.
  rowwise() %>%                        # Applies row-wise operations for adding variable and level information.
  mutate(
    var = strip_vars[which.max(sapply(strip_vars, function(v) startsWith(term, v)))], # Maps the coefficient term to its associated variable.
    level = trimws(sub(paste0("^", var), "", term)) # Extracts the factor level from the term (removing the variable prefix).
  ) %>%
  ungroup()                          # Returns the data frame to its ungrouped state.

# Reorder factor levels based on effect size
for (var in strip_vars) {
  ref_level <- levels(df[[var]])[1] # Identifies the reference (base) level for the factor variable.
  coef_sub <- tidy_coefs %>% filter(var == !!var & level != ref_level) %>% # Filters coefficients specific to the variable (excluding the reference level).
    arrange(desc(abs(estimate))) %>% pull(level) # Orders the factor levels based on the absolute effect size of their coefficients.
  df[[var]] <- factor(df[[var]], levels = unique(c(ref_level, coef_sub))) # Reorders factor levels in the dataset based on effect size.
}

# Label formatting for plot text
label_lookup <- tidy_coefs %>%
  mutate(
    rounded = round(estimate, 2), # Rounds the effect estimates to two decimal places for better readability on the plot.
    label_text = case_when(      # Generates text labels based on the sign and magnitude of the effect estimates.
      rounded > 0 ~ paste0("'+", formatC(rounded, format = "f", digits = 2), "'"), # Positive effects are prefixed with "+ ".
      rounded < 0 ~ paste0("'", formatC(rounded, format = "f", digits = 2), "'"),  # Negative effects are displayed as-is.
      TRUE ~ "'0.00'"           # "0.00" for effects that are exactly or nearly zero.
    )
  ) %>% select(var, level, label_text) # Selects only relevant columns for later use in visualization.

# Add reference labels
ref_labels <- lapply(strip_vars, function(var) {
  base_level <- levels(df[[var]])[1] # Identifies the base level for each categorical variable.
  tibble(var = var, level = base_level, label_text = "Ref.") # Generates a reference label ("Ref.") for the base level.
}) %>% bind_rows()                 # Combines the reference labels for all variables into a single data frame.

label_lookup <- bind_rows(label_lookup, ref_labels) # Combines effect labels and reference labels for later lookup.

# --- Variable Influence Ordering ---
influence_scores <- tidy_coefs %>%
  group_by(var) %>%                # Groups coefficients by variable.
  summarise(max_abs_effect = max(abs(estimate), na.rm = TRUE)) %>% # Calculates the maximum absolute effect size for each variable.
  arrange(desc(max_abs_effect))    # Orders variables based on their importance (effect size).

strip_vars <- influence_scores$var  # Updates the order of `strip_vars` based on the computed influence scores.


# --- Heatmap Strip Generator ---
# Defines a function to generate heatmap strips for visualizing the distribution of a variable across outcome bins.
generate_heatmap_strip <- function(df, varname, outcome_var, breaks, base_color, var_label) {
  var_sym <- sym(varname) # Converts the variable name into a symbol for tidy evaluation (programmatic reference).
  out_sym <- sym(outcome_var) # Converts the outcome variable name into a symbol for programmatic manipulation.
  x_label_pos <- x_max + 0.01 * (x_max - x_min) # Sets the position for labels on the X-axis slightly outside the plot bounds.
  df <- df %>% mutate(!!var_sym := df[[varname]]) # Ensures the variable is included in the data frame for manipulation.
  original_levels <- levels(df[[varname]]) # Extracts the original factor levels of the variable.
  first_level <- original_levels[1] # Identifies the first (reference) level of the variable for labeling.

  heatmap_data <- df %>%
    mutate(outcome_bin = cut(!!out_sym, breaks = breaks, include.lowest = TRUE)) %>% # Bins the outcome variable using defined breaks and adds it to the data frame.
    count(outcome_bin, !!var_sym) %>% # Counts occurrences of each variable level within the outcome bins.
    group_by(outcome_bin) %>% # Groups data by outcome bins for proportion calculations.
    mutate(prop = n / sum(n)) %>% # Calculates proportions within each bin, normalized to sum to 1 in each bin group.
    ungroup() %>% # Removes the grouping to continue processing.
    complete(outcome_bin, !!var_sym, fill = list(prop = 0)) %>% # Ensures all possible combinations of outcome bins and variable levels exist, filling missing entries with zeros.
    mutate(
      bin_index = as.integer(outcome_bin), # Converts the outcome bins into integer indices.
      xmin = breaks[bin_index], # Defines the left boundary of each bin for visualization.
      xmax = breaks[bin_index + 1], # Defines the right boundary of each bin for visualization.
      !!var_sym := factor(!!var_sym, levels = levels(df[[varname]])) # Ensures factor levels match their original ordering.
    )

  heatmap_data <- add_variable_label_row(heatmap_data, varname, base_color, var_label) # Adds a custom row for the variable label in the heatmap data.

  label_data <- heatmap_data %>%
    filter(!is.na(!!var_sym), !is.na(prop)) %>% # Filters out rows where variable levels or proportions are missing/NA.
    distinct(!!var_sym) %>% # Selects unique levels of the variable for labeling.
    mutate(var = varname) %>% # Associates the variable name with its levels for joining with labels.
    rename(level_name = !!var_sym) %>% # Renames the key column to `level_name` for compatibility with label lookup.
    left_join(label_lookup, by = c("var", "level_name" = "level")) %>% # Joins precomputed label lookup data containing effect estimates and reference labels.
    mutate(
      label_text = ifelse(label_text == "Ref.", "italic('Ref.')", label_text), # Formats the label for the reference level as italic text for the plot.
      !!var_sym := factor(level_name, levels = levels(heatmap_data[[varname]])) # Ensures factor levels in the data match the original ordering.
    )

  # Initiates a ggplot object to create the heatmap. The Y-axis corresponds to variable levels, and the fill represents proportions.
  ggplot(heatmap_data, aes(y = !!var_sym, fill = prop)) +
    # Adds rectangles for each combination of bins and levels, colored based on proportions.
    geom_rect(aes(xmin = xmin, xmax = xmax, ymin = as.numeric(!!var_sym) - 0.5, ymax = as.numeric(!!var_sym) + 0.5), color = NA) +
    # Adds text labels for each variable level, including effect estimates or "Ref." labels, positioned outside the plot.
    geom_text(data = label_data, aes(y = !!var_sym, label = label_text), x = x_label_pos, inherit.aes = FALSE, hjust = 0, size = 3, parse = TRUE) +
    # Uses a gradient color scale, transitioning from white (low proportions) to `base_color` (high proportions).
    scale_fill_gradient(low = "white", high = base_color, na.value = NA) +
    # Sets the X-axis limits based on the global range across all strips while preventing expansions.
    scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
    # Formats the labels: bold for variable name, italicized for the base level, and normal for others.
    scale_y_discrete(
      labels = function(labs) {
        labs <- ifelse(labs == "label", paste0("**", var_label, "**"),
                       ifelse(labs == first_level, paste0("*", labs, "*"), labs))
        return(labs)
      },
      expand = c(0, 0) # Prevents expansion of the Y-axis while customizing labels for the variable (bold/italic styling).
    ) +
    # Ensures consistent X-axis limits across all strips, using precomputed `common_xlim`.
    coord_cartesian(xlim = common_xlim) +
    # Applies a minimalistic theme to the plot with a base font size of 10 for elements.
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "none", # Hides the legend, as proportions are visually represented directly on the plot.
      axis.text.x = element_blank(), # Removes text labels on the X-axis for a cleaner appearance.
      axis.ticks.x = element_blank(), # Removes ticks on the X-axis for simplicity.
      axis.title.y = element_blank(), # Removes Y-axis title to avoid redundant information.
      axis.text.y = element_markdown(), # Enables Markdown formatting for Y-axis labels (e.g., bold or italicized text).
      panel.grid = element_blank(), # Removes grid lines for a cleaner heatmap presentation.
      plot.margin = margin(0, 20, 0, 10) # Sets custom plot margins for spacing.
    )
}

# --- Add Variable Label Row Helper ---
# Defines a helper function to add a label row to the variable's heatmap data for labeling purposes.
add_variable_label_row <- function(data, varname, base_color, var_label) {
  orig_levels <- levels(data[[varname]]) # Extracts the original factor levels of the variable.
  # Creates a new level order, placing the label row ("label") at the last position in the reversed order.
  new_levels <- rev(c("label", orig_levels))
  # Updates the variable's factor levels to include the new levels for labeling.
  data[[varname]] <- factor(data[[varname]], levels = new_levels)
  # Creates a data frame for the label row with placeholder values (missing for most columns except "xmin" and "xmax").
  label_row <- data.frame(outcome_bin = NA, prop = NA, xmin = x_min, xmax = x_max, level = 0)
  # Assigns the `label` level to the `varname` column in the label row.
  label_row[[varname]] <- factor("label", levels = new_levels)
  # Ensures all extra columns present in the original dataset are added to the label row with NA values as placeholders.
  for (col in setdiff(names(data), names(label_row))) label_row[[col]] <- NA
  # Combines the label row with the original data, ensuring their columns align.
  bind_rows(label_row[, names(data)], data)
}

# Generates a set of perceptually uniform colors (using the `viridis` package) for use in the heatmaps.
# Each variable gets a unique color based on the number of `strip_vars`.
base_colors <- viridis(length(strip_vars), option = "D")

# Iterates over the list of variables (`strip_vars`) and their associated colors (`base_colors`) to create heatmap strips for each.
heatmap_strips <- Map(function(varname, base_color) {
  # Retrieves the corresponding label for the variable (to use for visual annotations).
  var_label <- variable_labels[[varname]]

  # Calls the `generate_heatmap_strip` function to create the heatmap for the variable using its associated color and label.
  generate_heatmap_strip(df, varname, outcome_var, breaks, base_color, var_label)
}, varname = strip_vars, base_color = base_colors)
