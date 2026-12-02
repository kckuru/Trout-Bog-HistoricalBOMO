
#############################################################
# INTERANNUAL CHANGES IN THERMAL STRATIFICATION IN TROUT BOG
# Temperature profiles and thermocline characteristics
# 2018–2026
#############################################################

# -------------------------------------------------------
# LIBRARIES
# -------------------------------------------------------

library(tidyverse)
library(lubridate)
library(here)
library(patchwork)


# -------------------------------------------------------
# COLOR PALETTE
# -------------------------------------------------------

year_colors <- c(
  "2018" = "#2166AC",
  "2019" = "#3D8DC1",
  "2020" = "#5FA8C9",
  "2021" = "#7FB7B0",
  "2022" = "#A6B889",
  "2023" = "#C4A66A",
  "2024" = "#B87832",
  "2025" = "#8C510A",
  "2026" = "#654321"
)

col_trend <- "#5C3A1E"


# -------------------------------------------------------
# PLOT THEME
# -------------------------------------------------------

theme_profile <- theme_minimal(base_size = 13) +
  theme(
    plot.title       = element_text(face = "bold", hjust = 0.5, size = 13),
    axis.text        = element_text(color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "gray90"),
    panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.4),
    legend.position  = "right"
  )


# -------------------------------------------------------
# DATA LOADING
# -------------------------------------------------------

read_trout_bog_data <- function(folder_path) {
  
  files <- list.files(
    here(folder_path),
    pattern = "Trout_Bog.*\\.csv$",
    full.names = TRUE
  )
  
  data_list <- lapply(files, function(file) {
    
    tryCatch({
      
      df <- read_csv(
        file,
        show_col_types = FALSE,
        col_types = cols(.default = "c")
      )
      
      # Standardize Date and Time column names
      if ("DATE" %in% names(df) && !"Date" %in% names(df)) {
        df <- rename(df, Date = DATE)
      }
      
      if ("TIME" %in% names(df) && !"Time" %in% names(df)) {
        df <- rename(df, Time = TIME)
      }
      
      # Handle temperature recorded in Fahrenheit
      if ("Temp (°F)" %in% names(df) && !"Temp" %in% names(df)) {
        df <- df %>%
          mutate(Temp = (as.numeric(`Temp (°F)`) - 32) * 5/9)
      }
      
      # Convert measurement columns to numeric
      numeric_cols <- c("Depth", "Turbidity", "Temp", "ODO", "ORP")
      
      for (col in numeric_cols) {
        if (col %in% names(df)) {
          df[[col]] <- as.numeric(df[[col]])
        }
      }
      
      df %>%
        mutate(file_name = basename(file))
      
    }, error = function(e) {
      
      message(paste("Error reading", file, ":", e$message))
      NULL
      
    })
    
  })
  
  bind_rows(data_list)
}


# -------------------------------------------------------
# COMBINE ALL YEARS
# -------------------------------------------------------

all_data <- bind_rows(
  
  read_trout_bog_data("2018_data") %>% mutate(year = "2018"),
  read_trout_bog_data("2019_data") %>% mutate(year = "2019"),
  read_trout_bog_data("2020_data") %>% mutate(year = "2020"),
  read_trout_bog_data("2021_data") %>% mutate(year = "2021"),
  read_trout_bog_data("2022_data") %>% mutate(year = "2022"),
  read_trout_bog_data("2023_data") %>% mutate(year = "2023"),
  read_trout_bog_data("2024_data") %>% mutate(year = "2024"),
  read_trout_bog_data("2025_data") %>% mutate(year = "2025"),
  read_trout_bog_data("2026_data") %>% mutate(year = "2026")
  
) %>%
  
  mutate(
    datetime  = mdy_hms(paste(Date, Time), quiet = TRUE),
    date_only = as.Date(datetime)
  ) %>%
  
  filter(
    !is.na(Temp),
    !is.na(Depth)
  )


# -------------------------------------------------------
# FILTER: LATEST AUGUST SAMPLING DATE PER YEAR
# -------------------------------------------------------

latest_aug_dates <- all_data %>%
  
  filter(month(date_only) == 8) %>%
  
  group_by(year) %>%
  
  summarise(
    latest_aug = max(date_only, na.rm = TRUE),
    .groups = "drop"
  )


cat("Latest August sampling date per year:\n")
print(latest_aug_dates)

# -------------------------------------------------------
# FILTER: LATEST AUGUST SAMPLING DATE PER YEAR
# -------------------------------------------------------

# Identify the latest August sampling date for each year
latest_aug_dates <- all_data %>%
  filter(
    !is.na(date_only),
    month(date_only) == 8
  ) %>%
  group_by(year) %>%
  summarise(
    latest_aug = max(date_only),
    .groups = "drop"
  )

# Retain all measurements from the latest August date
all_data_aug <- all_data %>%
  inner_join(latest_aug_dates, by = "year") %>%
  filter(date_only == latest_aug) %>%
  select(-latest_aug) %>%
  arrange(year, Depth)

# Display selected sampling dates and data coverage
cat("Latest August sampling date per year:\n")

all_data_aug %>%
  group_by(year) %>%
  summarise(
    sampling_date = first(date_only),
    n_readings = n(),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# =======================================================
# INTERANNUAL THERMAL STRATIFICATION IN TROUT BOG
# =======================================================

# -------------------------------------------------------
# 1. PREPARE TEMPERATURE PROFILES
# -------------------------------------------------------

# Temporarily exclude 2018 because of questionable
# temperature readings around 2.1 m.
# Revisit this year after checking the original data.

analysis_data <- all_data_aug %>%
  filter(year != "2018")

# Bin depths into 0.05 m intervals and calculate
# mean temperature at each depth.

temp_profile <- analysis_data %>%
  mutate(Depth_bin = round(Depth / 0.05) * 0.05) %>%
  group_by(year, Depth_bin) %>%
  summarise(
    mean_temp = mean(Temp, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  rename(Depth = Depth_bin) %>%
  arrange(year, Depth)


# -------------------------------------------------------
# 2. CALCULATE TEMPERATURE GRADIENTS
# -------------------------------------------------------

temp_gradient <- temp_profile %>%
  group_by(year) %>%
  arrange(Depth, .by_group = TRUE) %>%
  mutate(
    next_depth = lead(Depth),
    next_temp = lead(mean_temp),
    
    depth_interval = next_depth - Depth,
    
    temp_gradient = (next_temp - mean_temp) / depth_interval,
    
    abs_gradient = abs(temp_gradient),
    
    midpoint_depth = (Depth + next_depth) / 2
  ) %>%
  filter(
    is.finite(abs_gradient),
    depth_interval > 0,
    depth_interval <= 0.10
  ) %>%
  ungroup()


# -------------------------------------------------------
# 3. IDENTIFY THERMOCLINE DEPTH AND STRENGTH
# -------------------------------------------------------

thermocline <- temp_gradient %>%
  filter(
    midpoint_depth >= 0.25,
    midpoint_depth <= 3.5
  ) %>%
  group_by(year) %>%
  slice_max(
    order_by = abs_gradient,
    n = 1,
    with_ties = TRUE
  ) %>%
  summarise(
    thermo_depth = mean(midpoint_depth),
    thermo_strength = mean(abs_gradient),
    .groups = "drop"
  ) %>%
  mutate(year_num = as.numeric(year)) %>%
  arrange(year_num)

# View results
print(thermocline, n = Inf)


# -------------------------------------------------------
# 4. LINEAR REGRESSIONS
# -------------------------------------------------------

lm_thermo_depth <- lm(
  thermo_depth ~ year_num,
  data = thermocline
)

lm_thermo_strength <- lm(
  thermo_strength ~ year_num,
  data = thermocline
)

# Print regression results
cat("\nTHERMOCLINE DEPTH ~ YEAR\n")
print(summary(lm_thermo_depth))

cat("\nTHERMOCLINE STRENGTH ~ YEAR\n")
print(summary(lm_thermo_strength))


# -------------------------------------------------------
# 5. PLOT TEMPERATURE PROFILES
# -------------------------------------------------------

p_temp <- ggplot(
  temp_profile,
  aes(
    x = mean_temp,
    y = Depth,
    color = year,
    group = year
  )
) +
  geom_path(linewidth = 1) +
  geom_point(size = 2) +
  scale_y_reverse(
    limits = c(3.5, 0.25),
    breaks = seq(0.5, 3.5, 0.5)
  ) +
  scale_color_manual(values = year_colors) +
  labs(
    title = "August temperature profiles",
    subtitle = "Upper water column, 2018–2026 (2018 excluded pending data validation)",
    x = "Temperature (°C)",
    y = "Depth (m)",
    color = "Year"
  ) +
  theme_profile


# -------------------------------------------------------
# 6. PLOT THERMOCLINE DEPTH
# -------------------------------------------------------

p_depth <- ggplot(
  thermocline,
  aes(
    x = year_num,
    y = thermo_depth
  )
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    color = col_trend,
    fill = "#93C5BC",
    linetype = "dashed"
  ) +
  geom_point(
    aes(fill = year),
    shape = 21,
    size = 4,
    color = "gray30"
  ) +
  geom_text(
    aes(label = round(thermo_depth, 2)),
    vjust = -1,
    size = 3.5
  ) +
  scale_x_continuous(
    breaks = thermocline$year_num
  ) +
  scale_y_reverse() +
  scale_fill_manual(values = year_colors) +
  labs(
    title = "Interannual thermocline depth",
    x = "Year",
    y = "Thermocline depth (m)"
  ) +
  theme_profile +
  theme(legend.position = "none")


# -------------------------------------------------------
# 7. PLOT THERMOCLINE STRENGTH
# -------------------------------------------------------

p_strength <- ggplot(
  thermocline,
  aes(
    x = year_num,
    y = thermo_strength
  )
) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    color = col_trend,
    fill = "#93C5BC",
    linetype = "dashed"
  ) +
  geom_point(
    aes(fill = year),
    shape = 21,
    size = 4,
    color = "gray30"
  ) +
  geom_text(
    aes(label = round(thermo_strength, 1)),
    vjust = -1,
    size = 3.5
  ) +
  scale_x_continuous(
    breaks = thermocline$year_num
  ) +
  scale_fill_manual(values = year_colors) +
  labs(
    title = "Interannual thermocline strength",
    x = "Year",
    y = "Maximum temperature gradient (°C/m)"
  ) +
  theme_profile +
  theme(legend.position = "none")


# -------------------------------------------------------
# 8. COMBINE FIGURES
# -------------------------------------------------------

temperature_figure <- (
  p_temp /
    (p_depth + p_strength)
) +
  plot_layout(heights = c(1.3, 1)) +
  plot_annotation(
    title = "Interannual changes in thermal stratification in Trout Bog",
    subtitle = "Latest August sampling date for each year"
  )

print(temperature_figure)
