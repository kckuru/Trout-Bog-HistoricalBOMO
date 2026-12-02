###########################################
# Line graph for peak turbidity 2018-2026 #
###########################################

library(tidyverse)
library(lubridate)
library(here)
library(patchwork)

# --------------------------------------------
# Color palette
# --------------------------------------------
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
  files <- list.files(here(folder_path),
                      pattern    = "Trout_Bog.*\\.csv$",
                      full.names = TRUE)
  data_list <- lapply(files, function(file) {
    tryCatch({
      df <- read_csv(file, show_col_types = FALSE,
                     col_types = cols(.default = "c"))
      numeric_cols <- c("Depth", "Turbidity", "Temp", "ODO", "ORP")
      for (col in numeric_cols) {
        if (col %in% names(df)) df[[col]] <- as.numeric(df[[col]])
      }
      df %>% mutate(file_name = basename(file))
    }, error = function(e) {
      message(paste("Error reading", file, ":", e$message))
      NULL
    })
  })
  bind_rows(data_list)
}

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
  filter(!is.na(Turbidity), !is.na(Depth))

# -------------------------------------------------------
# Filter: latest August sampling date per year
# -------------------------------------------------------
latest_aug_dates <- all_data %>%
  filter(month(date_only) == 8) %>%
  group_by(year) %>%
  summarise(latest_aug = max(date_only, na.rm = TRUE), .groups = "drop")

cat("Latest August sampling date per year:\n")
print(latest_aug_dates)

all_data_aug <- all_data %>%
  inner_join(latest_aug_dates, by = "year") %>%
  filter(date_only == latest_aug)

cat("\nSampling coverage (latest August date per year):\n")
all_data_aug %>%
  group_by(year) %>%
  summarise(
    date       = unique(date_only),
    n_readings = n(),
    .groups    = "drop"
  ) %>%
  print()

# -------------------------------------------------------
# Turbidity profiles — mean by depth per year
# -------------------------------------------------------
turb_profile <- all_data_aug %>%
  group_by(year, Depth) %>%
  summarise(
    mean_turb = mean(Turbidity, na.rm = TRUE),
    sd_turb   = sd(Turbidity, na.rm = TRUE),
    se_turb   = sd_turb / sqrt(n()),
    n         = n(),
    .groups   = "drop"
  ) %>%
  mutate(
    mean_turb = pmax(mean_turb, 0)
  )

# -------------------------------------------------------
# Peak turbidity depth per year
# Constrained to Chlorobium plate zone (0.5–3.5 m)
# Ties averaged
# -------------------------------------------------------
peak_turb <- turb_profile %>%
  filter(Depth >= 0.5, Depth <= 3.5) %>%
  group_by(year) %>%
  mutate(max_turb = max(mean_turb, na.rm = TRUE)) %>%
  filter(mean_turb == max_turb) %>%
  summarise(
    peak_depth = mean(Depth,     na.rm = TRUE),
    peak_turb  = mean(mean_turb, na.rm = TRUE),
    .groups    = "drop"
  ) %>%
  mutate(year_num = as.numeric(year))

cat("\nPeak turbidity by year:\n")
print(peak_turb)

# -------------------------------------------------------
# Linear regression on peak depth ~ year
# -------------------------------------------------------
lm_fit   <- lm(peak_depth ~ year_num, data = peak_turb)
lm_sum   <- summary(lm_fit)
lm_slope <- round(coef(lm_fit)[["year_num"]], 3)
lm_p     <- round(coef(summary(lm_fit))["year_num", "Pr(>|t|)"], 3)
lm_r2    <- round(lm_sum$r.squared, 2)

lm_label <- paste0(
  "slope = ", lm_slope, " m yr^-1",
  "\np = ", lm_p,
  ", R² = ", lm_r2
)

cat("\nLinear regression — peak depth ~ year:\n")
cat(lm_label, "\n")

# Confidence interval ribbon data
ci_data <- data.frame(
  year_num = seq(min(peak_turb$year_num),
                 max(peak_turb$year_num),
                 length.out = 100)
)
ci_pred <- predict(lm_fit,
                   newdata  = ci_data,
                   interval = "confidence",
                   level    = 0.95)
ci_data <- cbind(ci_data, as.data.frame(ci_pred))

# -------------------------------------------------------
# PLOT 1: Full depth profile
# -------------------------------------------------------
p_full <- turb_profile %>%
  filter(Depth <= 6.5) %>%
  ggplot(aes(x = mean_turb, y = Depth, color = year)) +
  geom_path(linewidth = 0.8, alpha = 0.85) +
  geom_point(aes(fill = year),
             shape = 21, size = 1.8, alpha = 0.9,
             color = "gray40", stroke = 0.3) +
  scale_y_reverse(limits = c(6.5, 0), breaks = seq(0, 6.5, 1)) +
  scale_x_continuous(limits = c(0, 7.5), breaks = seq(0, 7, 1)) +
  scale_color_manual(values = year_colors, name = "Year") +
  scale_fill_manual(values  = year_colors, name = "Year") +
  labs(
    title = "Full depth profile",
    x     = "Turbidity (FNU)",
    y     = "Depth (m)"
  ) +
  theme_profile +
  theme(legend.position = "none")

# -------------------------------------------------------
# PLOT 2: Zoomed plate zone
# -------------------------------------------------------
p_zoom <- turb_profile %>%
  filter(Depth >= 0.25, Depth <= 2.5) %>%
  ggplot(aes(x     = mean_turb,
             y     = Depth,
             color = year)) +
  geom_path(linewidth = 0.9, alpha = 0.85) +
  geom_point(aes(fill = year),
             shape = 21, size = 2.2, alpha = 0.9,
             color = "gray40", stroke = 0.3) +
  geom_errorbarh(aes(xmin = mean_turb - se_turb,
                     xmax = mean_turb + se_turb),
                 height    = 0.03,
                 alpha     = 0.35,
                 linewidth = 0.4) +
  scale_y_reverse(limits = c(2.5, 0.25),
                  breaks = seq(0.25, 2.5, 0.25)) +
  scale_x_continuous(limits = c(0, 5), breaks = seq(0, 5, 1)) +
  scale_color_manual(values = year_colors, name = "Year") +
  scale_fill_manual(values  = year_colors, name = "Year") +
  labs(
    title = "Chlorobium plate zone (0.25–2.5 m)",
    x     = "Turbidity (FNU)",
    y     = "Depth (m)"
  ) +
  theme_profile +
  theme(legend.position = "none")

# -------------------------------------------------------
# PLOT 3: Peak depth over time + regression
# -------------------------------------------------------
p_trend <- ggplot(peak_turb,
                  aes(x = year_num, y = peak_depth)) +
  geom_ribbon(data        = ci_data,
              aes(x = year_num, ymin = lwr, ymax = upr),
              inherit.aes = FALSE,
              fill        = "#93C5BC",
              alpha       = 0.25) +
  geom_line(data        = ci_data,
            aes(x = year_num, y = fit),
            inherit.aes = FALSE,
            color       = col_trend,
            linewidth   = 0.9,
            linetype    = "dashed") +
  geom_point(aes(fill = year),
             shape = 21, size = 5.5,
             color = "gray30", stroke = 0.5) +
  geom_label(
    aes(label = round(peak_depth, 2)),
    position = position_nudge(x = 0.1),
    vjust = -1.2,
    size  = 3.3,
    fill  = "white",
    label.size = 0.2,
    color = "gray20"
  ) +
  annotate(
    "label",
    x = mean(range(peak_turb$year_num)),
    y = 0.85,
    label = lm_label,
    size = 4.2,
    color = "gray20",
    fill = "white",
    alpha = 0.85,
    label.size = 0.25,
    hjust = 0.5
  ) +
  scale_y_reverse(limits = c(2.5, 0.75),
                  breaks = seq(0.75, 2.5, 0.25)) +
  scale_x_continuous(breaks = unique(peak_turb$year_num),
                     labels = unique(peak_turb$year)) +
  scale_fill_manual(values = year_colors, name = "Year") +
  labs(
    title = "Peak turbidity depth by year",
    x     = "Year",
    y     = "Peak depth (m)"
  ) +
  theme_profile +
  theme(legend.position = "right")

# -------------------------------------------------------
# COMBINED
# -------------------------------------------------------
combined_plot <- wrap_plots(
  p_full,
  p_zoom,
  p_trend,
  nrow   = 1,
  widths = c(1, 1.2, 0.9)
) +
  plot_annotation(
    title    = "Chlorobium plate is shallowing as Trout Bog darkens",
    subtitle = "Latest August turbidity profiles, 2018–2026",
    theme    = theme(
      plot.title    = element_text(face  = "bold",
                                   size  = 16,
                                   hjust = 0.5),
      plot.subtitle = element_text(size  = 12,
                                   color = "gray40",
                                   hjust = 0.5)
    )
  )

print(combined_plot) # this is a good one! I used it in lab meeting presentation

#############################################################
## Turbidity intensity (how strong is the Chlorobium peak) ##
#############################################################

p_intensity <- ggplot(peak_turb,
                      aes(x = year_num, y = peak_turb)) +
  
  geom_point(aes(fill = year),
             shape = 21,
             size = 5.5,
             color = "gray30",
             stroke = 0.5) +
  
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = col_trend,
    linetype = "dashed",
    linewidth = 0.9
  ) +
  
  geom_label(
    aes(label = round(peak_turb, 2)),
    position = position_nudge(x = 0.1),
    vjust = -1.2,
    size = 3.3,
    fill = "white",
    label.size = 0.2,
    color = "gray20"
  ) +
  
  scale_x_continuous(
    breaks = unique(peak_turb$year_num),
    labels = unique(peak_turb$year)
  ) +
  
  labs(
    title = "Maximum turbidity",
    x = "Year",
    y = "Maxiumum turbidity (FNU)"
  ) +
  
  scale_fill_manual(values = year_colors, name = "Year") +
  theme_profile +
  theme(legend.position = "right")

p_intensity

# -------------------------------------------------------
# PLOT 3A: Peak depth over time
# -------------------------------------------------------

p_depth <- ggplot(peak_turb,
                  aes(x = year_num, y = peak_depth)) +
  
  geom_ribbon(
    data = ci_data,
    aes(x = year_num, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "#93C5BC",
    alpha = 0.25
  ) +
  
  geom_line(
    data = ci_data,
    aes(x = year_num, y = fit),
    inherit.aes = FALSE,
    color = col_trend,
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  geom_point(
    aes(fill = year),
    shape = 21,
    size = 5.5,
    color = "gray30",
    stroke = 0.5
  ) +
  
  geom_label(
    aes(label = round(peak_depth, 2)),
    position = position_nudge(x = 0.1),
    vjust = -1.2,
    size = 3.3,
    fill = "white",
    label.size = 0.2,
    color = "gray20"
  ) +
  annotate(
    "label",
    x = 2020,
    y = 0.95,
    label = lm_label,
    size = 3.8,
    color = "gray20",
    fill = "white",
    alpha = 0.9,
    label.size = 0.25,
    hjust = 0.5
  ) +
  scale_y_reverse(
    limits = c(2.5, 0.75),
    breaks = seq(0.75, 2.5, 0.25)
  ) +
  
  scale_x_continuous(
    breaks = unique(peak_turb$year_num),
    labels = unique(peak_turb$year)
  ) +
  
  scale_fill_manual(values = year_colors, name = "Year") +
  
  labs(
    title = "Depth of maximum turbidity",
    x = "Year",
    y = "Depth of maximum turbidity (m)"
  ) +
  
  theme_profile +
  theme(legend.position = "none")


# -------------------------------------------------------
# Linear regression — peak intensity ~ year
# -------------------------------------------------------

lm_intensity <- lm(peak_turb ~ year_num, data = peak_turb)

lm_int_sum <- summary(lm_intensity)

lm_int_slope <- round(
  coef(lm_intensity)[["year_num"]], 2
)

lm_int_p <- round(
  coef(summary(lm_intensity))["year_num", "Pr(>|t|)"],
  3
)

lm_int_r2 <- round(
  lm_int_sum$r.squared,
  2
)

lm_int_label <- paste0(
  "slope = ", lm_int_slope, " FNU yr^-1",
  "\np = ", lm_int_p,
  ", R² = ", lm_int_r2
)

cat("\nLinear regression — peak intensity ~ year:\n")
cat(lm_int_label, "\n")


# -------------------------------------------------------
# Confidence interval for peak intensity
# -------------------------------------------------------

ci_intensity <- data.frame(
  year_num = seq(
    min(peak_turb$year_num),
    max(peak_turb$year_num),
    length.out = 100
  )
)

ci_int_pred <- predict(
  lm_intensity,
  newdata = ci_intensity,
  interval = "confidence",
  level = 0.95
)

ci_intensity <- cbind(
  ci_intensity,
  as.data.frame(ci_int_pred)
)


# -------------------------------------------------------
# PLOT 3B: Peak intensity over time
# -------------------------------------------------------

p_intensity <- ggplot(
  peak_turb,
  aes(x = year_num, y = peak_turb)
) +
  
  geom_ribbon(
    data = ci_intensity,
    aes(
      x = year_num,
      ymin = lwr,
      ymax = upr
    ),
    inherit.aes = FALSE,
    fill = "#93C5BC",
    alpha = 0.25
  ) +
  
  geom_line(
    data = ci_intensity,
    aes(x = year_num, y = fit),
    inherit.aes = FALSE,
    color = col_trend,
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  geom_point(
    aes(fill = year),
    shape = 21,
    size = 5.5,
    color = "gray30",
    stroke = 0.5
  ) +
  
  geom_label(
    aes(label = round(peak_turb, 2)),
    position = position_nudge(x = 0.1),
    vjust = -1.2,
    size = 3.3,
    fill = "white",
    label.size = 0.2,
    color = "gray20"
  ) +
  
  annotate(
    "label",
    x = 2025,
    y = 5.7,
    label = lm_int_label,
    size = 3.8,
    color = "gray20",
    fill = "white",
    alpha = 0.9,
    label.size = 0.25,
    hjust = 1
  ) +
  
  scale_y_continuous(
    limits = c(0, 6),
    breaks = seq(0, 6, 1)
  ) +
  
  scale_x_continuous(
    breaks = unique(peak_turb$year_num),
    labels = unique(peak_turb$year)
  ) +
  
  scale_fill_manual(values = year_colors, name = "Year") +
  
  labs(
    title = "Maximum turbidity",
    x = "Year",
    y = "Maximum turbidity (FNU)"
  ) +
  
  theme_profile +
  theme(legend.position = "none")


# -------------------------------------------------------
# COMBINE
# -------------------------------------------------------

peak_characteristics <- p_depth + p_intensity +
  
  plot_annotation(
    title = "The turbidity peak is shifting and weakening",
    subtitle = "Latest August sampling date, 2018–2026",
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 16,
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = 12,
        color = "gray40",
        hjust = 0.5
      )
    )
  )

print(peak_characteristics)


###############################################

# -------------------------------------------------------
# Set legends
# -------------------------------------------------------

# Keep the Year legend on p_zoom
p_zoom <- p_zoom +
  theme(legend.position = "right")

# Remove legends from the other plots
p_full <- p_full +
  theme(legend.position = "none")

p_depth <- p_depth +
  theme(legend.position = "none")

p_intensity <- p_intensity +
  theme(legend.position = "none")


# -------------------------------------------------------
# Make individual panels more vertical
# -------------------------------------------------------

p_full <- p_full +
  theme(aspect.ratio = 1.3)

p_zoom <- p_zoom +
  theme(aspect.ratio = 1.3)

p_depth <- p_depth +
  theme(aspect.ratio = 0.7)

p_intensity <- p_intensity +
  theme(aspect.ratio = 0.7)


# -------------------------------------------------------
# FINAL FIGURE 4
# -------------------------------------------------------

figure4 <- (p_full + p_zoom) /
  (p_depth + p_intensity) +
  
  plot_layout(
    heights = c(1, 1),
    guides = "collect"
  ) +
  
  plot_annotation(
    tag_levels = "A"
  )

print(figure4)
