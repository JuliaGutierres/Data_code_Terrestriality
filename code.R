# ==============================================================================
# Drivers of terrestriality and tool use in urban black-horned capuchin monkeys
# ==============================================================================
# # The script is organized sequentially. 
# Please run the sections in the order presented to ensure 
# that all data processing steps, model specifications, and analyses 
# # are correctly reproduced.
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. PACKAGES
# ------------------------------------------------------------------------------
library(tidyverse)
library(janitor)
library(scales)
library(dunn.test)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(patchwork)
library(ggeffects)

# ------------------------------------------------------------------------------
# 2. DATA IMPORT AND PREPARATION
# ------------------------------------------------------------------------------

# Main terrestrial dataset
d <- read_delim("data_general.csv", delim = ";") %>%
  clean_names()

# Activity dataset with tool use 
d2 <- read_delim("data_general_tool.csv", delim = ";") %>%
  clean_names()

# Tool use dataset
d3 <- read_delim("data_tool_use.csv", delim = ";") %>%
  clean_names()

# Data preparation for Model 2 
data_model <- d %>%
  mutate(
    data_format     = parse_date_time(data, orders = c("dmy", "ymd")), 
    supplementation = if_else(data_format <= as.Date("2024-07-01"),
                              "yes", "no"),
    supplementation = as.factor(supplementation)
  )

data_model$sex_age         <- relevel(factor(data_model$sex_age),
                                      ref = "AM")
data_model$period          <- relevel(factor(data_model$period), 
                                      ref = "rainy")
data_model$supplementation <- relevel(factor(data_model$supplementation), 
                                      ref = "no")
data_model$general_local   <- relevel(factor(data_model$general_local), 
                                      ref = "natural")

# Data preparation for Model 3 
tool_daily <- d3 %>%
  group_by(date, recording) %>%
  summarise(
    eventos         = n(),
    period          = first(period),
    supplementation = first(supplementation),
    .groups         = "drop"
  ) %>%
  mutate(
    recording_clean = str_trim(recording),
    effort          = case_when(
      recording_clean == "trap" ~ 24,
      recording_clean %in% c("camera", "paper") ~ 8
    ),
    log_effort      = log(effort),
    period          = factor(period, levels = c("rainy", "dry")),
    supplementation = factor(supplementation, levels = c("no", "yes"))
  ) %>%
  select(-recording_clean)

# ------------------------------------------------------------------------------
# 3. DESCRIPTIVE ANALYSES
# ------------------------------------------------------------------------------

# 3.1 Overall strata use
prop_scan <- d %>%
  group_by(scan, strata, group, data) %>%
  summarise(n_strata = n(), .groups = "drop") %>%
  group_by(scan) %>%
  mutate(prop_strata = n_strata / sum(n_strata)) %>%
  ungroup() %>%
  complete(nesting(scan, group, data), strata, fill = list(n_strata = 0, prop_strata = 0))

meangroup_day <- prop_scan %>%
  group_by(data, group, strata) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop")

# Daily proportion by group
meangroup_day <- prop_scan %>%
  group_by(data, group, strata) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop")

# Daily proportion general
mean_day <- prop_scan %>%
  group_by(data, strata) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = "GERAL")

bind_rows(
  meangroup_day %>%
    group_by(strata, group) %>%
    summarise(
      proportion = mean(prop_day, na.rm = TRUE),
      sd = sd(prop_day, na.rm = TRUE),
      se = sd / sqrt(n()),
      .groups = "drop"
    ),
  mean_day %>%
    group_by(strata) %>%
    summarise(
      proportion = mean(prop_day, na.rm = TRUE),
      sd = sd(prop_day, na.rm = TRUE),
      se = sd / sqrt(n()),
      .groups = "drop"
    ) %>%
    mutate(group = "General")
)

# Mann Whitney test for ground use by group
wilcox.test(prop_day ~ group, data = filter(meangroup_day, strata == "ground"),
            exact = FALSE)

# Scan count 
bind_rows(
  d %>%
    group_by(group) %>%
    summarise(n_scans = n_distinct(scan), .groups = "drop") %>%
    mutate(group = recode(group, "one" = "Group 1", "two" = "Group 2")),
  d %>%
    summarise(group = "Overall", n_scans = n_distinct(scan))
) %>%
  rename(`Group` = group, `Number of Scans` = n_scans)

# 3.2 Ground use by hour
hour_scan <- d %>% group_by(scan) %>% summarise(hour = first(hour), 
                                                .groups = "drop")
prop_scan_ground <- prop_scan %>% filter(strata == "ground")
data_hour <- prop_scan_ground %>% left_join(hour_scan, by = "scan")

# 3.3 Ground use by activity
ac_prop_scan <- d2 %>%
  group_by(date, scan, activity) %>%
  summarise(
    total_scan  = n(),
    ground_scan = sum(terrestrial == 1, na.rm = TRUE),
    prop_scan   = ground_scan / total_scan,
    .groups     = "drop"
  )

ac_prop_day <- ac_prop_scan %>%
  group_by(date, activity) %>%
  summarise(prop_day = mean(prop_scan, na.rm = TRUE), .groups = "drop")

ac_prop_day %>%
  group_by(activity) %>%
  summarise(
    mean_prop_terrestrial = mean(prop_day, na.rm = TRUE),
    sd                    = sd(prop_day, na.rm = TRUE),
    n_days                = n(),
    se                    = sd / sqrt(n_days),
    .groups               = "drop"
  ) %>%
  arrange(desc(mean_prop_terrestrial))

# 3.4 Seasonal variation
s_prop_scan <- d %>%
  group_by(scan, strata, group, period, data) %>%
  summarise(n_strata = n(), .groups = "drop") %>%
  group_by(scan) %>%
  mutate(prop_strata = n_strata / sum(n_strata)) %>%
  ungroup() %>%
  complete(nesting(scan, group, period, data), strata, 
           fill = list(n_strata = 0, prop_strata = 0)) %>%
  filter(strata == "ground")

s_meangroup_day <- s_prop_scan %>%
  group_by(data, period, group) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop")

s_mean_day_general <- s_prop_scan %>%
  group_by(data, period) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = "General")

season_summary <- bind_rows(
  s_meangroup_day %>%
    group_by(period, group) %>%
    summarise(
      mean_prop = mean(prop_day, na.rm = TRUE),
      sd        = sd(prop_day, na.rm = TRUE),
      se        = sd / sqrt(n()),
      .groups   = "drop"
    ),
  s_mean_day_general %>%
    group_by(period) %>%
    summarise(
      mean_prop = mean(prop_day, na.rm = TRUE),
      sd        = sd(prop_day, na.rm = TRUE),
      se        = sd / sqrt(n()),
      .groups   = "drop"
    ) %>%
    mutate(group = "General")
)

print(season_summary)

# Mann Whitney test comparing terrestriality between groups in each season
wilcox.test(prop_day ~ factor(group, levels = c("two", "one")), 
            data = filter(s_meangroup_day, period == "rainy"), exact = FALSE)
wilcox.test(prop_day ~ factor(group, levels = c("two", "one")), 
            data = filter(s_meangroup_day, period == "dry"), exact = FALSE)

# Scan count
bind_rows(
   d %>%
    group_by(period) %>%
    summarise(n_scans = n_distinct(scan), .groups = "drop") %>%
    mutate(period = recode(period, "rainy" = "Rainy", "dry" = "Dry")),
  
  d %>%
    summarise(
      period  = "Overall",
      n_scans = n_distinct(scan)
    )
) %>%
  rename(
    "Season"          = period,
    "N_Scans" = n_scans
  )



# 3.5 General area
# Scan count
# By group
scans_area_group <- d %>%
  group_by(general_local, group) %>%
  summarise(
    n_days  = n_distinct(data),
    n_scans = n_distinct(scan),
    .groups = "drop"
  )

# General
scans_area_general <- d %>%
  group_by(general_local) %>%
  summarise(
    group   = "General",
    n_days  = n_distinct(data),
    n_scans = n_distinct(scan),
    .groups = "drop"
  )

bind_rows(scans_area_group, scans_area_general)

a_prop_scan <- d %>%
  group_by(scan, strata, group, general_local, data) %>%
  summarise(n_strata = n(), .groups = "drop") %>%
  group_by(scan) %>%
  mutate(prop_strata = n_strata / sum(n_strata)) %>%
  ungroup() %>%
  complete(
    nesting(scan, group, general_local, data),
    strata,
    fill = list(n_strata = 0, prop_strata = 0)
  ) %>%
  filter(strata == "ground")

a_meangroup_day <- a_prop_scan %>%
  group_by(data, general_local, group) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop") 


a_mean_day_general <- a_prop_scan %>%
  group_by(data, general_local) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop") %>%
  mutate(group = "General")

area_summary <- bind_rows(
  a_meangroup_day %>%
    group_by(general_local, group) %>%
    summarise(
      mean_prop   = mean(prop_day, na.rm = TRUE),
      sd          = sd(prop_day, na.rm = TRUE),
      n_days_calc = n(),
      se          = sd / sqrt(n_days_calc),
      .groups     = "drop"
    ),
  a_mean_day_general %>%
    group_by(general_local) %>%
    summarise(
      mean_prop   = mean(prop_day, na.rm = TRUE),
      sd          = sd(prop_day, na.rm = TRUE),
      n_days_calc = n(),
      se          = sd / sqrt(n_days_calc),
      .groups     = "drop"
    ) %>%
    mutate(group = "General")
) %>%
  left_join(scans_area_general, by = c("general_local", "group")) %>%
  select(general_local, group, mean_prop, sd, se, n_days, n_scans) %>%
  arrange(general_local, group)

area_summary



# Mann-Whitney test
# Ground use between groups in each area
# Anthropic
wilcox.test(
  prop_day ~ factor(group, levels = c("two", "one")),
  data = filter(a_meangroup_day, general_local == "anthropic"),
  exact = FALSE
)

# Natural
wilcox.test(
  prop_day ~ factor(group, levels = c("two", "one")),
  data = filter(a_meangroup_day, general_local == "natural"),
  exact = FALSE
)

# Mann-Whitney test
# Between areas in each group
# Group 1
wilcox.test(
  prop_day ~ factor(general_local, levels = c("anthropic", "natural")),
  data = filter(a_meangroup_day, group == "one"),
  exact = FALSE
)

# Group 2
wilcox.test(
  prop_day ~ factor(general_local, levels = c("anthropic", "natural")),
  data = filter(a_meangroup_day, group == "two"),
  exact = FALSE
)


# 3.6 Specific areas
# Scan count
scans_sparea <- d %>%
  group_by(specific_local) %>%
  summarise(
    n_days  = n_distinct(data),
    n_scans = n_distinct(scan),
    .groups = "drop"
  )

sparea_prop_scan <- d %>%
  group_by(scan, strata, specific_local, data) %>%
  summarise(n_strata = n(), .groups = "drop") %>%
  group_by(scan) %>%
  mutate(prop_strata = n_strata / sum(n_strata)) %>%
  ungroup() %>%
  complete(nesting(scan, specific_local, data), strata, fill = list(n_strata = 0, prop_strata = 0)) %>%
  filter(strata == "ground")

sparea_day <- sparea_prop_scan %>%
  group_by(data, specific_local) %>%
  summarise(prop_day = mean(prop_strata, na.rm = TRUE), .groups = "drop")

general_sparea <- sparea_day %>%
  group_by(specific_local) %>%
  summarise(
    mean_prop = mean(prop_day, na.rm = TRUE),
    dp              = sd(prop_day, na.rm = TRUE),
    n_days_calc     = n(),
    se              = dp / sqrt(n_days_calc),
    .groups         = "drop"
  ) %>%
  left_join(scans_sparea, by = "specific_local") %>%
  select(specific_local, mean_prop, dp, se, n_days, n_scans)

general_sparea

kruskal.test(prop_day ~ specific_local, data = sparea_day)

# 3.7 Tool use
# Events count
bind_rows(
  d3 %>%
    group_by(group) %>%
    summarise(n_rows = n(), .groups = "drop") %>%
    mutate(group = case_when(
      group %in% c("one", "1", "Group 1") ~ "Group 1",
      group %in% c("two", "2", "Group 2") ~ "Group 2",
      TRUE ~ as.character(group)
    )),
  d3 %>%
    summarise(
      group  = "Overall",
      n_rows = n()
    )
) %>%
  rename(
    "Group"            = group,
    "Events"   = n_rows
  )


# ------------------------------------------------------------------------------
# 4. STATISTICAL MODELS
# ------------------------------------------------------------------------------
# 4.1 Activity model (GLMM OrdBeta)
ac_prop_day$date <- as.factor(ac_prop_day$date)
d2_subset <- subset(ac_prop_day, !activity %in% c("Tool use", "Resting"))

model1 <- glmmTMB(
  prop_day ~ activity + (1 | date), 
  data   = d2_subset, 
  family = ordbeta(link = "logit")
)
summary(model1)

# 4.2 Terrestriality model (GLMM Binomial)
model2 <- glmmTMB(
  terrestrial ~ sex_age + period + supplementation + general_local + (1 | data),
  data   = data_model,
  family = binomial(link = "logit")
)
summary(model2)

# 4.3 Tool-use model (GLMM Negative Binomial)
model3 <- glmmTMB(
  eventos ~ period * supplementation + offset(log_effort),
  family = nbinom2(),
  data   = tool_daily
)
summary(model3)


# ------------------------------------------------------------------------------
# 5. MODEL DIAGNOSTICS
# ------------------------------------------------------------------------------
set.seed(123)

# Diagnostics Model 1
res_m1 <- simulateResiduals(model1, plot = TRUE)

# Diagnostics Model 2
res_m2 <- simulateResiduals(model2, plot = TRUE)
testOutliers(res_m2, type = "bootstrap", nBoot = 500)

# Diagnostics Model 3
res_m3 <- simulateResiduals(model3, plot = TRUE)
testUniformity(res_m3)
testDispersion(res_m3)
testOutliers(res_m3)


# ------------------------------------------------------------------------------
# 6. PLOTS
# ------------------------------------------------------------------------------
# Custom theme
theme_pub <- function() {
  theme_classic(base_size = 18, base_family = "serif") +
    theme(
      axis.text    = element_text(color = "black"),
      panel.grid   = element_blank(),
      plot.tag     = element_text(face = "bold")
    )
}

# Figure 2: Ground Use by Hour
fig2 <- ggplot(data_hour, aes(x = hour, y = prop_strata)) +
  geom_smooth(method = "loess", color = "#0072B2", fill = "#0072B2", alpha = 0.2) +
  coord_cartesian(ylim = c(0, 0.35), expand = FALSE) + 
  scale_x_time(expand = expansion(mult = c(0.02, 0.02)), labels = function(x) format(as.POSIXct(x), format = "%H:%M")) +
  scale_y_continuous(breaks = seq(0, 0.3, by = 0.1)) +
  labs(x = "Hour of day", y = "Proportion on ground") +
  theme_pub();fig2

# Figure 3: Activity Model Predictions 
emmeans_activity <- emmeans(model1, ~ activity, type = "response")
df_pred_act <- as.data.frame(emmeans_activity) %>%
  rename(LOWER = any_of(c("lower.CL", "asymp.LCL", "lower.HPD")), UPPER = any_of(c("upper.CL", "asymp.UCL", "upper.HPD"))) %>%
  mutate(
    activity = trimws(as.character(activity)),
    activity = case_when(
      activity %in% c("Self.activitie", "Self.activity", "Self-activitie") ~ "Self-activity",
      str_detect(activity, "(?i)interact") ~ "Interspecific Interactions",
      activity %in% c("Manipulation", "Object Manipulation") ~ "Object Manipulation",
      activity %in% c("Travelling", "Traveling") ~ "Traveling",
      TRUE ~ activity
    )
  )

fig3 <- ggplot(df_pred_act, aes(x = reorder(activity, response), y = response)) +
  geom_point(size = 4, color = "black") +
  geom_errorbar(aes(ymin = LOWER, ymax = UPPER), width = 0.2, linewidth = 1, color = "black") +
  scale_y_continuous(labels = scales::percent) + 
  coord_flip() + 
  labs(x = "", y = "Predicted proportion") +
  theme_pub();fig3

# Figure 4: Ground use by group in different seasons
plot_season <- season_summary %>%
  filter(group != "General") %>%
  mutate(
    period = recode(period, "rainy" = "Rainy", "dry" = "Dry"),
    group  = recode(group,  "one"   = "Group 1", "two" = "Group 2"),
    period = factor(period, levels = c("Rainy", "Dry")),
    group  = factor(group,  levels = c("Group 1", "Group 2"))
  )

fig4 <- ggplot(plot_season, aes(x = group, y = mean_prop * 100, fill = group)) +
  geom_col(width = 0.7) +
  geom_errorbar(
    aes(ymin = (mean_prop - se) * 100, ymax = (mean_prop + se) * 100),
    width = 0.15
  ) +
  facet_wrap(~ period) +
  scale_fill_manual(
    name = NULL,
    values = c("Group 1" = "#0072B2", "Group 2" = "#D55E00")
  ) +
  scale_x_discrete(labels = NULL) +
  labs(x = NULL, y = "Ground use (%)") +
  theme_minimal(base_size = 20, base_family = "serif") +
  theme(legend.position = "right", panel.grid.major.x = element_blank()); fig4

# Figure 5: Ground use by group in different areas
plot_area <- area_summary %>%
  filter(group != "General") %>% # Remove a linha "General" para não aparecer no gráfico
  mutate(
    group         = recode(group,         "one"       = "Group 1",   "two"     = "Group 2"),
    group         = factor(group,         levels = c("Group 1", "Group 2")),
    general_local = recode(general_local, "anthropic" = "Anthropic", "natural" = "Natural"),
    general_local = factor(general_local, levels = c("Anthropic", "Natural"))
  )

fig5 <- ggplot(plot_area, aes(x = group, y = mean_prop * 100, fill = group)) +
  geom_col(width = 0.7) +
  geom_errorbar(
    aes(
      ymin = (mean_prop - se) * 100, 
      ymax = (mean_prop + se) * 100
    ), 
    width = 0.15
  ) +
  facet_wrap(~ general_local) +
  scale_fill_manual(
    values = c("Group 1" = "#0072B2", "Group 2" = "#D55E00"),
    name   = NULL
  ) +
  scale_x_discrete(labels = NULL) +
  labs(
    x = NULL,
    y = "Ground use (%)"
  ) +
  theme_minimal(base_size = 20, base_family = "serif") +
  theme(
    legend.position    = "right",
    panel.grid.major.x = element_blank(),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA)
  );fig5

# Figure 6: Ground use in specific areas
fig6 <- ggplot(general_sparea, aes(x = reorder(specific_local, mean_prop), y = mean_prop * 100)) +
  geom_col(fill = "grey40", width = 0.7) +
  geom_errorbar(
    aes(
      ymin = (mean_prop - se) * 100, 
      ymax = (mean_prop + se) * 100
    ), 
    width = 0.2, 
    color = "black"
  ) +
  geom_text(
    aes(label = paste0(sprintf("%.1f", mean_prop * 100), "%")), 
    hjust = -0.2, 
    vjust = -0.6, 
    size  = 5, 
    color = "black"
  ) +
  coord_flip() +
  scale_x_discrete(labels = c(
    "lake brigde"      = "Lake Bridge",
    "building"         = "Building",
    "open forest"      = "Open Forest",
    "supplementation"  = "Supplementation",
    "forest"           = "Forest",
    "tool_site"        = "Tool Site"
  )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    x = " ",
    y = "Ground use (%)",
    title = " "
  ) +
  theme_minimal(base_size = 18, base_family = "serif") +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank(), # Remove as linhas horizontais de fundo
    axis.text.y        = element_text(color = "black", size = 16),
    axis.text.x        = element_text(color = "black"),
    panel.background   = element_rect(fill = "white", color = NA),
    plot.background    = element_rect(fill = "white", color = NA)
  ); fig6


# Figure 7: Terrestriality Model Predictions
plot_marginal <- function(fitted_model, term, xlab, x_labels = NULL) {
  # ggemmeans usa o emmeans por baixo dos panos, mantendo a consistência dos 3 modelos
  pred <- ggemmeans(fitted_model, terms = term) %>% as.data.frame()
  
  ggplot(pred, aes(x = x, y = predicted)) +
    geom_point(size = 4, color = "#3B6FB6") +
    geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.15, linewidth = 0.7, color = "#3B6FB6") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_x_discrete(expand = expansion(add = 0.3), labels = x_labels) + 
    coord_cartesian(ylim = c(0, 0.8)) +
    labs(x = xlab, y = "Predicted probability") +
    theme_pub()
}

p1 <- plot_marginal(model2, "sex_age", "Sex-age class", x_labels = c("AM" = "Adult Male", "AF" = "Adult Female", "JU" = "Juvenile"))
p2 <- plot_marginal(model2, "period", "Season", x_labels = c("rainy" = "Rainy", "dry" = "Dry"))
p3 <- plot_marginal(model2, "general_local", "Area", x_labels = c("natural" = "Natural", "anthropic" = "Anthropic"))
p4 <- plot_marginal(model2, "supplementation", "Food supplementation", x_labels = c("no" = "No", "yes" = "Yes"))

fig7 <- (p1 | p2) / (p3 | p4) + plot_annotation(tag_levels = "A");fig7

# Figure 8: Tool-Use Model Predictions
emmeans_tool <- emmeans(model3, ~ period * supplementation, offset = 0, type = "response")
df_pred_tool <- as.data.frame(emmeans_tool) %>%
  rename(LOWER = any_of(c("lower.CL", "asymp.LCL", "lower.HPD")), UPPER = any_of(c("upper.CL", "asymp.UCL", "upper.HPD"))) %>%
  mutate(
    period          = factor(period, levels = c("dry", "rainy"), labels = c("Dry Season", "Rainy Season")),
    supplementation = factor(supplementation, levels = c("no", "yes"), labels = c("No", "Yes"))
  )

fig8 <- ggplot(df_pred_tool, aes(x = period, y = response, color = supplementation)) +
  geom_point(position = position_dodge(width = 0.4), size = 4) +
  geom_errorbar(aes(ymin = LOWER, ymax = UPPER), position = position_dodge(width = 0.4), width = 0.15, linewidth = 0.8) +
  scale_color_manual(values = c("No" = "#0072B2", "Yes" = "#D55E00"), name = "Food Supplementation") +
  labs(x = "", y = "Predicted tool-use rate") +
  theme_pub() +
  theme(legend.position = "right",
        legend.justification = "bottom");fig8

# # Save Figures
# ggsave("Fig3_Hour.png", fig1, width = 8, height = 5, dpi = 300)
# ggsave("Fig2_Hour.png", fig2, width = 8, height = 5, dpi = 300)
# ggsave("Fig3_Activities.png", fig3, width = 8, height = 5, dpi = 300)
# ggsave("Fig4_Seasons.png", fig4, width = 8, height = 5, dpi = 300, bg = "white")
# ggsave("Fig5_General area.png", fig5, width = 8, height = 5, dpi = 300)
# ggsave("Fig6_Specific_area.png", fig6, width = 8, height = 6, dpi = 300)
# ggsave("Fig7_Ground_Model.png", fig7, width = 10, height = 6, dpi = 300)
# ggsave("Fig8_Tool_Use_Model.png", fig8, width = 8, height = 6, dpi = 300)
