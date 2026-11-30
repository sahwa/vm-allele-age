library(data.table); library(dplyr); library(ggplot2)

ac_keep <- c("1", "6-10", "21-50")
arms    <- c(loud = 0.01, realistic = 0.002)
lab     <- function(arm) sprintf("%s  (λ = %g)", arm, arms[arm])

rd <- function(f, arm)
  fread(f, colClasses = list(character = c("age", "ac"))) %>% mutate(arm = lab(arm))

d <- bind_rows(rd("w_loud_summary.tsv", "loud"),
               rd("w_realistic_summary.tsv", "realistic")) %>%
  filter(ac %in% ac_keep, mean_age > 0, n >= 50) %>%
  mutate(ac  = factor(ac, levels = ac_keep),
         old = age == "500+")

# ---- exact w for count 1 (no first-order step), constant-size WF, Gaussian effects ----
yg <- seq(0, 12, by = 0.005); wy <- dnorm(yg); X <- yg^2
w_exact <- function(t, n, lam) {
  s    <- lam * X / 2
  R    <- ifelse(s > 0, exp(-s) * (-expm1(-s * t)) / (-expm1(-s)), t)   # sum_{u=1..t} e^{-su}
  nbar <- 1 + R / 2
  lw   <- log(wy) - s * t - log1p(R / 2) - log(nbar) + (n - 1) * log1p(-1 / nbar)
  p    <- exp(lw - max(lw)); sum(p * X) / sum(p)
}
ages  <- unique(round(10^seq(log10(1.5), log10(5000), length.out = 80)))
exact <- bind_rows(lapply(names(arms), function(a)
  data.frame(arm = lab(a), mean_age = ages,
             w = sapply(ages, w_exact, n = 1, lam = arms[[a]]))))

pd   <- position_dodge(width = 0.12)
cols <- c("1" = "#2a78d6", "6-10" = "#eb6834", "21-50" = "#1b9e8f")

p <- ggplot(d, aes(mean_age, colour = ac)) +
  annotate("rect", xmin = 15, xmax = 35, ymin = -Inf, ymax = Inf, fill = "#f2c94c", alpha = 0.18) +
  annotate("text", x = 23, y = Inf, label = "UKB singletons", vjust = 1.5, size = 3, colour = "grey35") +
  geom_line(data = exact, aes(mean_age, w), inherit.aes = FALSE,
            colour = cols[["1"]], linewidth = 0.9, alpha = 0.45) +               # exact, count 1
  geom_line(aes(y = pred_n, group = ac), linetype = "dashed") +                  # first-order
  geom_pointrange(data = filter(d, !old),
                  aes(y = observed, ymin = observed - 1.96 * observed_se,
                      ymax = observed + 1.96 * observed_se),
                  position = pd, size = 0.35, linewidth = 0.6) +
  geom_pointrange(data = filter(d, old),                                         # 500+: hollow
                  aes(y = observed, ymin = observed - 1.96 * observed_se,
                      ymax = observed + 1.96 * observed_se),
                  position = pd, size = 0.35, linewidth = 0.6, shape = 21, fill = "white", stroke = 1) +
  scale_x_log10(guide = "axis_logticks") +
  scale_colour_manual(values = cols, labels = c("1 (singletons)", "6–10", "21–50")) +
  facet_wrap(~arm, scales = "fixed") +          # "free_y" to zoom each panel
  labs(x = "Mean age of cell (generations)",
       y = expression(E*"["*beta^2*"]"~"/"~E*"["*beta^2~"at birth]"),
       colour = "Allele count",
       caption = paste("Points: SLiM, 95% CI; hollow = 500+ generation bin (very wide, mean age not representative).",
                       "Dashed: first-order prediction 1/(1+λn). Faint solid: exact prediction for count 1.",
                       sep = "\n")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold", hjust = 0),
        plot.caption = element_text(hjust = 0, colour = "grey35"))

ggsave("w_age_count_r.png", p, width = 9.5, height = 5, dpi = 300)
