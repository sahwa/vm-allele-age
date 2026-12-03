library(data.table); library(dplyr); library(ggplot2)

# ---- arm A settings: beta ~ N(MEAN_EFFECT, SD_EFFECT^2); fitness exp(-z^2 / 2 V_S) ----------
armA <- tribble(
  ~arm,         ~V_S, ~mu,  ~sd,  ~note,
  "null",        5.0, 0.00, 0.1,  "no selection (control)",
  "realistic",   5.0, 0.00, 0.1,  "symmetric: up and down equally likely",
  "skewmild",    5.0, 0.05, 0.1,  "skewed: mutations tend to increase the trait",
  "skewstrong",  5.0, 0.10, 0.1,  "strongly skewed: mean effect = 1 SD of effects",
  "loud",        1.0, 0.00, 0.1,  "symmetric, 5x stronger selection",
  "veryloud",    0.2, 0.00, 0.1,  "symmetric, 25x stronger selection"
) %>%
  mutate(s2m   = mu^2 + sd^2,
         lam   = ifelse(arm == "null", 0, s2m / V_S),
         label = sprintf("%s\nβ ~ N(%g, %g²),  V_S = %g,  λ = %s\n%s",
                         arm, mu, sd, V_S,
                         ifelse(arm == "null", "0", formatC(lam, format = "g", digits = 2)),
                         note),
         label = factor(label, levels = label))

rd <- function(a) {
  f <- sprintf("w_%s_summary.tsv", a)
  if (!file.exists(f)) { message("missing ", f); return(NULL) }
  fread(f, colClasses = list(character = c("age", "ac"))) %>% mutate(armname = a)
}
d <- bind_rows(lapply(armA$arm, rd)) %>%
  filter(ac == "1", mean_age > 0, n >= 50) %>%                      # singletons only
  left_join(armA %>% select(armname = arm, lam, label), by = "armname") %>%
  mutate(old = age == "500+")

# ---- exact w for a singleton, constant-size WF, beta ~ N(mu, sd^2) (handles the skew arms) ----
# s = beta^2 / (2 V_S); w = E[beta^2 L(t,1|s)] / (E[L(t,1|s)] * sigma2_m)
w_exact <- function(t, n, mu, sd, V_S) {
  b    <- seq(mu - 8 * sd, mu + 8 * sd, length.out = 4001)
  pb   <- dnorm(b, mu, sd)
  s    <- b^2 / (2 * V_S)
  R    <- ifelse(s > 0, exp(-s) * (-expm1(-s * t)) / (-expm1(-s)), t)   # sum_{u=1..t} e^{-su}
  nbar <- 1 + R / 2
  lw   <- log(pb) - s * t - 2 * log(nbar) + (n - 1) * log1p(-1 / nbar)
  p    <- exp(lw - max(lw))
  sum(p * b^2) / sum(p) / (mu^2 + sd^2)
}
ages  <- unique(round(10^seq(log10(1.5), log10(5000), length.out = 80)))
exact <- bind_rows(lapply(seq_len(nrow(armA)), function(i) with(armA[i, ],
  data.frame(label = label, mean_age = ages,
             w = if (arm == "null") 1 else sapply(ages, w_exact, n = 1, mu = mu, sd = sd, V_S = V_S)))))

blue <- "#2a78d6"

# ---- figure 1: singletons by age, one panel per arm -------------------------------------
p <- ggplot(d, aes(mean_age)) +
  annotate("rect", xmin = 15, xmax = 70, ymin = -Inf, ymax = Inf, fill = "#f2c94c", alpha = 0.18) +
  geom_hline(yintercept = 1, colour = "grey75") +
  geom_line(data = exact, aes(mean_age, w), colour = blue, linewidth = 0.9, alpha = 0.45) +
  geom_line(aes(y = pred_n), colour = blue, linetype = "dashed") +
  geom_pointrange(data = filter(d, !old),
                  aes(y = observed, ymin = observed - 1.96 * observed_se,
                      ymax = observed + 1.96 * observed_se),
                  colour = blue, size = 0.3, linewidth = 0.5) +
  geom_pointrange(data = filter(d, old),
                  aes(y = observed, ymin = observed - 1.96 * observed_se,
                      ymax = observed + 1.96 * observed_se),
                  colour = blue, size = 0.3, linewidth = 0.5, shape = 21, fill = "white", stroke = 1) +
  scale_x_log10(guide = "axis_logticks") +
  facet_wrap(~label, ncol = 3, scales = "free_y") +
  labs(x = "Mean age of cell (generations)",
       y = expression(E*"["*beta^2*" | singleton]"~"/"~E*"["*beta^2~"at birth]"),
       caption = paste(
         "Singletons only (one copy in the whole population; arm A samples everyone). Points: SLiM, 95% CI;",
         "hollow = 500+ generation bin. Dashed: first-order 1/(1+λ). Faint solid: exact prediction.",
         "Shaded: typical ages of UKB singletons (15–70 generations). λ = (mean² + SD²)/V_S. Y-axes differ.",
         sep = "\n")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        strip.text = element_text(hjust = 0, size = 9, lineheight = 1.05),
        plot.caption = element_text(hjust = 0, colour = "grey35"))
ggsave("w_singletons_allarms.png", p, width = 12, height = 8, dpi = 300)

# ---- figure 2: collapse onto lambda x age (selected arms only) ---------------------------
dA <- d %>% filter(lam > 0) %>%
  mutate(lt = lam * mean_age, ratio = observed / pred_n, ratio_se = observed_se / pred_n,
         arm = factor(armname, levels = armA$arm[-1]))
th <- exact %>% left_join(armA %>% select(label, armname = arm, lam), by = "label") %>%
  filter(lam > 0) %>% mutate(lt = lam * mean_age, ratio = w * (1 + lam))

shp <- c(realistic = 21, skewmild = 22, skewstrong = 24, loud = 16, veryloud = 17)
pA <- ggplot(dA, aes(lt, ratio)) +
  annotate("rect", xmin = 2.5e-4 * 15, xmax = 1e-3 * 70, ymin = -Inf, ymax = Inf,
           fill = "#f2c94c", alpha = 0.18) +
  annotate("text", x = sqrt(2.5e-4 * 15 * 1e-3 * 70), y = Inf, label = "UKB singletons",
           vjust = 1.5, size = 3, colour = "grey35") +
  geom_hline(yintercept = 1, colour = "grey40") +
  geom_line(data = th, aes(lt, ratio, group = armname), colour = "grey55", linewidth = 0.5) +
  geom_pointrange(aes(ymin = ratio - 1.96 * ratio_se, ymax = ratio + 1.96 * ratio_se, shape = arm),
                  colour = blue, size = 0.35, linewidth = 0.45, fill = "white", stroke = 1) +
  scale_x_log10(guide = "axis_logticks") +
  scale_shape_manual(values = shp) +
  labs(x = "λ × age", y = "Observed / first-order prediction (singletons)", shape = "Arm",
       caption = paste("Points: SLiM singleton cells (≥50 variants), 95% CI. Grey: exact prediction for each arm.",
                       "The first-order formula holds while λ × age ≲ 0.3; UKB singletons sit at about 0.004–0.07.",
                       sep = "\n")) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.caption = element_text(hjust = 0, colour = "grey35"))
ggsave("w_collapse_singletons.png", pA, width = 8, height = 6, dpi = 300)
