library(ggplot2)
library(dplyr)
library(tibble)
library(tidyr)
library(scales)

sa_analysis <- function(df, x_col = "spike_ww", y_col = "response", label = "") {
  fit <- lm(reformulate(x_col, y_col), data = df)
  b0 <- unname(coef(fit)[1])
  b1 <- unname(coef(fit)[2])
  x0 <- -b0 / b1
  n <- nrow(df)
  s_yx <- summary(fit)$sigma
  ybar <- mean(df$response)
  ssx <- sum((df$spike_ww - mean(df$spike_ww))^2)
  s_x0 <- (s_yx / abs(b1)) * sqrt(1/n + ybar^2 / (b1^2 * ssx))
  t_c <- qt(0.975, df = n - 2)
  ci <- t_c * s_x0
  r2 <- summary(fit)$r.squared
  
  
  cat(sprintf("\n--- %s (n = %d) ---\n", label, n))
  cat(sprintf("  slope       = %.3f\n", b1))
  cat(sprintf("  intercept   = %.3f\n", b0))
  cat(sprintf("  R-squared   = %.4f\n", r2))
  cat(sprintf("  s_y/x       = %.4f\n", s_yx))
  cat(sprintf("  x-intercept = %.4f g/g  =  %.2f %% w/w\n",
              x0, x0 * 100))
  cat(sprintf("  s_x0        = %.4f g/g  =  %.2f %% w/w\n",
              s_x0, s_x0 * 100))
  cat(sprintf("  95%% CI (+/-)= %.2f %% w/w   (t = %.3f, df = %d)\n",
              ci * 100, t_c, n - 2))
  cat(sprintf("  RESULT      : %.2f +/- %.2f %% w/w (95%% CI)\n",
              x0 * 100, ci * 100))
  cat(sprintf("  INTERVAL    : [%.2f, %.2f] %% w/w\n",
              (x0 - ci) * 100, (x0 + ci) * 100))
  
  list(fit = fit, x0 = x0, s_x0 = s_x0, ci = ci,
       r2 = r2, t_c = t_c, n = n)
}

grubbs_critical <- function(n, alpha = 0.05) {
  t_crit <- qt(1 - alpha/(2*n), n - 2)
  ((n - 1) / sqrt(n)) * sqrt(t_crit^2 / (n - 2 + t_crit^2))
}

grubbs_test <- function(df) {
  fit <- lm(response ~ spike_ww, data = df)
  resids <- resid(fit)
  G_calc <- max(abs(resids)) / sd(resids)
  idx_out <- which.max(abs(resids))
  G_crit <- grubbs_critical(nrow(df))
  
  list(G_calc = G_calc, G_crit = G_crit, idx_out = idx_out)
}

plot_sa <- function(df) {
  grubbs <- grubbs_test(df)
  if (grubbs$G_calc > grubbs$G_crit) {
    data <- df[-grubbs$idx_out, ]
  } else {
    data <- df
  }
  analysis <- sa_analysis(data)
  fit <- analysis$fit
  x0 <- analysis$x0
  
  x_seq <- seq(x0 - 0.003, max(df$spike_ww) + 0.002, length.out = 200)
  pred <- predict(fit, newdata = tibble(spike_ww = x_seq), interval = "confidence", level = 0.95) |>
    as_tibble() |>
    mutate(spike_ww = x_seq)
  
  plot_data <- df |>
    mutate(status = if_else(row_number() == grubbs$idx_out, "Excluded (Grubbs)", "Retained"))
  
  p <- ggplot(plot_data, aes(x = spike_ww, y = response)) +
    geom_ribbon(data = pred, aes(x = spike_ww, y = fit, ymin = lwr, ymax = upr),
                fill = "grey80", alpha = 0.5, inherit.aes = FALSE) +
    geom_line(data = pred, aes(x = spike_ww, y = fit), 
              color = "black", linewidth = 0.75, inherit.aes = FALSE) +
    geom_point(aes(x = x0, y = 0),
               shape = 4, size = 4, stroke = 2, color = "#D32F2F") +
    geom_point(data = filter(plot_data, status == "Retained"),
               aes(shape = status, fill = status),
               size = 3, color = "black", stroke = 0.4) +
    geom_point(data = filter(plot_data, status == "Excluded (Grubbs)"),
               aes(shape = status, fill = status),
               size = 3, color = "#D32F2F", stroke = 1.5) +
    geom_point(data = filter(plot_data, status == "Excluded (Grubbs)"),
               shape = 4, size = 2, color = "#D32F2F", stroke = 1.3) +
    scale_shape_manual(values = c("Retained" = 21, "Excluded (Grubbs)" = 21)) +
    scale_fill_manual(values = c("Retained" = "black", "Excluded (Grubbs)" = NA)) +
    scale_x_continuous(
      name = expression("Analyte added (g g"^{-1}*")"),
      labels = label_number(accuracy = 0.001)
    ) +
    scale_y_continuous(
      name = expression("Response (g"^{-1}*")")
    ) +
    annotate("text",
             x = x0 + 0.012, y = 0.5,
             label = sprintf("italic(x)[0] == %0.4f", x0),
             parse = TRUE, hjust = 0, vjust = 0.5, size = 6) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = c(0.02, 0.98),
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.key.size = unit(0.8, "lines")
    )
  
  list(plot = p, data_out = data)
}

plot_sa_menthol <- function(df) {
  grubbs <- grubbs_test(df)
  if (grubbs$G_calc > grubbs$G_crit) {
    data <- df[-grubbs$idx_out, ]
  } else {
    data <- df
  }
  analysis <- sa_analysis(data)
  fit <- analysis$fit
  x0 <- analysis$x0
  
  x_seq <- seq(min(0, x0 - 0.006), max(df$spike_ww, x0) + 0.006, length.out = 200)
  pred <- predict(fit, newdata = tibble(spike_ww = x_seq), interval = "confidence", level = 0.95) |>
    as_tibble() |>
    mutate(spike_ww = x_seq)
  
  plot_data <- df |>
    mutate(status = if_else(row_number() == grubbs$idx_out, "Excluded (Grubbs)", "Retained"))
  
  p <- ggplot(plot_data, aes(x = spike_ww, y = response)) +
    geom_ribbon(data = pred, aes(x = spike_ww, y = fit, ymin = lwr, ymax = upr),
                fill = "grey80", alpha = 0.5, inherit.aes = FALSE) +
    geom_line(data = pred, aes(x = spike_ww, y = fit), 
              color = "black", linewidth = 0.75, inherit.aes = FALSE) +
    geom_point(aes(x = x0, y = 0),
               shape = 4, size = 4, stroke = 2, color = "#D32F2F") +
    geom_point(data = filter(plot_data, status == "Retained"),
               aes(shape = status, fill = status),
               size = 3, color = "black", stroke = 0.4) +
    geom_point(data = filter(plot_data, status == "Excluded (Grubbs)"),
               aes(shape = status, fill = status),
               size = 3, color = "#D32F2F", stroke = 1.5) +
    geom_point(data = filter(plot_data, status == "Excluded (Grubbs)"),
               shape = 4, size = 2, color = "#D32F2F", stroke = 1.3) +
    scale_shape_manual(values = c("Retained" = 21, "Excluded (Grubbs)" = 21)) +
    scale_fill_manual(values = c("Retained" = "black", "Excluded (Grubbs)" = NA)) +
    scale_x_continuous(
      name = expression("Analyte added (g g"^{-1}*")"),
      labels = label_number(accuracy = 0.001)
    ) +
    scale_y_continuous(
      name = expression("Response (g"^{-1}*")")
    ) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "none",
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.key.size = unit(0.8, "lines")
    )
  
  list(plot = p, data_out = data)
}
