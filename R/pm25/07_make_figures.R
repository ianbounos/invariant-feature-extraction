#' Generates the three figures used in the paper:
#'   final_bar_pm25.pdf       -> Figure "fig:pm25"
#'   final_heatmap_season.pdf -> Figure "fig:heatmap"
#'   final_heatmap_month.pdf  -> Figure "fig:heatmap.month"
#'
#' Requires having run 04_table_pooled.R, 05_table_disaggregated.R and
#' 06_month_analysis.R first (or running run_all.R, which does
#' everything in order).

suppressMessages(library(ggplot2))

season_lab <- c(DJF = "Winter (DJF)", MAM = "Spring (MAM)",
                JJA = "Summer (JJA)", SON = "Autumn (SON)")
season_lab_short <- c(DJF = "Winter", MAM = "Spring", JJA = "Summer", SON = "Autumn")
order_s <- c("DJF", "MAM", "JJA", "SON")
month_lab <- c("01"="Jan","02"="Feb","03"="Mar","04"="Apr","05"="May","06"="Jun",
              "07"="Jul","08"="Aug","09"="Sep","10"="Oct","11"="Nov","12"="Dec")
order_m <- sprintf("%02d", 1:12)
pal <- c("OLS"="#888888", "OLS + S"="#d9a441", "Anchor"="#8172B2", "Barycentric"="#55A868")

make_figures <- function(out_dir = "output/figures") {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # ------------------------------------------------------------------
  # Figure fig:pm25 -- bars, pooled targets (requires table_pooled)
  # ------------------------------------------------------------------
  pooled <- read.csv("output/tables/table_pooled.csv")
  d <- do.call(rbind, lapply(c("OLS","OLS_S","Anchor","Barycentric"), function(m) {
    data.frame(Source = pooled$Source, Method = m,
              media = pooled[[m]], ee = pooled[[paste0(m, "_ee")]])
  }))
  rename <- c(OLS="OLS", OLS_S="OLS + S", Anchor="Anchor", Barycentric="Barycentric")
  d$Method <- factor(rename[d$Method], levels = c("OLS","OLS + S","Anchor","Barycentric"))
  d$Season <- factor(season_lab[d$Source], levels = season_lab[order_s])

  p1 <- ggplot(d, aes(Season, media, fill = Method)) +
    geom_col(position = position_dodge(0.75), width = 0.68) +
    geom_errorbar(aes(ymin = media - 2*ee, ymax = media + 2*ee),
                 position = position_dodge(0.75), width = 0.22,
                 linewidth = 0.35, na.rm = TRUE) +
    scale_fill_manual(values = pal) +
    scale_y_log10() +
    labs(x = "Season used for training",
        y = "Relative MSE on the other three seasons (log scale)") +
    theme_bw(base_size = 12) +
    theme(legend.position = "top", legend.title = element_blank(),
         panel.grid.minor = element_blank())
  ggsave(file.path(out_dir, "final_bar_pm25.pdf"), p1, width = 7.2, height = 4.3)

  # ------------------------------------------------------------------
  # Figure fig:heatmap -- 4x4, seasons (requires table_disaggregated)
  # ------------------------------------------------------------------
  tab_s <- read.csv("output/tables/table_disaggregated.csv")
  tab_s$winner <- apply(tab_s[, c("OLS","OLS_S","Anchor","Barycentric")], 1,
                        function(r) c("OLS","OLS + S","Anchor","Barycentric")[which.min(r)])
  tab_s$winner <- factor(tab_s$winner, levels = names(pal))
  tab_s$Source_lab <- factor(season_lab_short[tab_s$Source], levels = season_lab_short[order_s])
  tab_s$Target_lab <- factor(season_lab_short[tab_s$Target], levels = season_lab_short[order_s])

  p2 <- ggplot(tab_s, aes(Target_lab, Source_lab, fill = winner)) +
    geom_tile(color = "white", linewidth = 0.6) +
    scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
    labs(x = "Target season", y = "Source (training) season") +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "right")
  ggsave(file.path(out_dir, "final_heatmap_season.pdf"), p2, width = 6.3, height = 4.6)

  # ------------------------------------------------------------------
  # Figure fig:heatmap.month -- 12x12, months (requires month_analysis)
  # ------------------------------------------------------------------
  tab_m <- read.csv("output/tables/month_analysis.csv",
                    colClasses = c(Source = "character", Target = "character"))
  tab_m$winner <- apply(tab_m[, c("OLS","OLS_S","Anchor","Barycentric")], 1,
                        function(r) c("OLS","OLS + S","Anchor","Barycentric")[which.min(r)])
  tab_m$winner <- factor(tab_m$winner, levels = names(pal))
  tab_m$Source_lab <- factor(month_lab[tab_m$Source], levels = month_lab[order_m])
  tab_m$Target_lab <- factor(month_lab[tab_m$Target], levels = month_lab[order_m])

  p3 <- ggplot(tab_m, aes(Target_lab, Source_lab, fill = winner)) +
    geom_tile(color = "white", linewidth = 0.3) +
    scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
    labs(x = "Target month", y = "Source (training) month") +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "right")
  ggsave(file.path(out_dir, "final_heatmap_month.pdf"), p3, width = 7.6, height = 5.8)

  cat("figures saved to", out_dir, "\n")
}

if (sys.nframe() == 0) make_figures()
