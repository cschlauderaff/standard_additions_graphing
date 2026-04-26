library(tibble)

vicks_data <- tibble(
  standard     = c(rep("Std 1", 2), rep("Std 2", 3), rep("Std 3", 3), rep("Std 4", 3)),
  spike_pct    = c(rep(70, 2), rep(40, 3), rep(20, 3), rep(0, 3)),
  spike_ww     = c(rep(0.03364, 2), rep(0.02408, 3), rep(0.00970, 3), rep(0, 3)),
  replicate    = c(1:2, 1:3, 1:3, 1:3),
  camphor_peak = c(1327506, 1354185,
                   1344904,1262855,1208556,
                   1237776, 1156409, 1109287,
                   1141340, 1048990, 1035723),
  is_peak      = c(309275,
                   350640,
                   371325,
                   347305,
                   280857,
                   414641,
                   399524,
                   428068,
                   494096,
                   452086,
                   462276),
  sample_mass  = c(0.4979,
                   0.5017,
                   0.4907,
                   0.5013,
                   0.4984,
                   0.5017,
                   0.501,
                   0.4989,
                   0.5001,
                   0.4992,
                   0.529)
) |>
  mutate(response = (camphor_peak / is_peak) / sample_mass)

generic_data <- tibble(
  standard     = rep(c("Std 1", "Std 2", "Std 3", "Std 4"), each = 3),
  spike_pct    = rep(c(70, 40, 20, 0), each = 3),
  spike_ww     = rep(c(0.03364, 0.02408, 0.00970, 0), each = 3),
  replicate    = rep(1:3, times = 4),
  camphor_peak = c(1289276, 1388885, 1383327,
                   1350954.63, 1329997, 1334290,
                   1211656.6, 1201436, 1177277,
                   1106502, 1098700, 1087919),
  is_peak      = c(291871, 322692, 376238,
                   405325, 378314, 350396,
                   438045, 308162, 402014,
                   441411, 442497, 405915),
  sample_mass  = c(0.5023, 0.5030, 0.5020,
                   0.5005, 0.5057, 0.5048,
                   0.4949, 0.5015, 0.5009,
                   0.4979, 0.5004, 0.5021)
) |>
  mutate(response = (camphor_peak / is_peak) / sample_mass)

menthol_data <- tibble(
  standard = rep(c("Std 1", "Std 2", "Std 3", "Std 4"), each = 3),
  spike_pct = rep(c(0, 20, 40, 70), each = 3),
  spike_ww = rep(c(0, 0.00524, 0.01302, 0.0181), each = 3),
  replicate = rep(1:3, times = 4),
  menthol_peak = c(1256807,
                   1264431,
                   1253237,
                   1380601,
                   1341467,
                   1328017,
                   1487214,
                   1459191,
                   1422534,
                   1400814,
                   1409880,
                   1443270),
  is_peak      = c(291871, 322692, 376238,
                   405325, 378314, 350396,
                   438045, 308162, 402014,
                   441411, 442497, 405915),
  sample_mass  = c(0.5023, 0.5030, 0.5020,
                   0.5005, 0.5057, 0.5048,
                   0.4949, 0.5015, 0.5009,
                   0.4979, 0.5004, 0.5021)
) |>
  mutate(response = (menthol_peak / is_peak) / sample_mass)