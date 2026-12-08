#==============================================================================#
# Paul Tol: qualitative (number = maximum colours)
#==============================================================================#
plot(khroma::colour("bright")(7))
plot(khroma::colour("high contrast")(3))
plot(khroma::colour("vibrant")(7))
plot(khroma::colour("muted")(9))
plot(khroma::colour("medium contrast")(6))
plot(khroma::colour("pale")(6))
plot(khroma::colour("dark")(6))
plot(khroma::colour("light")(9))

#==============================================================================#
# Okabe-Ito: qualitative
#==============================================================================#
plot(khroma::colour("okabeito")(8))

#==============================================================================#
# Paul Tol: diverging
#==============================================================================#
plot(khroma::colour("sunset")(11))
plot(khroma::colour("nightfall")(9))
plot(khroma::colour("BuRd")(9))
plot(khroma::colour("PRGn")(9))

#==============================================================================#
# Paul Tol: sequential
#==============================================================================#
plot(khroma::colour("YlOrBr")(9))
plot(khroma::colour("iridescent")(23))
plot(khroma::colour("incandescent")(11))
plot(khroma::colour("smooth rainbow")(34))
plot(khroma::colour("discrete rainbow")(23))

#==============================================================================#
# Crameri: diverging (any number works; 10 shown)
#==============================================================================#
plot(khroma::colour("bam")(10))
plot(khroma::colour("berlin")(10))
plot(khroma::colour("broc")(10))
plot(khroma::colour("cork")(10))
plot(khroma::colour("lisbon")(10))
plot(khroma::colour("roma")(10))
plot(khroma::colour("tofino")(10))
plot(khroma::colour("vanimo")(10))
plot(khroma::colour("vik")(10))

#==============================================================================#
# Crameri: sequential (any number works; 10 shown)
#==============================================================================#
plot(khroma::colour("acton")(10))
plot(khroma::colour("bamako")(10))
plot(khroma::colour("batlow")(10))
plot(khroma::colour("batlowK")(10))
plot(khroma::colour("batlowW")(10))
plot(khroma::colour("bilbao")(10))
plot(khroma::colour("buda")(10))
plot(khroma::colour("davos")(10))
plot(khroma::colour("devon")(10))
plot(khroma::colour("grayC")(10))
plot(khroma::colour("hawaii")(10))
plot(khroma::colour("imola")(10))
plot(khroma::colour("lajolla")(10))
plot(khroma::colour("lapaz")(10))
plot(khroma::colour("nuuk")(10))
plot(khroma::colour("oslo")(10))
plot(khroma::colour("tokyo")(10))
plot(khroma::colour("turku")(10))

#==============================================================================#
# Crameri: multi-sequential (any number works; 10 shown)
#==============================================================================#
plot(khroma::colour("bukavu")(10))
plot(khroma::colour("fes")(10))
plot(khroma::colour("oleron")(10))



#==============================================================================#----
# All krhom palettes                                                           #----
#==============================================================================#----

# Palettes to show and number of colours for each
pal_names <- c("bright", "high contrast", "vibrant", "muted", "medium contrast",
               "pale", "dark", "light", "okabeito",
               "sunset", "nightfall", "BuRd", "PRGn",
               "YlOrBr", "iridescent", "incandescent", "smooth rainbow", "discrete rainbow",
               "batlow", "roma", "vik", "berlin", "hawaii", "lajolla", "oslo")
n_cols    <- c(7, 3, 7, 9, 6,
               6, 6, 9, 8,
               11, 9, 9, 9,
               9, 23, 11, 34, 23,
               10, 10, 10, 10, 10, 10, 10)

# One row per palette, all in one PDF
pdf("script/khroma_palettes.pdf", width = 10, height = 12)
par(mar = c(1, 11, 1, 1))
plot(NULL, xlim = c(0, 1), ylim = c(0, length(pal_names)), axes = FALSE, xlab = "", ylab = "")
for (k in seq_along(pal_names)) {
  pal_cols <- khroma::colour(pal_names[k])(n_cols[k])
  x <- seq(0, 1, length.out = n_cols[k] + 1)
  rect(x[-length(x)], k - 1, x[-1], k - 0.15, col = pal_cols, border = NA)
  mtext(paste0(pal_names[k], " (", n_cols[k], ")"), side = 2, at = k - 0.55,
        las = 1, line = 0.5, cex = 0.8)
}
dev.off()

#==============================================================================#----
# All krhom palettes - HEX codes                                               #----
#==============================================================================#----

pdf("script/khroma_palettes_hex.pdf", width = 12, height = 16)
par(mar = c(1, 11, 1, 1))
plot(NULL, xlim = c(0, 1), ylim = c(0, length(pal_names)), axes = FALSE, xlab = "", ylab = "")

pal_hex_lines <- character(0)   # one line per palette, for the text file

for (k in seq_along(pal_names)) {
  pal_cols <- as.character(khroma::colour(pal_names[k])(n_cols[k]))
  x <- seq(0, 1, length.out = n_cols[k] + 1)
  rect(x[-length(x)], k - 1, x[-1], k - 0.15, col = pal_cols, border = NA)
  mtext(paste0(pal_names[k], " (", n_cols[k], ")"), side = 2, at = k - 0.55,
        las = 1, line = 0.5, cex = 0.8)
  
  # Hex code inside each block, black on light colours and white on dark ones
  rgb_vals  <- col2rgb(pal_cols)
  luminance <- (0.299 * rgb_vals[1, ] + 0.587 * rgb_vals[2, ] + 0.114 * rgb_vals[3, ]) / 255
  text_col  <- ifelse(luminance > 0.5, "black", "white")
  text(x = (x[-length(x)] + x[-1]) / 2, y = k - 0.575, labels = pal_cols,
       srt = 90, cex = 0.45, col = text_col)
  
  # Same codes as an R vector, ready to copy
  pal_hex_lines <- c(pal_hex_lines,
                     paste0("# ", pal_names[k], " (", n_cols[k], ")"),
                     paste0('c("', paste(pal_cols, collapse = '", "'), '")'),
                     "")
}
dev.off()

# Hex codes to a text file
writeLines(pal_hex_lines, "script/khroma_palettes_hex.txt")


