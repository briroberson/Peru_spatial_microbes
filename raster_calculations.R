library(terra)


#test with Dec25 L57AL56 to get Karnieli's crust index 

d25_l57a56 <- rast("E:\\Dec25_DJITerra\\Dec 25 - L57AL56\\map\\result.tif")

#extract red and blue bands
d25_l57a56_red <- d25_l57a56[[1]]
d25_l57a56_blue <- d25_l57a56[[3]]

#normalize to 0-1
d25_l57a56_red_norm <- d25_l57a56_red / 255
d25_l57a56_blue_norm <- d25_l57a56_blue / 255

#calulate CI
d25_l57a56_CI <- (1 - (d25_l57a56_red_norm - d25_l57a56_blue_norm) / (d25_l57a56_red_norm + d25_l57a56_blue_norm))


#check index range 
global(d25_l57a56_CI, c("min", "max"), na.rm = TRUE)

plot(
  d25_l57a56_CI,
  col = colorRampPalette(c("red", "white", "blue"))(100),
  main = "CI")

#to export 
writeRaster(
  d25_l57a56_CI,
  "E:\\Dec25_covariates\\Dec25_L57AL56_CI.tif",
  overwrite = TRUE)
