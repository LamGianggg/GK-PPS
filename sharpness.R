library(png)

img_lagrange <- readPNG("D:/UserData/Documents/ket_qua_lagrange.png")
img_hermite <- readPNG("D:/UserData/Documents/ket_qua_hermite_piece.png")
img_bicubic <- readPNG("D:/UserData/Downloads/bicubic/bicubic_butterfly.png")

# chuyển grayscale
gray <- 0.21*img_lagrange[,,1] + 0.72*img_lagrange[,,2] + 0.07*img_lagrange[,,3]
gray1 <- 0.21*img_hermite[,,1] + 0.72*img_hermite[,,2] + 0.07*img_hermite[,,3]
gray2 <- 0.21*img_bicubic[,,1] + 0.72*img_bicubic[,,2] + 0.07*img_bicubic[,,3]

# tính chênh lệch pixel ngang
diff_horizontal <- abs(diff(gray))
diff_horizontal1 <- abs(diff(gray1))
diff_horizontal2 <- abs(diff(gray2))


cat("Lagrange: ", mean(diff_horizontal))
cat("Hermite: ", mean(diff_horizontal1))
cat("Bicubic: ", mean(diff_horizontal2))
